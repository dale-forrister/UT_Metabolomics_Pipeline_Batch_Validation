#!/usr/bin/env Rscript
################################################################################
# score_gapfill_dups.R
# Two extra scores per run, added to the standard table by sweep_table.R:
#
# 1. Gap filling: are the filled values right?
#    For each standard's main-ion row (the row at the main-ion m/z, within 0.5 min of the
#    standard, detected in the most own-cocktail injections), every own-cocktail injection is
#    compared with the raw EIC (config/eic_groups/eic_apexes.csv, the standard's apex height):
#      filled & matches raw   mzmine height within 0.5-2x the raw apex height
#      filled & too low       < 0.5x the raw apex (a slice or edge of the peak, not the peak)
#      filled & no raw peak   the raw EIC has no standard apex in that injection (noise)
#      missing                the raw EIC has the peak, mzmine has no value
#    Plus, over all rows: % of values that are gap-filled, and rows detected in <= 5
#    injections but with values in >= 20 (mostly gap-filled rows).
#
# 2. Duplicate rows: pairs of rows with the same m/z (5 ppm / 0.001 Da) and RT within 1 min.
#    If both rows are DETECTED in the same injection they are two real peaks (isomers);
#    if they are co-detected in <= 10% of the smaller row's detections they are one compound
#    split over two rows (a duplicate) - but peaks swapped between two rows from injection to
#    injection also look co-detected, so the label is only a hint. Scored: same-mass pairs
#    within 0.1 / 0.2 min, and rows mixing peaks (10-90% spread of detection RTs > 0.3 / 0.5
#    min; normal drift is ~0.1). Pairs are listed
#    per run in results/<run>_duplicate_pairs.csv with the RT gap, tagged with the truth-list
#    feature(s) they sit on (any kept feature: main ion, adduct, secondary peak; m/z match and
#    expected RT within 0.5 min of either row).
#
# Writes sweeps/<sweep>/results/extra_summary.csv (one row per run).
# Usage: Rscript scripts/score_gapfill_dups.R sweeps/<sweep> [sweeps/<sweep2> ...]
################################################################################

suppressPackageStartupMessages(library(data.table))

TL   <- fread("config/expected_features.csv")[as.logical(keep) == TRUE]
MAIN <- TL[feature_type == "main ion", .(compound, cocktail, mz, std_rt = rt)]
RAW  <- unique(fread("config/eic_groups/eic_apexes.csv")[kind == "standard", .(compound, file = sample, raw_h = height)],
               by = c("compound", "file"))
tol  <- function(m) pmax(m * 5e-6, 0.001)

score_run <- function(label, out_dir, res_dir) {
  ft_file <- file.path(out_dir, paste0(label, "_full_feature_table.csv"))
  hdr <- names(fread(ft_file, nrows = 0))
  st_cols <- grep("^datafile:.*:feature_state$", hdr, value = TRUE)
  h_cols  <- sub("feature_state$", "height", st_cols)
  a_cols  <- sub("feature_state$", "area", st_cols)
  ft <- fread(ft_file, select = c("id", "mz", "rt", st_cols, h_cols, a_cols), colClasses = "character")
  files <- sub("^datafile:(.*):feature_state$", "\\1", st_cols)
  ST <- as.matrix(ft[, ..st_cols]); colnames(ST) <- files
  H  <- suppressWarnings(matrix(as.numeric(as.matrix(ft[, ..h_cols])), nrow(ft), dimnames = list(NULL, files)))
  A  <- suppressWarnings(matrix(as.numeric(as.matrix(ft[, ..a_cols])), nrow(ft), dimnames = list(NULL, files)))
  ft <- ft[, .(id = as.integer(id), mz = as.numeric(mz), rt = as.numeric(rt))]
  cocktail <- sub("_.*$", "", files)                      # S1 / S2 / blank names
  smp <- cocktail %in% c("S1", "S2")
  DET <- ST == "DETECTED" & !is.na(ST); EST <- ST == "ESTIMATED" & !is.na(ST)
  VAL <- DET | EST

  # ---- 1. gap filling ---------------------------------------------------------------
  n_det <- rowSums(DET[, smp]); n_val <- rowSums(VAL[, smp])
  out <- data.table(label = label,
                    gf_cells_pct = round(100 * sum(EST[, smp]) / sum(VAL[, smp]), 1),
                    gf_rows_mostly_filled = sum(n_det <= 5 & n_val >= 20))
  OTHER <- list()                                    # the standard's row in the other cocktail
  std <- rbindlist(lapply(seq_len(nrow(MAIN)), function(k) {
    m <- MAIN[k]; own <- smp & cocktail == m$cocktail
    cand <- which(abs(ft$mz - m$mz) <= tol(m$mz) & abs(ft$rt - m$std_rt) <= 0.5)
    if (!length(cand)) return(NULL)
    r <- cand[which.max(rowSums(DET[cand, own, drop = FALSE]))]
    # noise level of this row: 95th percentile of its values (area) in the other cocktail,
    # where the standard is absent; 0 if the row has < 3 values there
    oth <- smp & cocktail != m$cocktail; ov <- A[r, oth & VAL[r, ]]
    thr <- if (length(ov) >= 3) unname(quantile(ov, 0.95)) else 0
    d <- data.table(compound = m$compound, file = files[own], state = ST[r, own], h = H[r, own], area = A[r, own], noise = thr)
    d <- RAW[d, on = .(compound, file)]
    o <- data.table(compound = m$compound, file = files[oth], state = ST[r, oth], h = H[r, oth], area = A[r, oth], noise = thr)
    OTHER[[m$compound]] <<- o
    d[, other_vals := sum(VAL[r, smp & cocktail != m$cocktail])]
    d[, other_n := sum(smp & cocktail != m$cocktail)]
    d
  }))
  std[, `:=`(ratio = h / raw_h, conc = sub("^S[12]_(C[1-5])_.*$", "\\1", file))]
  fwrite(rbind(std[, cocktail := "own"], rbindlist(OTHER)[, `:=`(raw_h = NA_real_, other_vals = NA_integer_, other_n = NA_integer_,
               ratio = NA_real_, conc = sub("^S[12]_(C[1-5])_.*$", "\\1", file), cocktail = "other")], use.names = TRUE),
         file.path(res_dir, paste0(label, "_std_values.csv")))
  f <- std[state == "ESTIMATED"]
  out[, `:=`(
    gf_std_filled   = nrow(f),
    gf_std_match    = f[!is.na(raw_h) & ratio >= 0.5 & ratio <= 2, .N],
    gf_std_low      = f[!is.na(raw_h) & ratio < 0.5, .N],
    gf_std_high     = f[!is.na(raw_h) & ratio > 2, .N],
    gf_std_noraw    = f[is.na(raw_h), .N],
    gf_std_missing  = std[!is.na(raw_h) & !state %in% c("DETECTED", "ESTIMATED"), .N],
    gf_det_ratio    = round(std[state == "DETECTED" & !is.na(raw_h), median(ratio)], 2),
    gf_other_pct    = round(100 * unique(std[, .(compound, other_vals, other_n)])[, sum(other_vals) / sum(other_n)], 1),
    # signal vs noise: filled values in the standard's own cocktail above / at or below the
    # row's noise level (95th percentile of its values in the other cocktail)
    gf_rescued      = f[area > noise, .N],
    gf_noise        = f[!(area > noise), .N],
    # lowest concentration: % of C5 injections detected, and detected or rescued above noise
    c5_det_pct      = round(100 * std[conc == "C5", mean(state == "DETECTED", na.rm = TRUE)], 1),
    c5_det_resc_pct = round(100 * std[conc == "C5", mean(state %in% "DETECTED" | (state %in% "ESTIMATED" & area > noise))], 1))]

  # ---- 2. duplicate rows ------------------------------------------------------------
  o <- order(ft$mz); mz <- ft$mz[o]; rt <- ft$rt[o]
  pairs <- list(); n <- length(o)
  for (i in seq_len(n - 1)) {
    j <- i + 1
    while (j <= n && mz[j] - mz[i] <= tol(mz[i])) {
      if (abs(rt[j] - rt[i]) <= 1) pairs[[length(pairs) + 1]] <- c(o[i], o[j])
      j <- j + 1
    }
  }
  pr <- if (length(pairs)) as.data.table(do.call(rbind, pairs)) else data.table(V1 = integer(), V2 = integer())
  setnames(pr, c("a", "b"))
  if (nrow(pr)) {
    pr[, `:=`(det_a = rowSums(DET[a, smp, drop = FALSE]), det_b = rowSums(DET[b, smp, drop = FALSE]),
              co_det = rowSums(DET[a, smp, drop = FALSE] & DET[b, smp, drop = FALSE]))]
    pr[, kind := fifelse(co_det <= 0.1 * pmin(det_a, det_b), "duplicate", "separate peaks")]
    pr[, `:=`(id_a = ft$id[a], id_b = ft$id[b], mz = round(ft$mz[a], 4),
              rt_a = round(ft$rt[a], 3), rt_b = round(ft$rt[b], 3), drt = round(abs(ft$rt[a] - ft$rt[b]), 3))]
    # truth-list features the pair sits on (m/z match, expected RT within 0.5 min of either row)
    pr[, standard := vapply(seq_len(.N), function(k) {
      hit <- TL[abs(mz - pr$mz[k]) <= tol(pr$mz[k]) & (abs(rt - pr$rt_a[k]) <= 0.5 | abs(rt - pr$rt_b[k]) <= 0.5),
                unique(paste0(compound, " ", ion))]
      hit <- hit[nzchar(trimws(hit))]          # paste0 of zero rows gives " "
      paste(sort(unique(hit)), collapse = " + ")
    }, "")]
    fwrite(pr[order(kind, -pmin(det_a, det_b)), .(kind, standard, id_a, id_b, mz, rt_a, rt_b, drt, det_a, det_b, co_det)],
           file.path(res_dir, paste0(label, "_duplicate_pairs.csv")))
  }
  out[, `:=`(pairs_0p1 = pr[drt <= 0.1, .N], pairs_0p2 = pr[drt <= 0.2, .N],
             pairs_0p2_std = pr[drt <= 0.2 & nzchar(standard), .N])]
  # rows mixing peaks: detected in >= 5 injections and the 10-90% spread of the detections'
  # RT is > 0.3 min (normal drift spreads ~0.1 min)
  RT <- suppressWarnings(matrix(as.numeric(as.matrix(fread(ft_file, select = sub("feature_state$", "rt", st_cols),
                                                           colClasses = "character"))), nrow(ft)))
  RT[!DET] <- NA
  sp <- apply(RT[, smp, drop = FALSE], 1, function(x) { x <- x[!is.na(x)]; if (length(x) >= 5) diff(quantile(x, c(.1, .9))) else NA })
  out[, `:=`(mixed_rows_0p3 = sum(sp > 0.3, na.rm = TRUE), mixed_rows_0p5 = sum(sp > 0.5, na.rm = TRUE))]
  out
}

for (sd in commandArgs(trailingOnly = TRUE)) {
  man <- fread(file.path(sd, "manifest.csv")); res_dir <- file.path(sd, "results")
  done <- file.exists(file.path(man$output_dir, paste0(man$label, "_full_feature_table.csv")))
  r <- rbindlist(lapply(which(done), function(i) { message(man$label[i]); score_run(man$label[i], man$output_dir[i], res_dir) }))
  fwrite(r, file.path(res_dir, "extra_summary.csv"))
  print(r)
}
