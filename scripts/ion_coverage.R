#!/usr/bin/env Rscript
################################################################################
# ion_coverage.R
# Row-level recovery of every expected ion (main ion, [M+H]+ and adducts in
# config/expected_features.csv, keep = TRUE), by concentration: of the own-cocktail injections
# where the raw EIC has the ion (config/eic_groups/ion_presence_by_injection.csv, written by
# build_expected_features.R), the % where the ion's row in the feature table has
#   det   a DETECTED peak
#   val   a DETECTED peak, or a gap-filled (ESTIMATED) value above the row's background
# Injections where the raw data do not have the ion are left out: an ion that is not there
# can't be missed.
#
# The ion's row: the row at its m/z (5 ppm / 0.001 Da) within 0.5 min of its expected RT,
# detected in the most own-cocktail injections (as score_gapfill_dups.R). No such row = 0.
# Background: 95th percentile of the row's areas in the other cocktail (0 if < 3 values there).
#
# Writes sweeps/<sweep>/results/ion_coverage.csv: one row per run x ion x concentration with
#   n_raw (injections with the ion in the raw data), det, val, and filled_no_raw (values above
#   background in injections where the raw data do not have the ion).
# Usage: Rscript scripts/ion_coverage.R sweeps/<sweep> [sweeps/<sweep2> ...]
################################################################################
suppressPackageStartupMessages(library(data.table))

TL  <- fread("config/expected_features.csv")[as.logical(keep) == TRUE & feature_type %in% c("main ion", "[M+H]+", "adduct")]
PR  <- fread("config/eic_groups/ion_presence_by_injection.csv")
tol <- function(m) pmax(m * 5e-6, 0.001)
ion_family <- function(ion, type) fcase(
  type == "main ion", "Main ion",
  ion == "[M+H]+", "[M+H]+ (when not the main ion)",
  ion == "[M+Na]+", "[M+Na]+",
  ion %in% c("[M+NH4]+", "[M+K]+", "[M-H+2Na]+"), "[M+NH4]+, [M+K]+, [M-H+2Na]+",
  grepl("^\\[[23]M", ion), "Multimers ([2M+H]+, [2M+Na]+, ...)",
  grepl("^\\[M-[^e]", ion) & !grepl("Fe", ion), "Losses ([M-H2O+H]+, ...)",
  default = "Other ([M-e]+, 2+ ions, Fe, Ca)")

score_run <- function(label, nf, out_dir) {
  ft_file <- file.path(out_dir, paste0(label, "_full_feature_table.csv"))
  hdr <- names(fread(ft_file, nrows = 0))
  st_cols <- grep("^datafile:.*:feature_state$", hdr, value = TRUE)
  a_cols  <- sub("feature_state$", "area", st_cols)
  ft <- fread(ft_file, select = c("mz", "rt", st_cols, a_cols), colClasses = "character")
  files <- sub("^datafile:(.*):feature_state$", "\\1", st_cols)
  ST <- as.matrix(ft[, ..st_cols])
  A  <- suppressWarnings(matrix(as.numeric(as.matrix(ft[, ..a_cols])), nrow(ft)))
  mz <- as.numeric(ft$mz); rt <- as.numeric(ft$rt)
  cocktail <- sub("_.*$", "", files); smp <- cocktail %in% c("S1", "S2")
  conc <- sub("^S[12]_(C[1-5])_.*$", "\\1", files)
  DET <- ST == "DETECTED" & !is.na(ST); VAL <- DET | (ST == "ESTIMATED" & !is.na(ST))
  rbindlist(use.names = TRUE, lapply(seq_len(nrow(TL)), function(k) {
    t <- TL[k]; own <- smp & cocktail == t$cocktail; oth <- smp & cocktail != t$cocktail
    raw <- PR[compound == t$compound & ion == t$ion]
    present <- raw$present[match(files, raw$file)]; present[is.na(present)] <- FALSE   # no standard apex: absent
    det <- val <- rep(FALSE, length(files))
    cand <- which(abs(mz - t$mz) <= tol(t$mz) & abs(rt - t$rt) <= 0.5)
    if (length(cand)) {
      r <- cand[which.max(rowSums(DET[cand, own, drop = FALSE]))]
      ov <- A[r, oth & VAL[r, ]]; thr <- if (length(ov) >= 3) unname(quantile(ov, 0.95)) else 0
      det <- DET[r, ]; val <- det | (VAL[r, ] & A[r, ] > thr)
    }
    d <- data.table(conc = conc[own], present = present[own], det = det[own], val = val[own])
    d[, .(n_own = .N, n_raw = sum(present), det = sum(present & det), val = sum(present & val),
          filled_no_raw = sum(!present & val)), by = conc][
      , `:=`(label = label, noise_factor = nf, compound = t$compound, ion = t$ion,
             family = ion_family(t$ion, t$feature_type), has_row = length(cand) > 0)]
  }))
}

for (sd in commandArgs(TRUE)) {
  man <- fread(file.path(sd, "manifest.csv"))
  res <- rbindlist(lapply(seq_len(nrow(man)), function(i)
    score_run(man$label[i], if ("ms1_noise_factor" %in% names(man)) man$ms1_noise_factor[i] else NA, man$output_dir[i])))
  fwrite(res, file.path(sd, "results", "ion_coverage.csv"))
  cat("==", sd, ":", nrow(man), "runs ->", file.path(sd, "results", "ion_coverage.csv"), "\n")
}
