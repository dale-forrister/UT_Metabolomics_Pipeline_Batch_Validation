#!/usr/bin/env Rscript
################################################################################
# score_mzmine_sweeps.R
# For every mzmine run in a sweep, which spiked standards did mzmine annotate?
# Writes ONE csv per run (named by the run label, which carries the parameter
# value) into <sweep_dir>/results. Built on eCOMET (GetMZmineFeature) + mzmine
# annotations.
#
# Per standard, three blocks of columns:
#   main_*   the main adduct (truth table column main_adduct == TRUE)
#   mh_*     the [M+H]+ ion (same as main_* when [M+H]+ is the main adduct)
#   other_*  every other annotated adduct
# Each of main_* / mh_* has a split analysis (*_split_type, see split_info()).
#
# Usage (run from the project root; run_sweep.py calls this automatically):
#   Rscript scripts/score_mzmine_sweeps.R --sweep_dir=sweeps/r1_ms1_noise
#   Rscript scripts/score_mzmine_sweeps.R --sweep_dir=sweeps/r1_ms1_noise --only=r1_ms1_noise_ms1nf5
################################################################################

suppressPackageStartupMessages({
  library(ecomet)
  library(data.table)   # before dplyr, so dplyr's between/first/last keep priority
  library(dplyr)
  library(ggplot2)
})

opt <- list(
  sweep_dir     = "",                                # sweeps/<name>: has manifest.csv (label, output_dir, params)
  truth_table   = "config/standards_truth_table.csv",# needs theoretical_mz + main_adduct columns
  sample_col    = "filename",
  group_col     = "Cocktail",
  conc_col      = "Concentration",
  date_col      = "run_date",                        # acquisition time, used to detect RT drift
  pa_threshold  = "1",                               # area > this counts as present
  annot_methods = "spectral_library_annotation",     # comma-separated
  only          = "",                                # comma-separated run labels; "" = all
  # annotation-independent check (mzrt_* columns): a DETECTED peak at the ion's m/z and expected RT
  rt_ref        = "libraries/UT_Austin_in_house_V2_cocktailRT_20261031_rt_patch.csv", # expected RT = median new_rt per compound
  mzrt_ppm      = "10",                              # m/z window around the theoretical m/z
  mzrt_rt_win   = "0.5",                             # +/- min around the expected RT (shrunk for same-m/z isomers); 99% of annotated standard peaks are within 0.43 min
  found_min_pct = "5",                               # an ion counts as found when present in >= this % of own samples
  other_max_pct = "10",                              # m/z+RT hits in >= this % of other-cocktail samples are flagged
  truth_list    = "config/expected_features.csv",    # curated truth list (keep == TRUE rows are scored)
  eic_apexes    = "config/eic_groups/eic_apexes.csv",# the standard's apex RT in each injection, from the raw EIC
  apex_match    = "0.1",                             # an mzmine peak matches an expected feature within this many min
  found_min_rec = "50"                               # an expected feature counts as found at >= this % recovery
)
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if (length(kv) != 3 || !kv[2] %in% names(opt)) stop("Unknown argument: ", a)
  opt[[kv[2]]] <- kv[3]
}
pa_threshold  <- as.numeric(opt$pa_threshold)
annot_methods <- strsplit(opt$annot_methods, ",")[[1]]
mzrt_ppm      <- as.numeric(opt$mzrt_ppm)
mzrt_rt_win   <- as.numeric(opt$mzrt_rt_win)
found_min_pct <- as.numeric(opt$found_min_pct)
other_max_pct <- as.numeric(opt$other_max_pct)

# status of one ion: annotation vs annotation-independent m/z+RT check
#   annotated                  on an annotated row in >= found_min_pct of own samples (detected)
#   annotated + m/z+RT extra   ... and m/z+RT finds it in >= found_min_pct more samples on unannotated rows
#   missed by annotation       not annotated, but m/z+RT finds it (possibly present; check)
#   not found                  neither
#   (no such ion)              e.g. no [M+H]+ in the truth table
# "(also in other cocktail)" is appended when the m/z+RT hit is not specific.
ion_status <- function(has_ion, annot, mzrt, unann, other) {
  if (!has_ion) return("(no such ion)")
  a <- isTRUE(annot >= found_min_pct); m <- isTRUE(mzrt >= found_min_pct); u <- isTRUE(unann >= found_min_pct)
  st <- if (a && u) "annotated + m/z+RT extra" else if (a) "annotated" else if (m) "missed by annotation" else "not found"
  if ((m || u) && isTRUE(other >= other_max_pct)) st <- paste(st, "(also in other cocktail)")
  st
}
if (!nzchar(opt$sweep_dir)) stop("--sweep_dir is required, e.g. --sweep_dir=sweeps/r1_ms1_noise")
out_dir <- file.path(opt$sweep_dir, "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- sweep runs (from the manifest; only runs whose exports are complete) -----
sweeps <- read.csv(file.path(opt$sweep_dir, "manifest.csv"), stringsAsFactors = FALSE) |>
  rename(dir = output_dir) |> select(-any_of("batch_file"))
done <- file.exists(file.path(sweeps$dir, paste0(sweeps$label, "_annotations.csv"))) &
        file.exists(file.path(sweeps$dir, paste0(sweeps$label, "_full_feature_table.csv")))
if (any(!done)) message("Not finished (skipped): ", paste(sweeps$label[!done], collapse = ", "))
sweeps <- sweeps[done, ]
if (nzchar(opt$only)) sweeps <- sweeps[sweeps$label %in% strsplit(opt$only, ",")[[1]], ]
if (!nrow(sweeps)) stop("No finished runs to score in ", opt$sweep_dir)

# ---- standards ---------------------------------------------------------------
truth <- read.csv(opt$truth_table, stringsAsFactors = FALSE)
need <- c("theoretical_mz", "main_adduct")
if (!all(need %in% names(truth)))
  stop("truth table is missing column(s): ", paste(setdiff(need, names(truth)), collapse = ", "))
truth$main_adduct <- as.logical(truth$main_adduct)
stds <- distinct(truth, compound, cocktail)
# expected (cocktail) RT per compound; NOT the truth table's library_rt (pure-standard gradient)
rt_ref <- read.csv(opt$rt_ref, stringsAsFactors = FALSE)
exp_rt <- tapply(rt_ref$new_rt, rt_ref$compound, median, na.rm = TRUE)
theo <- function(cpd, add) {
  x <- truth$theoretical_mz[truth$compound == cpd & truth$adduct == add]
  if (length(x)) x[1] else NA_real_
}

# ---- split analysis ----------------------------------------------------------
# P: logical matrix, features x own-cocktail samples (TRUE = present)
# run_rank: acquisition order of those samples
#   single feature            one feature carries the ion
#   within-sample split       >= 20% of detected samples have 2+ features (peak split / co-eluting peaks)
#   RT drift (run order)      features replace each other across samples, and the samples on the
#                             minority feature(s) sit at a different point in the run order
#   between-sample split      features replace each other, but not linked to run order
#   sporadic split            minority feature(s) in <= 5% of detected samples
split_info <- function(P, run_rank) {
  n_feat <- nrow(P)
  per_sample <- colSums(P)
  det <- per_sample > 0
  n_det <- sum(det)
  out <- list(n_samples_multi = sum(per_sample > 1), n_samples_alt = 0L, split_type = "single feature")
  if (n_feat <= 1 || n_det == 0) {
    if (n_det == 0) out$split_type <- "not detected"
    return(out)
  }
  dom <- which.max(rowSums(P))
  alt <- det & !P[dom, ]                       # detected, but not on the dominant feature
  out$n_samples_alt <- sum(alt)
  if (out$n_samples_multi / n_det >= 0.2) {
    out$split_type <- "within-sample split"
  } else if (sum(alt) / n_det <= 0.05) {
    out$split_type <- "sporadic split"
  } else {
    shift <- abs(median(run_rank[alt], na.rm = TRUE) - median(run_rank[det & !alt], na.rm = TRUE))
    out$split_type <- if (is.finite(shift) && shift > 0.25 * length(run_rank))
      "RT drift (run order)" else "between-sample split"
  }
  out
}

# ---- score one run -----------------------------------------------------------
score_run <- function(dir, label) {
  f <- function(suffix) file.path(dir, paste0(label, suffix))
  mmo <- suppressMessages(suppressWarnings(GetMZmineFeature(
    mzmine_dir = f("_full_feature_table.csv"), metadata_dir = f("_metadata.csv"),
    group_col = opt$group_col, sample_col = opt$sample_col,
    drop_missing_samples = TRUE, pa_threshold = pa_threshold)))

  ann <- read.csv(f("_annotations.csv"), stringsAsFactors = FALSE) |>
    transmute(id = as.character(id),
              compound = trimws(sub("\\(Chimeric.*\\)", "", compound_name)),
              adduct, score, method) |>
    filter(method %in% annot_methods, compound %in% stds$compound) |>
    group_by(compound, id) |> slice_max(score, n = 1, with_ties = FALSE) |> ungroup() |>
    left_join(mmo$feature_info[, c("id", "rt")], by = "id")

  md   <- mmo$metadata
  grp  <- as.character(md$group)
  conc <- md[[opt$conc_col]]
  conc_levels <- sort(unique(conc))
  run_time <- suppressWarnings(as.POSIXct(sub("T", " ", md[[opt$date_col]]),
                                          tryFormats = c("%Y-%m-%d %H:%M:%OS", "%Y-%m-%d %H:%M"), tz = "UTC"))
  pa <- as.matrix(mmo$feature_presence[, md$sample]) > 0
  rownames(pa) <- mmo$feature_presence$id

  # per-sample RT and m/z of every annotated standard feature (not kept by GetMZmineFeature)
  ids_all <- unique(ann$id)
  cols <- c(paste0("datafile:", md$sample_full_exact, ":rt"), paste0("datafile:", md$sample_full_exact, ":mz"))
  cols <- c(cols, paste0("datafile:", md$sample_full_exact, ":area"),
            paste0("datafile:", md$sample_full_exact, ":feature_state"))
  ft <- data.table::fread(f("_full_feature_table.csv"), select = c("id", cols), data.table = FALSE)
  ft <- ft[as.character(ft$id) %in% ids_all, ]
  RT <- as.matrix(ft[paste0("datafile:", md$sample_full_exact, ":rt")]); rownames(RT) <- ft$id
  MZ <- as.matrix(ft[paste0("datafile:", md$sample_full_exact, ":mz")]); rownames(MZ) <- ft$id
  AR <- as.matrix(ft[paste0("datafile:", md$sample_full_exact, ":area")]); rownames(AR) <- ft$id
  ST <- as.matrix(ft[paste0("datafile:", md$sample_full_exact, ":feature_state")]); rownames(ST) <- ft$id

  # ---- annotation-independent check -------------------------------------------
  # Per sample: is there a DETECTED peak, on ANY feature row, within mzrt_ppm of the
  # ion's theoretical m/z and within the RT window of the compound's expected RT?
  # Catches ions mzmine detected but did not annotate (no MS2, poor match, row RT
  # off by > the library RT tolerance). The window is shrunk to half the RT distance
  # to another standard of the same cocktail with an ion at the same m/z (isomers).
  fa <- data.table::fread(f("_full_feature_table.csv"), data.table = FALSE,
                          select = c("id", "mz", "rt", paste0("datafile:", md$sample_full_exact, ":rt"),
                                     paste0("datafile:", md$sample_full_exact, ":feature_state"),
                                     paste0("datafile:", md$sample_full_exact, ":rt_range:min"),
                                     paste0("datafile:", md$sample_full_exact, ":rt_range:max")))
  RTall  <- as.matrix(fa[paste0("datafile:", md$sample_full_exact, ":rt")])
  DETall <- as.matrix(fa[paste0("datafile:", md$sample_full_exact, ":feature_state")]) == "DETECTED"
  # RT window of one ion: mzrt_rt_win, shrunk to half the RT distance to a same-m/z standard
  # of the same cocktail (isomers)
  ion_window <- function(cpd, tm, er) {
    ck  <- stds$cocktail[stds$compound == cpd]
    iso <- unique(truth$compound[truth$compound != cpd & truth$cocktail == ck &
                                 abs(truth$theoretical_mz - tm) / tm * 1e6 <= mzrt_ppm])
    min(c(mzrt_rt_win, abs(exp_rt[intersect(iso, names(exp_rt))] - er) / 2))
  }
  mzrt_block <- function(prefix, cpd, add, own) {
    other <- grp %in% stds$cocktail & !own
    tm <- if (length(add)) theo(cpd, add) else NA_real_
    er <- if (cpd %in% names(exp_rt)) exp_rt[[cpd]] else NA_real_
    x <- rep(FALSE, nrow(md)); x_ann <- x; rows <- character(0); w <- NA_real_
    rt_hit <- rep(NA_real_, nrow(md)); main_row_pct <- NA_real_
    if (is.finite(tm) && is.finite(er)) {
      w <- ion_window(cpd, tm, er)
      cand <- which(abs(fa$mz - tm) / tm * 1e6 <= mzrt_ppm)
      if (length(cand)) {
        hit <- DETall[cand, , drop = FALSE] & abs(RTall[cand, , drop = FALSE] - er) <= w
        hit[is.na(hit)] <- FALSE
        x <- colSums(hit) > 0
        ann_rows <- as.character(fa$id[cand]) %in% ann$id[ann$compound == cpd & ann$adduct == add]
        x_ann <- colSums(hit[ann_rows, , drop = FALSE]) > 0
        n_hit <- rowSums(hit[, own, drop = FALSE])
        rows <- as.character(fa$id[cand])[n_hit > 0][order(-n_hit[n_hit > 0])]   # largest first
        # per sample: RT of the hit closest to the expected RT (for the RT spread across samples)
        dev <- abs(RTall[cand, , drop = FALSE] - er); dev[!hit] <- Inf
        best <- apply(dev, 2, which.min)
        rt_hit <- ifelse(x, RTall[cbind(cand[best], seq_len(ncol(dev)))], NA_real_)
        # alignment: share of own samples found that sit on the single most-used row
        if (sum(x[own])) main_row_pct <- round(100 * max(rowSums(hit[, own, drop = FALSE])) / sum(x[own]))
      }
    }
    pct <- sapply(conc_levels, function(cl) round(100 * mean(x[own & conc == cl])))
    out <- c(list(pct_own = round(100 * mean(x[own]))),
             setNames(as.list(pct), paste0("pct_", conc_levels)),
             list(pct_other = round(100 * mean(x[other])),
                  pct_unannotated = round(100 * mean(x[own] & !x_ann[own])),   # found here, but on no row annotated as this ion
                  rt_window = round(w, 3), expected_rt = round(er, 3),
                  rt_sd = if (sum(!is.na(rt_hit[own])) >= 3) round(sd(rt_hit[own], na.rm = TRUE), 3) else NA_real_,   # RT spread across own samples (min)
                  pct_main_row = main_row_pct,                                                                       # % of found own samples on one feature row
                  n_rows = length(rows), rows = paste(rows, collapse = ";")))
    setNames(out, paste0("mzrt_", prefix, "_", names(out)))
  }

  # ---- feature rows matched to one ion (rows_*) ---------------------------------
  # A row is matched if it is (A) annotated as this ion, or (M) its row m/z is within
  # mzrt_ppm of the theoretical m/z and its row RT within the ion's RT window of the
  # expected RT (the backup for a wider annotation RT tolerance), and it is DETECTED in at
  # least one own-cocktail sample. One row = not split. Several rows = split over rows, or
  # a different peak at the same m/z inside the window (rows_split / rows tell which).
  # Merge check (rows_purity): on the standard's main row (the row with most of its peaks
  # inside the RT window), the % of DETECTED own-sample peaks whose per-sample RT is inside
  # the window. A row RT is an average, so a row that joined the standard with another
  # compound at the same m/z can still sit inside the window; the other compound's peaks do
  # not, and lower the purity. (A standard that drifts beyond the window, L-tryptophan,
  # also lowers it a little.)
  rows_block <- function(prefix, cpd, add, own) {
    tm <- if (length(add)) theo(cpd, add) else NA_real_
    er <- if (cpd %in% names(exp_rt)) exp_rt[[cpd]] else NA_real_
    ids <- as.character(fa$id)
    is_ann <- ids %in% ann$id[ann$compound == cpd & ann$adduct %in% add]
    w <- if (is.finite(tm) && is.finite(er)) ion_window(cpd, tm, er) else NA_real_
    near <- if (is.finite(w)) abs(fa$mz - tm) / tm * 1e6 <= mzrt_ppm & abs(fa$rt - er) <= w else is_ann & FALSE
    n_det <- rowSums(DETall[, own, drop = FALSE])
    sel <- which((is_ann | near) & n_det > 0)
    sel <- sel[order(-n_det[sel])]
    P <- DETall[sel, own, drop = FALSE]
    sp <- split_info(P, rank(run_time[own]))
    found <- sum(colSums(P) > 0)
    foreign <- P & !(abs(RTall[sel, own, drop = FALSE] - er) <= w)   # peaks outside the RT window
    foreign[is.na(foreign)] <- FALSE
    n_foreign <- rowSums(foreign)
    # per row: id@rowRT A|M (detected own samples[, n outside the RT window]); "=other" when
    # annotated as another standard
    tag <- function(j) {
      k <- sel[j]; o <- unique(ann$compound[ann$id == ids[k] & ann$compound != cpd])
      paste0(ids[k], "@", round(fa$rt[k], 2), " ", if (is_ann[k]) "A" else "M", " (", n_det[k],
             if (n_foreign[j]) paste0(", ", n_foreign[j], " outside") else "", ")",
             if (length(o)) paste0(" =", paste(o, collapse = "/")) else "")
    }
    out <- list(n = length(sel), n_annotated = sum(is_ann[sel]), n_mzrt_only = sum(!is_ann[sel]),
                pct_main = if (found) round(100 * max(rowSums(P)) / found) else NA_real_,
                purity = if (sum(P)) { j <- which.max(rowSums(P & !foreign)); round(100 * (1 - n_foreign[j] / sum(P[j, ]))) } else NA_real_,
                n_outside = if (sum(P)) n_foreign[which.max(rowSums(P & !foreign))] else 0L,
                split = sp$split_type, n_samples_multi = sp$n_samples_multi, n_samples_alt = sp$n_samples_alt,
                detail = paste(vapply(seq_along(sel), tag, ""), collapse = "; "))
    setNames(out, paste0(prefix, "_rows_", names(out)))
  }

  # ---- cross-annotation: feature rows assigned to 2+ standards ---------------------
  # annotation: rows the library search annotated as a standard (any adduct).
  # backup:     row m/z within mzrt_ppm of any truth-table ion of a standard and row RT within
  #             mzrt_rt_win (0.5 min, not shrunk for isomers) of its expected RT, DETECTED in
  #             >= 1 sample of its cocktail.
  # A row on 2+ standards = the same feature is assigned to different compounds (a merge, or
  # isomers the RT tolerance cannot separate). within = same cocktail, between = S1 and S2.
  ions_t <- truth[is.finite(truth$theoretical_mz) & truth$compound %in% names(exp_rt), ]
  bk <- lapply(seq_len(nrow(ions_t)), function(j) {
    t <- ions_t[j, ]
    hit <- abs(fa$mz - t$theoretical_mz) / t$theoretical_mz * 1e6 <= mzrt_ppm &
           abs(fa$rt - exp_rt[[t$compound]]) <= mzrt_rt_win &
           rowSums(DETall[, grp == t$cocktail, drop = FALSE]) > 0
    if (any(hit)) data.frame(id = as.character(fa$id[hit]), compound = t$compound) else NULL
  }) |> bind_rows()
  ck_of <- setNames(stds$cocktail, stds$compound)
  cross_rows <- function(d, source) {
    d <- distinct(d, id, compound)
    d <- d[d$id %in% d$id[duplicated(d$id)], ]
    if (!nrow(d)) return(data.frame(id = character(), standards = character(), type = character(), source = character()))
    d |> group_by(id) |> summarise(standards = paste(sort(compound), collapse = "+"),
                                   type = if (length(unique(ck_of[compound])) > 1) "between" else "within",
                                   .groups = "drop") |> mutate(source = source)
  }
  cross_a <- cross_rows(ann[, c("id", "compound")], "annotation")
  cross_b <- cross_rows(bind_rows(ann[, c("id", "compound")], bk), "annotation + backup")
  cross_with <- function(cr, cpd) {
    v <- strsplit(cr$standards, "+", fixed = TRUE)
    paste(setdiff(unique(unlist(v[vapply(v, function(z) cpd %in% z, TRUE)])), cpd), collapse = ";")
  }

  # ---- truth-list scoring (opt$truth_list, rows with keep == TRUE) ---------------------
  # Each injection is anchored on the standard's own apex RT in that injection (raw EIC,
  # opt$eic_apexes), so drift does not matter; an expected feature sits at standard RT +
  # its offset. mzmine peaks = DETECTED peaks at the feature's m/z (max of 15 ppm / 0.003 Da).
  #   ions (main ion, [M+H]+, adducts): found in an injection when a peak lies within
  #     apex_match min of the standard's RT
  #   features at the main-ion m/z (the standard + its secondary peaks): each peak is assigned
  #     to the nearest expected offset within apex_match min; otherwise it is "unexpected"
  #     (if within 0.3 min of the expected features)
  #     found_n      injections with a peak of that feature
  #     recovery     found_n as % of the injections where the raw EIC has it (truth list %)
  #     merged_n     injections where it has no peak but its RT lies inside the RT range of a
  #                  peak of another expected feature (resolver did not split them)
  #     oversplit_n  injections with 2+ peaks of the feature (cut in two)
  #     misplaced_n  its peaks on a row that mostly holds another expected feature (alignment
  #                  swapped them across injections)
  #     one_row_pct  % of its peaks on its main row
  #   unexpected: peaks at the main-ion m/z matching nothing on the list; extra_rows = rows
  #     made mostly of them, in >= 5% of injections (noise, tail splits, drift splits)
  RLO <- as.matrix(fa[paste0("datafile:", md$sample_full_exact, ":rt_range:min")])
  RHI <- as.matrix(fa[paste0("datafile:", md$sample_full_exact, ":rt_range:max")])
  am <- as.numeric(opt$apex_match)
  tl <- if (file.exists(opt$truth_list)) fread(opt$truth_list)[as.logical(keep) == TRUE] else NULL
  refs <- if (file.exists(opt$eic_apexes)) unique(fread(opt$eic_apexes)[kind == "standard", .(compound, sample, ref_rt = apex_rt)],
                                                   by = c("compound", "sample")) else NULL
  mzw <- function(m) max(m * 15e-6, 0.003)
  truth_res <- if (is.null(tl) || is.null(refs)) NULL else rbindlist(lapply(split(tl, by = "compound"), function(t) {
    cpd <- t$compound[1]; n_own <- sum(grp == t$cocktail[1])
    r <- refs[compound == cpd]; jr <- match(r$sample, md$sample_full_exact); r <- r[!is.na(jr)]; jr <- jr[!is.na(jr)]
    if (!nrow(r)) return(NULL)
    peaks_at <- function(m) {                                  # DETECTED peaks per anchored injection
      cand <- which(abs(fa$mz - m) <= mzw(m))
      rbindlist(lapply(seq_along(jr), function(q) {
        j <- jr[q]; d <- DETall[cand, j]; d[is.na(d)] <- FALSE
        if (!any(d)) return(NULL)
        data.table(q = q, row = fa$id[cand[d]], off = RTall[cand[d], j] - r$ref_rt[q],
                   lo = RLO[cand[d], j] - r$ref_rt[q], hi = RHI[cand[d], j] - r$ref_rt[q])
      }))
    }
    out <- list()
    # ions other than the main ion: [M+H]+, adducts (truth % = of all own-cocktail injections)
    for (k in which(t$feature_type %in% c("[M+H]+", "adduct"))) {
      pk <- peaks_at(t$mz[k]); f <- if (nrow(pk)) uniqueN(pk[abs(off) <= am, q]) else 0L
      out[[length(out) + 1]] <- data.table(feature_type = t$feature_type[k], ion = t$ion[k], rt = t$rt[k], offset = 0,
        truth_pct = t$pct_injections[k], found_n = f, recovery = round(min(100, 100 * f / max(1, t$pct_injections[k] / 100 * n_own))))
    }
    # the standard and its secondary peaks at the main-ion m/z
    fm <- t[ion == t[feature_type == "main ion", ion][1] & feature_type %in% c("main ion", "secondary peak")]
    fm[feature_type == "main ion", offset := 0]
    pk <- peaks_at(fm$mz[1])
    n_truth <- ifelse(fm$feature_type == "main ion", nrow(r), fm$pct_injections / 100 * nrow(r))
    if (nrow(pk)) {
      pk[, feat := vapply(off, function(o) { d <- abs(o - fm$offset); if (min(d) <= am) which.min(d) else NA_integer_ }, 1L)]
      pk <- pk[!is.na(feat) | (off >= min(fm$offset) - 0.3 & off <= max(fm$offset) + 0.3)]
      row_major <- pk[!is.na(feat), .N, by = .(row, feat)][order(-N)][, .SD[1], by = row][, .(row, major = feat)]
      pk <- row_major[pk, on = "row"]
    }
    for (k in seq_len(nrow(fm))) {
      x <- if (nrow(pk)) pk[feat == k] else pk
      f <- uniqueN(x$q)
      merged <- if (nrow(pk)) sum(vapply(setdiff(seq_along(jr), x$q), function(qq)
        pk[q == qq & !is.na(feat) & feat != k & lo <= fm$offset[k] & hi >= fm$offset[k], .N] > 0, TRUE)) else 0L
      rows <- if (f) x[, .N, by = row][order(-N)] else NULL
      out[[length(out) + 1]] <- data.table(feature_type = fm$feature_type[k], ion = fm$ion[k], rt = fm$rt[k], offset = fm$offset[k],
        truth_pct = fm$pct_injections[k], found_n = f, recovery = round(min(100, 100 * f / max(1, n_truth[k]))),
        merged_n = merged, oversplit_n = if (f) sum(x[, .N, by = q]$N >= 2) else 0L,
        misplaced_n = if (f) sum(x$major != k, na.rm = TRUE) else 0L, n_rows = if (f) nrow(rows) else 0L,
        one_row_pct = if (f) round(100 * rows$N[1] / sum(rows$N)) else NA_real_)
    }
    un <- if (nrow(pk)) pk[is.na(feat)] else pk
    ex <- if (nrow(un)) un[, .(n_inj = uniqueN(q), mostly_unexpected = TRUE), by = row] else NULL
    if (!is.null(ex)) ex <- ex[!(row %in% pk[!is.na(feat), unique(row)]) & n_inj >= 0.05 * nrow(r)]
    out[[length(out) + 1]] <- data.table(feature_type = "unexpected", ion = fm$ion[1], rt = NA_real_, offset = NA_real_,
      truth_pct = NA_real_, found_n = nrow(un), extra_rows = if (is.null(ex)) 0L else nrow(ex))
    rbindlist(out, fill = TRUE)[, `:=`(compound = cpd, cocktail = t$cocktail[1])]
  }), fill = TRUE)
  if (!is.null(truth_res)) setcolorder(truth_res, c("compound", "cocktail"))

  # all columns for one ion (main or [M+H]+) of one standard
  ion_block <- function(prefix, a, add, own, theo_mz) {
    ids <- a$id[a$adduct %in% add]
    P <- pa[ids, own, drop = FALSE]
    x <- if (length(ids)) colSums(pa[ids, , drop = FALSE]) > 0 else rep(FALSE, ncol(pa))
    pct <- sapply(conc_levels, function(cl) round(100 * mean(x[own & conc == cl])))
    # same, counting only samples where mzmine DETECTED the ion (gap-filled values excluded)
    xd <- if (length(ids)) colSums(ST[ids, , drop = FALSE] == "DETECTED" & is.finite(AR[ids, , drop = FALSE]) & AR[ids, , drop = FALSE] > 0) > 0 else rep(FALSE, ncol(pa))
    pct_det <- sapply(conc_levels, function(cl) round(100 * mean(xd[own & conc == cl])))
    rt_v <- RT[ids, own, drop = FALSE][P]; rt_v <- rt_v[is.finite(rt_v)]
    mz_v <- MZ[ids, own, drop = FALSE][P]; mz_v <- mz_v[is.finite(mz_v)]
    s <- function(v, d) if (length(v)) round(c(mean(v), min(v), max(v)), d) else rep(NA_real_, 3)
    rt_s <- s(rt_v, 3); mz_s <- s(mz_v, 5)
    ppm <- round((mz_s - theo_mz) / theo_mz * 1e6, 2)
    sp <- split_info(P, rank(run_time[own]))
    # per feature: id@rt(n own samples present)
    detail <- if (length(ids)) paste0(ids, "@", round(a$rt[match(ids, a$id)], 2), "(", rowSums(P), ")", collapse = "; ") else ""
    out <- c(
      list(adduct = if (length(add)) add else NA_character_,
           found = length(ids) > 0,
           n_features = length(ids),
           feature_detail = detail,
           pct_own = round(100 * mean(x[own]))),
      setNames(as.list(pct), paste0("pct_", conc_levels)),
      list(pct_det_own = round(100 * mean(xd[own]))),
      setNames(as.list(pct_det), paste0("pct_det_", conc_levels)),
      list(rt_mean = rt_s[1], rt_min = rt_s[2], rt_max = rt_s[3],
           theoretical_mz = round(theo_mz, 5),
           mz_mean = mz_s[1], mz_min = mz_s[2], mz_max = mz_s[3],
           ppm_mean = ppm[1], ppm_min = ppm[2], ppm_max = ppm[3],
           split_type = sp$split_type, n_samples_multi = sp$n_samples_multi, n_samples_alt = sp$n_samples_alt))
    setNames(out, paste0(prefix, "_", names(out)))
  }

  # [M+H]+ area per sample, all samples (for the S1 vs S2 boxplot). Several [M+H]+
  # features of one standard are summed; a sample counts as gap-filled only when
  # none of its features was DETECTED there.
  mh_area <- lapply(seq_len(nrow(stds)), function(i) {
    ids <- intersect(ann$id[ann$compound == stds$compound[i] & ann$adduct == "[M+H]+"], rownames(AR))
    if (!length(ids)) return(NULL)
    ar <- AR[ids, , drop = FALSE]; ar[!is.finite(ar)] <- 0
    det <- colSums(ST[ids, , drop = FALSE] == "DETECTED" & ar > 0) > 0
    data.frame(compound = stds$compound[i], own = stds$cocktail[i], sample = md$sample,
               cocktail = grp, conc = conc, area = colSums(ar),
               state = ifelse(det, "detected", "gap-filled"))
  }) |> bind_rows() |> filter(area > 0)

  tbl <- lapply(seq_len(nrow(stds)), function(i) {
    cpd <- stds$compound[i]
    a   <- ann[ann$compound == cpd, ]
    own <- grp == stds$cocktail[i]
    main_add <- truth$adduct[truth$compound == cpd & truth$main_adduct][1]
    mh_add   <- if (any(truth$compound == cpd & truth$adduct == "[M+H]+")) "[M+H]+" else character()

    main <- ion_block("main", a, main_add, own, theo(cpd, main_add))
    mh   <- ion_block("mh",   a, mh_add,   own, theo(cpd, "[M+H]+"))
    mzrt_main <- mzrt_block("main", cpd, main_add, own)
    mzrt_mh   <- mzrt_block("mh",   cpd, mh_add,   own)
    rows_main <- rows_block("main", cpd, main_add, own)
    rows_mh   <- rows_block("mh",   cpd, mh_add,   own)
    st_main <- ion_status(length(main_add) > 0 && !is.na(main_add), main$main_pct_det_own, mzrt_main$mzrt_main_pct_own,
                          mzrt_main$mzrt_main_pct_unannotated, mzrt_main$mzrt_main_pct_other)
    st_mh   <- ion_status(length(mh_add) > 0, mh$mh_pct_det_own, mzrt_mh$mzrt_mh_pct_own,
                          mzrt_mh$mzrt_mh_pct_unannotated, mzrt_mh$mzrt_mh_pct_other)
    sts <- c(st_main, st_mh)
    std_status <- if (any(startsWith(sts, "annotated"))) "recovered by annotation" else
                  if (any(startsWith(sts, "missed by annotation"))) "possibly present, missed by annotation" else "not found"

    o <- a[!a$adduct %in% c(main_add, "[M+H]+"), ]
    other_n <- table(o$adduct)
    x_any <- if (nrow(a)) colSums(pa[a$id, , drop = FALSE]) > 0 else rep(FALSE, ncol(pa))

    # standard metric set (same for every sweep), per ion
    std_cols <- function(ion, st, ib, mz, rw) {
      cl <- paste0(ion, "_detected_", conc_levels)
      c(setNames(list(st, mz[[paste0("mzrt_", ion, "_pct_own")]]), paste0(ion, c("_status", "_detected_pct"))),
        setNames(lapply(conc_levels, function(k) mz[[paste0("mzrt_", ion, "_pct_", k)]]), cl),
        setNames(list(ib[[paste0(ion, "_pct_det_own")]], mz[[paste0("mzrt_", ion, "_pct_other")]],
                      rw[[paste0(ion, "_rows_n")]], rw[[paste0(ion, "_rows_pct_main")]],
                      rw[[paste0(ion, "_rows_purity")]], rw[[paste0(ion, "_rows_split")]],
                      rw[[paste0(ion, "_rows_detail")]]),
                 paste0(ion, c("_annotated_pct", "_other_cocktail_pct", "_rows", "_one_row_pct",
                               "_purity", "_split", "_row_detail"))))
    }
    data.frame(
      compound = cpd, cocktail = stds$cocktail[i],
      standard_status = std_status,
      std_cols("main", st_main, main, mzrt_main, rows_main),
      std_cols("mh", st_mh, mh, mzrt_mh, rows_mh),
      cross_annotated_with = cross_with(cross_a, cpd),
      cross_annotated_with_backup = cross_with(cross_b, cpd),
      main_pct_missed_by_annotation = mzrt_main$mzrt_main_pct_unannotated,
      mh_pct_missed_by_annotation = mzrt_mh$mzrt_mh_pct_unannotated,
      rows_main, rows_mh,
      main, mh_is_main = identical(main_add, "[M+H]+"), mh, mzrt_main, mzrt_mh,
      annotated     = nrow(a) > 0,
      n_features    = nrow(a),
      n_adducts     = length(unique(a$adduct)),
      best_score    = if (nrow(a)) max(a$score) else NA,
      pct_own_any   = round(100 * mean(x_any[own])),
      pct_other_any = round(100 * mean(x_any[!own])),
      other_adducts = if (length(other_n)) paste0(names(other_n), " (", other_n, ")", collapse = "; ") else "",
      other_feature_ids = paste(o$id, collapse = ";"),
      check.names = FALSE
    )
  }) |> bind_rows()
  cross <- bind_rows(cross_a, cross_b)
  cross <- cbind(cross, fa[match(cross$id, as.character(fa$id)), c("mz", "rt")])
  list(tbl = tbl, mh_area = mh_area, n_features_run = nrow(mmo$feature_presence), cross = cross, truth = truth_res)
}

# ---- [M+H]+ area boxplot: S1 vs S2 per standard, one panel per concentration --
# Shows whether a standard shows up in the cocktail it was not spiked into.
plot_mh_area <- function(d, label, file) {
  if (!nrow(d)) return(invisible(NULL))
  d$compound <- paste0(d$compound, " (", d$own, ")")
  d$compound <- factor(d$compound, levels = sort(unique(d$compound)))
  cols <- c(S1 = "#2a78d6", S2 = "#eb6834")
  lab_col <- unname(cols[d$own[match(levels(d$compound), d$compound)]])   # x label = colour of its own cocktail
  p <- ggplot(d, aes(compound, area, colour = cocktail)) +
    geom_vline(xintercept = seq_len(nlevels(d$compound) - 1) + 0.5, colour = "grey60", linewidth = 0.4) +
    geom_boxplot(aes(fill = cocktail), alpha = 0.15, outlier.shape = NA,
                 position = position_dodge(width = 0.8), width = 0.7, linewidth = 0.4) +
    geom_point(aes(shape = state, group = cocktail), size = 1.6, alpha = 0.8,
               position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8, seed = 1)) +
    scale_x_discrete(drop = FALSE, expand = expansion(add = 0.5)) +
    scale_y_log10() +
    scale_colour_manual(values = cols, aesthetics = c("colour", "fill")) +
    scale_shape_manual(values = c(detected = 16, `gap-filled` = 2)) +
    facet_grid(conc ~ ., drop = FALSE) +
    labs(x = "standard (cocktail it was spiked into)", y = "[M+H]+ area (log10)",
         colour = "sample cocktail", fill = "sample cocktail", shape = "feature state",
         title = paste0(label, ": [M+H]+ area by cocktail"),
         subtitle = "Zero areas (not found) omitted. Points in the other cocktail = possible gap-filling noise.") +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, colour = lab_col, face = "bold"), panel.grid = element_blank(),
          legend.position = "top")
  suppressWarnings(ggsave(file, p, width = 14, height = 16))   # vectorised label colour warns but works
  suppressWarnings(ggsave(sub("\\.pdf$", ".png", file), p, width = 14, height = 16, dpi = 110))   # png for the README
}

# ---- one csv (+ one boxplot pdf) per run --------------------------------------
for (i in seq_len(nrow(sweeps))) {
  message("Scoring ", sweeps$label[i])
  res <- score_run(sweeps$dir[i], sweeps$label[i])
  plot_mh_area(res$mh_area, sweeps$label[i], file.path(out_dir, paste0(sweeps$label[i], "_MH_area_boxplot.pdf")))
  write.csv(res$mh_area, file.path(out_dir, paste0(sweeps$label[i], "_MH_area.csv")), row.names = FALSE)
  write.csv(res$cross, file.path(out_dir, paste0(sweeps$label[i], "_cross_annotation.csv")), row.names = FALSE)
  if (!is.null(res$truth)) write.csv(res$truth, file.path(out_dir, paste0(sweeps$label[i], "_truth.csv")), row.names = FALSE)
  unlink(file.path(out_dir, paste0(sweeps$label[i], c("_separation.csv", "_resolver_check.csv", "_resolver_apexes.csv"))))
  tbl <- res$tbl
  # RT correction (if in the batch): number and RT range of the reference peaks it used, from the mzmine log
  rc <- c(NA, NA, NA); tm <- c(NA, NA, NA)
  lg <- file.path(opt$sweep_dir, "logs", paste0(sweeps$label[i], ".log"))
  if (file.exists(lg)) {
    lines <- readLines(lg, warn = FALSE)
    # run time (s) of the aligner and of gap filling, and of the whole batch (min), for scaling
    step_s <- function(pat) { h <- grep(paste0("Step [0-9]+: (", pat, ") took [0-9.]+ seconds"), lines, value = TRUE)
      if (length(h)) as.numeric(sub(".* took ([0-9.]+) seconds.*", "\\1", h[1])) else NA }
    wb <- grep('"WHOLE BATCH"', lines, value = TRUE)
    tm <- c(step_s("Join aligner|RANSAC aligner"), step_s("Feature finder \\(multithreaded\\)"),
            if (length(wb)) round(as.numeric(strsplit(wb[1], "\t")[[1]][3]) / 60, 1) else NA)
    hit <- grep("Found [0-9]+ good standards", lines, value = TRUE)
    if (length(hit)) rc <- as.numeric(c(sub(".*Found ([0-9]+) good standards.*", "\\1", hit[1]),
                                        sub(".*min=([0-9.]+).*", "\\1", hit[1]), sub(".*max=([0-9.]+).*", "\\1", hit[1])))
  }
  tbl <- cbind(sweeps[i, setdiff(names(sweeps), "dir"), drop = FALSE], run_n_features = res$n_features_run,
               rtcorr_n_standards = rc[1], rtcorr_rt_min = rc[2], rtcorr_rt_max = rc[3],
               align_seconds = tm[1], gapfill_seconds = tm[2], batch_minutes = tm[3], tbl, row.names = NULL)
  out_file <- file.path(out_dir, paste0(sweeps$label[i], ".csv"))
  write.csv(tbl, out_file, row.names = FALSE)
  message(sprintf("  %d/%d standards recovered by annotation | %d possibly present, missed by annotation | %d not found -> %s",
                  sum(tbl$standard_status == "recovered by annotation"), nrow(tbl),
                  sum(tbl$standard_status == "possibly present, missed by annotation"),
                  sum(tbl$standard_status == "not found"), out_file))
}

# ---- sweep summary: one row per run, annotation-based and m/z+RT-based side by side --
# Built from every run's csv in results/ (so --only does not drop other runs).
# annot_* : ion on a feature row ANNOTATED as that ion, DETECTED in the sample (*_pct_det_*)
# mzrt_*  : DETECTED peak at the ion's m/z and expected RT on any row (mzrt_*), annotation-independent
# Values are means over the standards (NA ions, e.g. no [M+H]+ in the truth table, skipped).
all_runs <- read.csv(file.path(opt$sweep_dir, "manifest.csv"), stringsAsFactors = FALSE)
par_cols <- setdiff(names(all_runs), c("label", "batch_file", "output_dir"))
std_summ <- lapply(all_runs$label, function(lab) {
  fl <- file.path(out_dir, paste0(lab, ".csv")); if (!file.exists(fl)) return(NULL)
  x <- read.csv(fl, stringsAsFactors = FALSE)
  m <- function(col) round(mean(x[[col]], na.rm = TRUE), 1)
  ion <- function(i) setNames(list(
    m(paste0(i, "_detected_pct")), m(paste0(i, "_detected_C5")), m(paste0(i, "_annotated_pct")),
    m(paste0(i, "_other_cocktail_pct")), sum(x[[paste0(i, "_rows")]] == 1, na.rm = TRUE),
    m(paste0(i, "_one_row_pct"))),
    paste0(i, c("_detected_pct", "_detected_C5", "_annotated_pct", "_other_cocktail_pct",
                "_n_std_one_row", "_one_row_pct")))
  cf <- file.path(out_dir, paste0(lab, "_cross_annotation.csv"))
  cr <- if (file.exists(cf)) read.csv(cf, stringsAsFactors = FALSE) else data.frame(source = character(), type = character(), standards = character())
  cx <- function(src) { z <- cr[cr$source == src, ]
    list(nrow(z), sum(z$type == "within"), sum(z$type == "between"), paste(sort(unique(z$standards)), collapse = "; ")) }
  cross_cols <- setNames(c(cx("annotation"), cx("annotation + backup")),
    c("cross_annot_rows", "cross_annot_within", "cross_annot_between", "cross_annot_pairs",
      "cross_backup_rows", "cross_backup_within", "cross_backup_between", "cross_backup_pairs"))
  # truth-list scores (<run>_truth.csv)
  tf <- file.path(out_dir, paste0(lab, "_truth.csv"))
  tr <- if (file.exists(tf)) fread(tf) else NULL
  fr <- as.numeric(opt$found_min_rec)
  truth_cols <- if (is.null(tr)) list() else {
    mi <- tr[feature_type == "main ion"]; io <- tr[feature_type %in% c("[M+H]+", "adduct")]
    # one physical peak counts once: isomers at the same m/z (p- / 3-coumaric acid) list the same
    # peaks (each other's standard, shared secondary peaks, shared unexpected peaks) under both
    # standards. Key = cocktail + main-ion m/z + RT; the main-ion listing wins.
    main_mz <- fread(opt$truth_list)[feature_type == "main ion", .(compound, mz)]
    tr <- main_mz[tr, on = "compound"]
    fe <- tr[feature_type %in% c("main ion", "secondary peak")][order(feature_type != "main ion")]
    fe <- fe[!duplicated(paste(cocktail, round(mz, 3), round(rt, 2)))]
    se <- fe[feature_type == "secondary peak"]
    un <- tr[feature_type == "unexpected"][!duplicated(paste(cocktail, round(mz, 3)))]
    iso <- fe[compound %in% c("p_coumaric_acid", "3_Coumaric_acid") & feature_type == "main ion"]
    list(truth_main_recovery = round(mean(mi$recovery), 1), truth_n_std_main_found = sum(mi$recovery >= fr),
         truth_ions_found = sprintf("%d/%d", sum(io$recovery >= fr), nrow(io)), truth_ions_recovery = round(mean(io$recovery), 1),
         truth_secondary_found = sprintf("%d/%d", sum(se$recovery >= fr), nrow(se)), truth_secondary_recovery = round(mean(se$recovery), 1),
         truth_merged = sum(fe$merged_n), truth_oversplit = sum(fe$oversplit_n),
         truth_unexpected_peaks = sum(un$found_n), truth_extra_rows = sum(un$extra_rows),
         truth_misplaced = sum(fe$misplaced_n), truth_features_split = sum(fe$one_row_pct < 95, na.rm = TRUE),
         truth_coumaric_mixed = sum(iso$misplaced_n))
  }
  data.frame(x[1, intersect(c("label", par_cols), names(x)), drop = FALSE],
             n_features = x$run_n_features[1], batch_minutes = x$batch_minutes[1],
             align_seconds = x$align_seconds[1], gapfill_seconds = x$gapfill_seconds[1],
             n_std_annotated = sum(x$standard_status == "recovered by annotation"),
             n_std_missed_by_annotation = sum(x$standard_status == "possibly present, missed by annotation"),
             n_std_not_found = sum(x$standard_status == "not found"),
             truth_cols, cross_cols, ion("main"), ion("mh"), check.names = FALSE, row.names = NULL)
}) |> bind_rows()
write.csv(std_summ, file.path(out_dir, "summary.csv"), row.names = FALSE)
message("Sweep summary (", nrow(std_summ), " runs, standard metrics) -> ", file.path(out_dir, "summary.csv"))

# ---- detailed summary (older, round-specific metrics) ---------------------------
summ <- lapply(all_runs$label, function(lab) {
  fl <- file.path(out_dir, paste0(lab, ".csv")); if (!file.exists(fl)) return(NULL)
  x <- read.csv(fl, stringsAsFactors = FALSE)
  m <- function(col) if (col %in% names(x)) round(mean(x[[col]], na.rm = TRUE), 1) else NA_real_
  cl <- sub("^mh_pct_det_", "", grep("^mh_pct_det_C", names(x), value = TRUE))
  blk <- function(ion) c(
    setNames(lapply(c("own", cl), function(k) m(paste0(ion, "_pct_det_", k))), paste0("annot_", ion, "_", c("own", cl))),
    setNames(lapply(c("own", cl), function(k) m(paste0("mzrt_", ion, "_pct_", k))), paste0("mzrt_", ion, "_", c("own", cl))),
    setNames(list(m(paste0("mzrt_", ion, "_pct_other")), m(paste0("mzrt_", ion, "_pct_unannotated")),
                  if (paste0("mzrt_", ion, "_rt_sd") %in% names(x)) round(mean(x[[paste0("mzrt_", ion, "_rt_sd")]], na.rm = TRUE), 3) else NA_real_,
                  m(paste0("mzrt_", ion, "_pct_main_row"))),
             paste0("mzrt_", ion, c("_other", "_unannotated", "_rt_sd", "_pct_main_row"))))
  data.frame(x[1, intersect(c("label", setdiff(names(all_runs), c("label", "batch_file", "output_dir"))), names(x)), drop = FALSE],
             run_n_features = x$run_n_features[1], n_annotated = sum(x$annotated),
             align_seconds = if ("align_seconds" %in% names(x)) x$align_seconds[1] else NA,
             gapfill_seconds = if ("gapfill_seconds" %in% names(x)) x$gapfill_seconds[1] else NA,
             batch_minutes = if ("batch_minutes" %in% names(x)) x$batch_minutes[1] else NA,
             rtcorr_n_standards = if ("rtcorr_n_standards" %in% names(x)) x$rtcorr_n_standards[1] else NA,
             rtcorr_rt_range = if ("rtcorr_rt_min" %in% names(x) && !is.na(x$rtcorr_rt_min[1])) sprintf("%.2f-%.2f", x$rtcorr_rt_min[1], x$rtcorr_rt_max[1]) else NA,
             n_std_recovered_by_annotation = sum(x$standard_status == "recovered by annotation"),
             n_std_missed_by_annotation = sum(x$standard_status == "possibly present, missed by annotation"),
             n_std_not_found = sum(x$standard_status == "not found"),
             n_ions_missed_by_annotation = sum(startsWith(c(x$main_status, x$mh_status), "missed by annotation")),
             n_ions_annot_plus_mzrt_extra = sum(startsWith(c(x$main_status, x$mh_status), "annotated + m/z+RT extra")),
             blk("mh"), blk("main"),
             pct_other_any = m("pct_other_any"), mh_single_feature = sum(x$mh_split_type == "single feature"),
             n_std_main_one_row = if ("main_rows_n" %in% names(x)) sum(x$main_rows_n == 1) else NA,
             n_std_main_several_rows = if ("main_rows_n" %in% names(x)) sum(x$main_rows_n > 1) else NA,
             main_rows_pct_main = m("main_rows_pct_main"),
             n_std_mh_one_row = if ("mh_rows_n" %in% names(x)) sum(x$mh_rows_n == 1) else NA,
             mh_rows_pct_main = m("mh_rows_pct_main"),
             check.names = FALSE, row.names = NULL)
}) |> bind_rows()
write.csv(summ, file.path(out_dir, "summary_detail.csv"), row.names = FALSE)
