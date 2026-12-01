#!/usr/bin/env Rscript
################################################################################
# score_sweep.R
# The one scorer for every sweep. It reads only mzmine's outputs for each run (the feature
# table and the annotation table) plus the truth list, and scores every run the same way.
#
# Usage (from the project root):
#   Rscript scripts/score_sweep.R sweeps/<sweep> [sweeps/<sweep2> ...]
#
# ---- Inputs -----------------------------------------------------------------------------
#   sweeps/<sweep>/manifest.csv                 runs: label, output_dir, swept parameters
#   <output_dir>/<label>_full_feature_table.csv per row and injection: state, rt, area
#   <output_dir>/<label>_annotations.csv        rows annotated by spectral library search
#   sweeps/<sweep>/logs/<label>.log             mzmine log (run time)
#   config/standards_truth_table.csv            each standard's cocktail and main adduct
#   config/expected_features.csv                the truth list: each standard's ions (keep = TRUE)
#   libraries/..._rt_patch.csv                  each standard's expected RT in the cocktails
#
# ---- How an ion is "found" in one injection (the same rule for every ion and every sweep) ----
#   main ion:      the standard's main adduct (truth table column main_adduct): its most
#                  abundant ion in the cocktails (highest median peak area, pilot run).
#   annotated row: a row at the ion's m/z (10 ppm) whose average RT lies within 0.2 min of the
#                  standard's expected RT (the RT check of the library search, Sweep 1; narrowed
#                  to half the distance to another standard of the same cocktail at the same m/z),
#                  in a compound group (mzmine's compound
#                  grouping) that holds a row annotated by the spectral library search as this
#                  standard, with any adduct, and no row annotated as another compound. The ion
#                  itself need not be annotated: sodium adducts barely fragment, and the group
#                  carries the annotation of the standard's other ions. A row not in any compound
#                  group (or a run without the compound export) counts only if it is itself
#                  annotated as the standard.
#   backup row:    any row within 10 ppm of the ion's m/z whose peak in that injection lies
#                  within the RT window of the standard's expected RT (0.5 min, or half the
#                  distance to another standard of the same cocktail at the same m/z).
#   Five outcomes per injection (the first that applies), each a % of injections:
#     annot_peak       annotated row, DETECTED (peak picking)
#     annot_gapfill    annotated row, gap-filled (ESTIMATED) only
#     noannot_peak     no annotated value; a backup row DETECTED
#     noannot_gapfill  no annotated value; a backup row gap-filled only
#     missing          nothing at the ion's m/z and RT
#
# ---- Outputs (in sweeps/<sweep>/results/) ------------------------------------------------
#   <label>_standards.csv   one row per standard (21):
#     main_<outcome>_{C1..C5,all}  main ion, % of the standard's own-cocktail injections
#     ions_<outcome>_{C1..C5,all}  expected ions: share of the standard's expected ions in each
#                                  outcome per injection, averaged over injections (%)
#     false_<outcome>              main ion in the OTHER cocktail's injections (which don't contain the
#                                  standard), split by the same outcomes (annot_peak ... noannot_gapfill), %
#     annotated_features           rows annotated as this standard (spectral library search)
#     false_annotations            of those, rows that cannot be it: RT > 0.2 min from its expected
#                                  RT, or detected in more injections of the other cocktail than its own
#   <label>_ions.csv        one row per expected ion x concentration: the five outcomes (%)
#   <label>_clusters.csv    one row per retention-time cluster of the truth list (main ions, expected
#                           ions, secondary peaks; entries at the same m/z and within 0.1 min are one
#                           cluster): features assigned (nearest cluster at the m/z, within 0.5 min or
#                           half the distance to the next cluster; feature detected in >= 1 injection
#                           of the cluster's cocktail), duplicates (features - 1), merged (no own
#                           feature, but its RT lies inside the RT range of a neighbour's feature)
#   <label>_grouping.csv    one row per expected ion: has a feature, in the main ion's compound group
#   score_summary.csv       one row per run:
#     features, singleton_pct (rows in no compound group of 2+), run_minutes
#     main_* / ions_*, false_*   mean over the 21 standards
#     annotated_features, false_annotations   summed over the 21 standards
#     clusters_n, clusters_no_feature, duplicate_features, clusters_with_duplicates,
#       main_ion_duplicates, merged_clusters                       (duplicate features)
#     ions_with_feature, ions_in_main_group (of ions_n), groups_two_standards,
#       group_other_members (rows in a standard's group that are none of its clusters)  (compound groups)
#     explained_features_pct, explained_signal_pct: rows that are a truth-list cluster or in a
#       standard's compound group; signal = summed DETECTED peak areas over cocktail injections
#     grouped_area_pct, group_source ("compound groups" or "rows only": no compound export)
################################################################################
suppressPackageStartupMessages(library(data.table))

PPM <- 10; RT_WIN <- 0.5; ANN_RT_WIN <- 0.2
TRUTH <- fread("config/standards_truth_table.csv")
TL    <- fread("config/expected_features.csv")[as.logical(keep) == TRUE]
RTREF <- fread("libraries/UT_Austin_in_house_V2_cocktailRT_20261031_rt_patch.csv")
EXP_RT <- RTREF[, .(rt = median(new_rt, na.rm = TRUE)), by = compound][, setNames(rt, compound)]

# the ions scored per standard: the main ion and the truth list's expected ions
MAIN <- TL[feature_type == "main ion", .(compound, cocktail, ion, mz)]
IONS <- TL[feature_type %in% c("[M+H]+", "adduct"), .(compound, cocktail, ion, mz)]
STDS <- MAIN$compound

# RT window: 0.5 min, or half the distance to another standard of the same cocktail at the same m/z
rt_window <- function(cpd, mz) {
  ck <- MAIN[compound == cpd, cocktail]
  iso <- unique(TRUTH[compound != cpd & cocktail == ck & abs(theoretical_mz - mz) / mz * 1e6 <= PPM, compound])
  min(c(RT_WIN, abs(EXP_RT[intersect(iso, names(EXP_RT))] - EXP_RT[[cpd]]) / 2))
}

score_run <- function(label, out_dir, log_file) {
  ff <- file.path(out_dir, paste0(label, "_full_feature_table.csv"))
  hdr <- names(fread(ff, nrows = 0))
  st_cols <- grep("^datafile:.*:feature_state$", hdr, value = TRUE)
  files <- sub("^datafile:(.*):feature_state$", "\\1", st_cols)
  keep <- grepl("^S[12]_C[1-5]_", files)                     # cocktail injections (not blanks)
  st_cols <- st_cols[keep]; files <- files[keep]
  rt_cols <- sub("feature_state$", "rt", st_cols); ar_cols <- sub("feature_state$", "area", st_cols)
  ft <- fread(ff, select = c("id", "mz", "rt", "rt_range:min", "rt_range:max", st_cols, rt_cols, ar_cols), colClasses = "character")
  ST <- as.matrix(ft[, ..st_cols])
  RT <- suppressWarnings(matrix(as.numeric(as.matrix(ft[, ..rt_cols])), nrow(ft)))
  DET <- ST == "DETECTED" & !is.na(ST)
  VAL <- DET | (ST == "ESTIMATED" & !is.na(ST))
  id <- as.integer(ft$id); mz <- as.numeric(ft$mz); row_rt <- as.numeric(ft$rt)
  cocktail <- sub("_.*$", "", files); conc <- sub("^S[12]_(C[1-5])_.*$", "\\1", files)

  ann <- fread(file.path(out_dir, paste0(label, "_annotations.csv")))[method == "spectral_library_annotation"]
  ann[, compound := trimws(sub("\\(Chimeric.*\\)", "", compound_name))]

  # compound groups: row id -> group id (rows not in a group are their own group)
  grp <- setNames(id, id); group_source <- "rows only"
  cf <- file.path(out_dir, paste0(label, "_compounds.csv"))
  if (file.exists(cf)) {
    cp <- fread(cf, select = c("compound_id", "compound_members_json"))
    cg <- cp[, { m <- jsonlite::fromJSON(gsub('""', '"', compound_members_json))$members
                 .(id = as.integer(m$id)) }, by = compound_id]
    grp[as.character(cg$id)] <- paste0("g", cg$compound_id); group_source <- "compound groups"
  }
  # Cost: rows in a compound group of 2 or more rows, and their share of the detected signal
  in_group <- grp[as.character(id)] %in% names(which(table(grp) >= 2))
  AR <- suppressWarnings(matrix(as.numeric(as.matrix(ft[, ..ar_cols])), nrow(ft))); AR[!DET | is.na(AR)] <- 0
  row_area <- rowSums(AR)
  grouped_pct <- round(100 * mean(in_group), 1)
  grouped_area_pct <- round(100 * sum(row_area[in_group]) / sum(row_area), 1)
  # per group: the standards it is annotated as
  ann[, grp := grp[as.character(id)]]
  grp_cpds <- ann[, .(cpds = list(unique(compound))), by = grp]
  ok_groups <- function(cpd) grp_cpds[sapply(cpds, function(x) identical(x, cpd)), grp]

  # per injection: is the ion found at levels a-d? (logical vectors over all injections)
  found <- function(cpd, ion, ion_mz) {
    B <- which(abs(mz - ion_mz) / ion_mz * 1e6 <= PPM)
    A <- B[grp[B] %in% ok_groups(cpd)]
    w <- rt_window(cpd, ion_mz)
    inwin <- abs(RT[B, , drop = FALSE] - EXP_RT[[cpd]]) <= w; inwin[is.na(inwin)] <- FALSE
    A <- A[abs(row_rt[A] - EXP_RT[[cpd]]) <= min(ANN_RT_WIN, w)]   # row RT, as in the library search
    any_col <- function(M) if (nrow(M)) colSums(M) > 0 else rep(FALSE, ncol(ST))
    a <- any_col(DET[A, , drop = FALSE]); b <- any_col(VAL[A, , drop = FALSE])
    list(a = a, b = b, c = a | any_col(DET[B, , drop = FALSE] & inwin), d = b | any_col(VAL[B, , drop = FALSE] & inwin))
  }
  pct <- function(x, sel) round(100 * mean(x[sel]), 1)
  # five exclusive outcomes per injection, from the cumulative levels a-d (first that applies)
  outcomes <- function(f) list(annot_peak = f$a, annot_gapfill = f$b & !f$a, noannot_peak = f$c & !f$b,
                               noannot_gapfill = f$d & !f$b & !f$c, missing = !f$d)
  levels_by_conc <- function(f, own, prefix) {
    out <- list(); f <- outcomes(f)
    for (lv in names(f)) {
      for (cc in paste0("C", 1:5)) out[[paste0(prefix, "_", lv, "_", cc)]] <- pct(f[[lv]], own & conc == cc)
      out[[paste0(prefix, "_", lv, "_all")]] <- pct(f[[lv]], own)
    }
    out
  }

  ion_rows <- list()
  std <- rbindlist(lapply(STDS, function(cpd) {
    m <- MAIN[compound == cpd]; own <- cocktail == m$cocktail; other <- !own
    fm <- found(cpd, m$ion, m$mz)
    row <- c(list(compound = cpd, cocktail = m$cocktail), levels_by_conc(fm, own, "main"))
    # expected ions: share of the standard's ions found in each injection, then averaged
    ions <- IONS[compound == cpd]
    row$ions_n <- nrow(ions)
    if (nrow(ions)) {
      fi <- lapply(seq_len(nrow(ions)), function(k) found(cpd, ions$ion[k], ions$mz[k]))
      share <- lapply(c(a = "a", b = "b", c = "c", d = "d"), function(lv) rowMeans(sapply(fi, `[[`, lv)))
      oc <- lapply(fi, outcomes)
      for (lv in names(oc[[1]])) {
        sh <- rowMeans(sapply(oc, `[[`, lv))
        for (cc in paste0("C", 1:5)) row[[paste0("ions_", lv, "_", cc)]] <- round(100 * mean(sh[own & conc == cc]), 1)
        row[[paste0("ions_", lv, "_all")]] <- round(100 * mean(sh[own]), 1)
      }
      for (k in seq_len(nrow(ions)))
        ion_rows[[length(ion_rows) + 1]] <<- {
          ok <- outcomes(fi[[k]]); cs <- c(paste0("C", 1:5), "all")
          cbind(data.table(compound = cpd, ion = ions$ion[k], conc = cs),
                as.data.table(lapply(ok, function(x) sapply(cs, function(cc) pct(x, own & (cc == "all" | conc == cc))))))
        }
    }
    # false detection: the main ion in the OTHER cocktail's injections, split by the same outcomes
    fo <- outcomes(fm)
    for (lv in setdiff(names(fo), "missing")) row[[paste0("false_", lv)]] <- pct(fo[[lv]], other)
    # annotated rows of this standard that cannot be it (wrong RT or wrong cocktail)
    ar <- which(id %in% ann[compound == cpd, id])
    row$annotated_features <- length(ar)
    row$false_annotations <- if (length(ar)) sum(abs(row_rt[ar] - EXP_RT[[cpd]]) > 0.2 |
      rowSums(DET[ar, other, drop = FALSE]) > rowSums(DET[ar, own, drop = FALSE])) else 0L
    as.data.table(row)
  }), fill = TRUE)

  # ---- 3. Duplicate features: features per retention-time cluster of the truth list ----
  # clusters: every kept truth-list entry (main ion, expected ions, secondary peaks), per cocktail;
  # entries at the same m/z (10 ppm) and RT (within 0.1 min) are one cluster
  cl <- TL[, .(compound, cocktail, feature_type, ion, mz, rt)]
  cl[, cid := NA_integer_]; n <- 0L
  for (i in seq_len(nrow(cl))) {
    j <- which(!is.na(cl$cid) & cl$cocktail == cl$cocktail[i] & abs(cl$mz - cl$mz[i]) / cl$mz[i] * 1e6 <= PPM & abs(cl$rt - cl$rt[i]) <= 0.1)
    cl$cid[i] <- if (length(j)) cl$cid[j[1]] else (n <- n + 1L)
  }
  CL <- cl[, .(mz = mean(mz), rt = mean(rt), cocktail = cocktail[1], compounds = paste(unique(compound), collapse = ";"),
               types = paste(unique(feature_type), collapse = ";"), ions = paste(unique(ion), collapse = ";")), by = cid]
  # assignment window: 0.5 min, or half the distance to the nearest cluster at the same m/z
  CL[, win := sapply(seq_len(.N), function(i) {
    o <- which(CL$cocktail == cocktail[i] & abs(CL$mz - mz[i]) / mz[i] * 1e6 <= PPM & seq_len(.N) != i)
    min(c(RT_WIN, abs(CL$rt[o] - rt[i]) / 2))
  })]
  # each feature (detected in at least one injection of the cluster's cocktail) goes to its nearest cluster
  CL[, n_features := 0L]; CL[, feature_ids := ""]
  feat_cluster <- rep(NA_integer_, length(id))
  for (ck in unique(CL$cocktail)) {
    det_ck <- rowSums(DET[, cocktail == ck, drop = FALSE]) > 0
    for (k in which(det_ck)) {
      c_i <- which(CL$cocktail == ck & abs(CL$mz - mz[k]) / CL$mz * 1e6 <= PPM)
      if (!length(c_i)) next
      d <- abs(CL$rt[c_i] - row_rt[k]); b <- c_i[which.min(d)]
      if (min(d) <= CL$win[b]) {
        CL$n_features[b] <- CL$n_features[b] + 1L
        CL$feature_ids[b] <- paste0(CL$feature_ids[b], ifelse(CL$feature_ids[b] == "", "", ";"), id[k])
        feat_cluster[k] <- CL$cid[b]
      }
    }
  }
  # merged: a cluster with no feature of its own, whose RT lies inside the RT range of a feature
  # assigned to another cluster at the same m/z (the peak was taken into its neighbour's feature)
  rt_lo <- as.numeric(ft[["rt_range:min"]]); rt_hi <- as.numeric(ft[["rt_range:max"]])
  CL[, merged := n_features == 0 & sapply(seq_len(.N), function(i) {
    o <- which(CL$cocktail == cocktail[i] & abs(CL$mz - mz[i]) / mz[i] * 1e6 <= PPM & seq_len(.N) != i)
    fk <- match(as.integer(unlist(strsplit(CL$feature_ids[o], ";"))), id)
    length(fk) > 0 && any(rt_lo[fk] <= rt[i] & rt_hi[fk] >= rt[i], na.rm = TRUE)
  })]
  CL[, duplicates := pmax(n_features - 1L, 0L)]
  is_main_cl <- grepl("main ion", CL$types)

  # ---- 4. Compound groups: are a standard's expected ions in its main ion's group? ----
  best_feature <- function(ids, ck) {   # the cluster feature detected in the most own-cocktail injections
    ids <- as.integer(strsplit(ids, ";")[[1]]); if (!length(ids)) return(NA_integer_)
    k <- match(ids, id); ids[which.max(rowSums(DET[k, cocktail == ck, drop = FALSE]))]
  }
  grp_rows <- list(); main_group <- c()
  for (cpd in STDS) {
    m <- TL[compound == cpd & feature_type == "main ion"]
    m_ck <- m$cocktail; m_mz <- m$mz; m_rt <- m$rt
    mc <- CL[cocktail == m_ck & abs(mz - m_mz) / m_mz * 1e6 <= PPM & abs(rt - m_rt) <= 0.1]
    mf <- if (nrow(mc)) best_feature(mc$feature_ids[1], m$cocktail) else NA_integer_
    mg <- if (!is.na(mf)) grp[as.character(mf)] else NA
    main_group[cpd] <- mg
    xi <- TL[compound == cpd & feature_type %in% c("[M+H]+", "adduct")]
    for (k in seq_len(nrow(xi))) {
      x_ck <- xi$cocktail[k]; x_mz <- xi$mz[k]; x_rt <- xi$rt[k]
      ic <- CL[cocktail == x_ck & abs(mz - x_mz) / x_mz * 1e6 <= PPM & abs(rt - x_rt) <= 0.1]
      f <- if (nrow(ic)) best_feature(ic$feature_ids[1], x_ck) else NA_integer_
      grp_rows[[length(grp_rows) + 1]] <- data.table(compound = cpd, ion = xi$ion[k], has_feature = !is.na(f),
        in_main_group = !is.na(f) && !is.na(mg) && grp[as.character(f)] == mg && sum(grp == mg) >= 2)
    }
  }
  GR <- rbindlist(grp_rows)
  # features in each standard's group that are none of its truth-list clusters
  own_cl <- function(cpd) CL[grepl(paste0("(^|;)", cpd, "($|;)"), compounds), cid]
  other_members <- sum(sapply(STDS, function(cpd) {
    mg <- main_group[cpd]; if (is.na(mg)) return(0L)
    mem <- which(grp == mg); if (length(mem) < 2) return(0L)
    sum(!(feat_cluster[mem] %in% own_cl(cpd)))
  }))
  mg_ok <- main_group[!is.na(main_group)]
  groups_two_standards <- sum(sapply(unique(mg_ok), function(g) sum(mg_ok == g) >= 2 && sum(grp == g) >= 2))

  # ---- 5. Explained signal: features that are a truth-list ion or in a standard's compound group ----
  in_std_group <- grp %in% mg_ok[sapply(mg_ok, function(g) sum(grp == g) >= 2)]
  explained <- !is.na(feat_cluster) | in_std_group
  explained_features_pct <- round(100 * mean(explained), 1)
  explained_signal_pct <- round(100 * sum(row_area[explained]) / sum(row_area), 1)

  run_extra <- list(
    duplicate_features = sum(CL$duplicates), clusters_with_duplicates = sum(CL$duplicates > 0),
    main_ion_duplicates = sum(CL$duplicates[is_main_cl]), merged_clusters = sum(CL$merged),
    clusters_n = nrow(CL), clusters_no_feature = sum(CL$n_features == 0),
    ions_with_feature = sum(GR$has_feature), ions_in_main_group = sum(GR$in_main_group), ions_n = nrow(GR),
    groups_two_standards = groups_two_standards, group_other_members = other_members,
    explained_features_pct = explained_features_pct, explained_signal_pct = explained_signal_pct,
    singleton_pct = round(100 - grouped_pct, 1))

  run_min <- NA_real_
  if (file.exists(log_file)) {
    wb <- grep('"WHOLE BATCH"', readLines(log_file, warn = FALSE), value = TRUE)
    if (length(wb)) run_min <- round(as.numeric(strsplit(wb[1], "\t")[[1]][3]) / 60, 1)
  }
  list(std = std, ions = rbindlist(ion_rows), features = nrow(ft), run_minutes = run_min, group_source = group_source,
       grouped_pct = grouped_pct, grouped_area_pct = grouped_area_pct, extra = run_extra,
       clusters = CL[, .(cocktail, mz = round(mz, 5), rt, compounds, types, ions, win = round(win, 3), n_features, duplicates, merged, feature_ids)],
       grouping = GR)
}

for (sd in commandArgs(TRUE)) {
  man <- fread(file.path(sd, "manifest.csv"))
  par_cols <- setdiff(names(man), c("label", "batch_file", "output_dir"))
  res_dir <- file.path(sd, "results"); dir.create(res_dir, showWarnings = FALSE)
  summ <- rbindlist(lapply(seq_len(nrow(man)), function(i) {
    l <- man$label[i]
    if (!file.exists(file.path(man$output_dir[i], paste0(l, "_full_feature_table.csv")))) { message("skip (no output): ", l); return(NULL) }
    r <- score_run(l, man$output_dir[i], file.path(sd, "logs", paste0(l, ".log")))
    fwrite(r$std, file.path(res_dir, paste0(l, "_standards.csv")))
    fwrite(r$ions, file.path(res_dir, paste0(l, "_ions.csv")))
    fwrite(r$clusters, file.path(res_dir, paste0(l, "_clusters.csv")))
    fwrite(r$grouping, file.path(res_dir, paste0(l, "_grouping.csv")))
    num <- names(r$std)[sapply(r$std, is.numeric) & !names(r$std) %in% c("ions_n", "annotated_features", "false_annotations")]
    means <- r$std[, lapply(.SD, function(v) round(mean(v, na.rm = TRUE), 1)), .SDcols = num]
    means[, `:=`(annotated_features = sum(r$std$annotated_features), false_annotations = sum(r$std$false_annotations))]
    message("scored ", l)
    cbind(man[i, c("label", par_cols), with = FALSE], features = r$features, singleton_pct = r$extra$singleton_pct,
          run_minutes = r$run_minutes, means, as.data.table(r$extra[setdiff(names(r$extra), "singleton_pct")]),
          grouped_area_pct = r$grouped_area_pct, group_source = r$group_source)
  }), fill = TRUE)
  fwrite(summ, file.path(res_dir, "score_summary.csv"))
  message("-> ", file.path(res_dir, "score_summary.csv"))
}
