#!/usr/bin/env Rscript
################################################################################
# score_grouping.R
# Scores correlation grouping (metaCorrelate) and ion identity networking (IIN) against the
# truth list: each standard's ions (main ion, [M+H]+, adducts, in-source fragments; offset 0 in
# config/expected_features.csv) should end up together, and with nothing else.
#
# Groups are read from <run>_mzmine_networking_iimn.graphml:
#   correlation group = connected rows over "MS1 shape correlation" edges
#   ion network       = rows linked to the same neutral molecule node (iin_id)
#
# Per run, writes to sweeps/<sweep>/results/:
#   <run>_grouping_links.csv        one row per expected link (main-ion row <-> ion row): linked in
#                                   the correlation group / ion network, correct ion label, and if
#                                   not linked, the first correlation filter it fails (gate), from
#                                   the per-injection values in the feature table:
#                                     1 no row          the ion was never detected (upstream)
#                                     2 RT              median per-injection apex gap > RT tolerance
#                                     3 co-detection    < min samples injections with both DETECTED
#                                                       (gap-filled values are excluded by mzmine)
#                                     4 height corr     Pearson r of heights over co-detected < min
#                                     5 shape (inferred) passes 2-4 but not linked: peak-shape r too
#                                                       low (the EIC shapes are not in the export)
#   <run>_grouping_std.csv          per standard: groups its ions are spread over (over-split), other
#                                   standards in its group (merged), unexplained members
#   <run>_grouping_unexplained.csv  rows in a standard's correlation group that are none of its
#                                   expected ions, with m/z difference to the main ion and the best
#                                   explanation: unlisted ion type (comprehensive (+) library or a
#                                   water loss), 13C isotope, another standard's ion, or unknown
#   grouping_summary.csv            one row per run, merged into the score table by sweep_table.R
#
# Usage: Rscript scripts/score_grouping.R sweeps/<sweep> [sweeps/<sweep2> ...]
################################################################################

suppressPackageStartupMessages({ library(data.table); library(xml2); library(igraph) })

TL  <- fread("config/expected_features.csv")[as.logical(keep) == TRUE & offset == 0 &
                                             feature_type %in% c("main ion", "[M+H]+", "adduct")]
ALL <- fread("config/expected_features.csv")[as.logical(keep) == TRUE]
tol <- function(m) pmax(m * 5e-6, 0.001)
RT_WIN <- 0.1                                    # truth feature -> row: expected RT +- this

# correlation-grouping settings the gates are checked against (read from the batch per run)
corr_params <- function(batch) {
  x <- read_xml(batch)
  st <- xml_find_first(x, "//batchstep[contains(@method, 'CorrelateGroupingModule')]")
  g <- function(p) as.numeric(xml_text(xml_find_first(st, p)))
  list(rt = g(".//parameter[@name='RT tolerance']"),
       min_samples = g(".//parameter[@name='Feature height correlation']/parameter[@name='Minimum samples']"),
       min_hcorr = g(".//parameter[@name='Feature height correlation']/parameter[@name='Min correlation']"),
       excl_gf = xml_text(xml_find_first(st, ".//parameter[@name='Exclude gap-filled features']")) == "true")
}

# ---- ion masses: m/z = (n*M + delta) / z ----------------------------------------------------
PART <- c(H = 1.00727645, Na = 22.98922070, K = 38.96315810, NH4 = 18.03382555, Ca = 39.96149,
          Fe = 55.93384, e = 0.00054858, H2O = 18.01056468, C7H10O3 = 142.06299)   # ions as charged species
ion_delta <- function(ion) {                      # "[2M-H2O+Na]+" -> list(n, delta, z); mzmine's delta mass
  core <- sub("^\\[(.*)\\]([0-9]*)[+-]$", "\\1", ion); z <- sub("^.*\\]([0-9]*)[+-]$", "\\1", ion)
  z <- if (z == "") 1 else as.integer(z)
  n <- sub("^([0-9]*)M.*$", "\\1", core); n <- if (n == "") 1 else as.integer(n)
  rest <- sub("^[0-9]*M", "", core)
  tk <- regmatches(rest, gregexpr("[+-][0-9]*[A-Za-z][A-Za-z0-9]*", rest))[[1]]
  d <- 0
  for (t in tk) {
    s <- if (substr(t, 1, 1) == "+") 1 else -1; t <- substring(t, 2)
    k <- sub("^([0-9]*).*$", "\\1", t); k <- if (k == "") 1 else as.integer(k)
    d <- d + s * k * PART[[sub("^[0-9]*", "", t)]]
  }
  list(n = n, delta = d, z = z)
}
ion_mz <- function(M, ion) { a <- ion_delta(ion); (a$n * M + a$delta) / a$z }
neutral_M <- function(mz, ion) { a <- ion_delta(ion); (mz * a$z - a$delta) / a$n }

# mzmine default comprehensive (+), as listed in the mzmine ion library window (27 of its 30 ions
# visible), plus water losses that appear in the truth list
COMPREHENSIVE_POS <- c("[M-H2O+H]+", "[M-e]+", "[M+H]+", "[M-H2O+Na]+", "[M+NH4]+", "[M+Na]+",
  "[M-H+Ca]+", "[M+K]+", "[M-H+2Na]+", "[M-2e]2+", "[M+2H]2+", "[M+H+NH4]2+", "[M+H+Na]2+",
  "[M+Ca]2+", "[M+H+K]2+", "[M+Fe]2+", "[M+3H]3+", "[2M-H2O+H]+", "[2M+H]+", "[2M+NH4]+",
  "[2M+Na]+", "[3M+H]+", "[3M+Na]+", "[4M+H]+")
EXPLAIN_IONS <- unique(c(COMPREHENSIVE_POS, "[M-2H2O+H]+", "[M-3H2O+H]+", "[M-4H2O+H]+", "[M-H2O+K]+",
                         "[M-2H2O+Na]+", "[M-H2O+NH4]+", "[2M+K]+", "[M+2Na]2+"))
C13 <- 1.0033548

score_run <- function(label, out_dir, batch, res_dir) {
  P <- corr_params(batch)
  ff <- file.path(out_dir, paste0(label, "_full_feature_table.csv"))
  hdr <- names(fread(ff, nrows = 0))
  st <- grep("^datafile:.*:feature_state$", hdr, value = TRUE)
  files <- sub("^datafile:(.*):feature_state$", "\\1", st); smp <- grepl("^S[12]_", files)
  hc <- sub("feature_state$", "height", st); rc <- sub("feature_state$", "rt", st)
  iin_cols <- intersect(c("ion_identities:iin_id", "ion_identities:ion_identities"), hdr)     # absent without IIN
  ft <- fread(ff, select = c("id", "mz", "rt", iin_cols, st, hc, rc),
              colClasses = "character")
  ST <- as.matrix(ft[, ..st])[, smp]; DET <- ST == "DETECTED" & !is.na(ST)
  H  <- suppressWarnings(matrix(as.numeric(as.matrix(ft[, ..hc])), nrow(ft)))[, smp]
  R  <- suppressWarnings(matrix(as.numeric(as.matrix(ft[, ..rc])), nrow(ft)))[, smp]
  ck <- sub("_.*$", "", files[smp])
  for (cc in setdiff(c("ion_identities:iin_id", "ion_identities:ion_identities"), names(ft))) set(ft, j = cc, value = NA_character_)
  rows <- ft[, .(id = as.integer(id), mz = as.numeric(mz), rt = as.numeric(rt),
                 iin = suppressWarnings(as.integer(`ion_identities:iin_id`)), ion_lab = `ion_identities:ion_identities`)]

  # ---- groups from the graphml -------------------------------------------------------------
  # correlation edges: mzmine's own export (Export feature networks to csv) if present, else the
  # graphml (plain text search: each edge's first line holds its type, source and target; edges
  # are listed twice there)
  ecsv <- file.path(out_dir, paste0(label, "_feature_networks_ms1_shape_correlation.csv"))
  if (file.exists(ecsv)) {
    E <- fread(ecsv, header = FALSE)[, .(a = as.integer(V1), b = as.integer(V2))]
  } else {
    gl <- grep('<edge id="[^"]*MS1 shape correlation"', readLines(file.path(out_dir, paste0(label, "_mzmine_networking_iimn.graphml"))), value = TRUE)
    E <- suppressWarnings(data.table(a = as.integer(sub('.* source="([^"]+)".*', "\\1", gl)), b = as.integer(sub('.* target="([^"]+)".*', "\\1", gl))))
  }
  E <- unique(E[!is.na(a) & !is.na(b), .(a = pmin(a, b), b = pmax(a, b))])
  E <- E[a %in% rows$id & b %in% rows$id]
  gr <- graph_from_data_frame(E, directed = FALSE, vertices = data.frame(name = rows$id))
  cg <- components(gr)$membership; rows[, cgroup := cg[as.character(id)]]
  rows[, csize := as.integer(table(cgroup)[as.character(cgroup)])]
  edge_set <- E[, paste(pmin(a, b), pmax(a, b))]

  # ---- truth features -> rows --------------------------------------------------------------
  find_row <- function(m, r, cocktail) {
    cand <- which(abs(rows$mz - m) <= tol(m) & abs(rows$rt - r) <= RT_WIN)
    if (!length(cand)) return(NA_integer_)
    own <- ck == cocktail
    cand[which.max(rowSums(DET[cand, own, drop = FALSE]))]
  }
  TL[, row := mapply(find_row, mz, rt, cocktail)]
  ALL_rows <- ALL[, .(compound, ion, feature_type, row = mapply(find_row, mz, rt, cocktail))][!is.na(row)]
  std_of_row <- ALL_rows[, .(stds = paste(unique(compound), collapse = " + ")), by = row]

  links <- list(); stdtab <- list(); unexp <- list()
  for (cpd in unique(TL$compound)) {
    t <- TL[compound == cpd]; main <- t[feature_type == "main ion"]; mr <- main$row
    M <- neutral_M(main$mz, main$ion); own <- ck == main$cocktail
    ions <- t[feature_type != "main ion"]
    for (k in seq_len(nrow(ions))) {
      ir <- ions$row[k]; L <- list(compound = cpd, ion = ions$ion[k], in_library = ions$ion[k] %in% COMPREHENSIVE_POS)
      if (is.na(mr) || is.na(ir)) { links[[length(links) + 1]] <- c(L, gate = if (is.na(mr)) "1 no main row" else "1 no row"); next }
      both <- DET[mr, ] & DET[ir, ]
      rtgap <- median(abs(R[mr, both] - R[ir, both]))
      hr <- if (sum(both) >= 3) suppressWarnings(cor(H[mr, both], H[ir, both])) else NA_real_
      same_cg <- rows$cgroup[mr] == rows$cgroup[ir]
      direct <- paste(min(rows$id[mr], rows$id[ir]), max(rows$id[mr], rows$id[ir])) %in% edge_set
      same_iin <- !is.na(rows$iin[mr]) && !is.na(rows$iin[ir]) && rows$iin[mr] == rows$iin[ir]
      label_ok <- same_iin && grepl(ions$ion[k], rows$ion_lab[ir], fixed = TRUE)
      gate <- if (same_cg) "linked" else if (!is.na(rtgap) && rtgap > P$rt) "2 RT" else
              if (sum(both) < max(P$min_samples, 3)) "3 co-detection" else
              if (is.na(hr) || hr < P$min_hcorr) "4 height corr" else "5 shape (inferred)"
      links[[length(links) + 1]] <- c(L, list(main_row = rows$id[mr], ion_row = rows$id[ir], co_detected = sum(both),
        rt_gap = round(rtgap, 3), height_r = round(hr, 3), direct_edge = direct, same_corr_group = same_cg,
        same_iin = same_iin, iin_label = rows$ion_lab[ir], label_correct = label_ok, gate = gate))
    }
    # the standard's correlation group: members, other standards, unexplained
    if (is.na(mr)) { stdtab[[cpd]] <- data.table(compound = cpd, main_found = FALSE); next }
    my_rows <- na.omit(t$row)
    G <- which(rows$cgroup == rows$cgroup[mr])
    others <- setdiff(G, my_rows)
    o_std <- std_of_row[row %in% others]
    o_std <- o_std[!vapply(stds, function(s) all(strsplit(s, " \\+ ")[[1]] == cpd), TRUE)]
    other_cpds <- setdiff(unique(unlist(strsplit(o_std$stds, " \\+ "))), cpd)
    unx <- setdiff(others, std_of_row$row)
    Hs <- H[, own, drop = FALSE]; Hs[is.na(Hs)] <- 0
    sig <- function(j) rowSums(Hs[j, , drop = FALSE])         # summed height in own-cocktail injections
    stdtab[[cpd]] <- data.table(compound = cpd, main_found = TRUE, ions_expected = nrow(ions),
      ions_with_row = sum(!is.na(ions$row)), ions_in_group = sum(ions$row %in% G, na.rm = TRUE),
      ion_groups = uniqueN(rows$cgroup[my_rows]), group_size = length(G),
      other_standards = length(other_cpds), other_standard_names = paste(other_cpds, collapse = " + "),
      unexplained = length(unx), main_iin = rows$iin[mr], signal_total = sum(sig(G)),
      ions_in_iin = if (is.na(rows$iin[mr])) 0L else sum(rows$iin[na.omit(ions$row)] == rows$iin[mr], na.rm = TRUE))
    if (length(unx)) {
      ex <- vapply(unx, function(j) {
        mzj <- rows$mz[j]
        for (ion in EXPLAIN_IONS) { p <- ion_mz(M, ion)
          if (abs(mzj - p) <= tol(p)) return(paste("unlisted ion", ion))
          for (n13 in 1:2) { a <- ion_delta(ion); q <- p + n13 * C13 / a$z
            if (abs(mzj - q) <= tol(q)) return(paste0("13C isotope (+", n13, ") of ", ion)) } }
        hit <- ALL[abs(mz - mzj) <= tol(mzj) & abs(rt - rows$rt[j]) <= 0.2]
        if (nrow(hit)) return(paste("other standard:", hit$compound[1], hit$ion[1]))
        "unknown"
      }, "")
      unexp[[cpd]] <- data.table(compound = cpd, row = rows$id[unx], mz = round(rows$mz[unx], 4), rt = round(rows$rt[unx], 3),
        dmz_to_main = round(rows$mz[unx] - main$mz, 4), drt = round(rows$rt[unx] - rows$rt[mr], 3),
        detected = rowSums(DET[unx, own, drop = FALSE]), direct_edge_to_main =
          paste(pmin(rows$id[unx], rows$id[mr]), pmax(rows$id[unx], rows$id[mr])) %in% edge_set,
        iin_label = rows$ion_lab[unx], explanation = ex, signal = sig(unx), pct_of_main = round(100 * sig(unx) / sig(mr), 2))
    }
  }
  links <- rbindlist(links, fill = TRUE); stdtab <- rbindlist(stdtab, fill = TRUE); unexp <- rbindlist(unexp, fill = TRUE)
  fwrite(links, file.path(res_dir, paste0(label, "_grouping_links.csv")))
  fwrite(stdtab, file.path(res_dir, paste0(label, "_grouping_std.csv")))
  fwrite(unexp, file.path(res_dir, paste0(label, "_grouping_unexplained.csv")))

  std_groups <- unique(rows$cgroup[na.omit(TL[feature_type == "main ion", row])])
  # share of each cocktail's total signal (summed height over its injections): in its standards'
  # correlation groups, in background (rows about as strong in the other cocktail: max <= 2x min of
  # the two cocktail means), and the rest
  Hz <- H; Hz[is.na(Hz)] <- 0
  sh <- sapply(c("S1", "S2"), function(k) {
    own <- ck == k; tot <- sum(Hz[, own])
    ing <- rows$cgroup %in% unique(rows$cgroup[na.omit(TL[feature_type == "main ion" & cocktail == k, row])])
    m1 <- rowMeans(Hz[, ck == "S1"]); m2 <- rowMeans(Hz[, ck == "S2"])
    bg <- !ing & pmax(m1, m2) <= 2 * pmin(m1, m2)
    c(std = 100 * sum(Hz[ing, own]) / tot, bg = 100 * sum(Hz[bg, own]) / tot)
  })
  real <- links[gate != "1 no row" & gate != "1 no main row"]
  data.table(label = label,
    sig_std_groups_S1 = round(sh["std", "S1"], 1), sig_std_groups_S2 = round(sh["std", "S2"], 1),
    sig_background_S1 = round(sh["bg", "S1"], 1), sig_background_S2 = round(sh["bg", "S2"], 1),
    grp_rows_grouped_pct = round(100 * mean(rows$csize > 1), 1),
    grp_n_groups = uniqueN(rows$cgroup[rows$csize > 1]),
    grp_largest = max(rows$csize),
    grp_rows_std_group_pct = round(100 * mean(rows$cgroup %in% std_groups), 1),
    grp_rows_iin_pct = round(100 * mean(!is.na(rows$iin)), 1),
    grp_links_expected = nrow(links),          # fixed: every expected ion of every standard (63)
    grp_links_possible = nrow(real),           # of those, both the ion and the main ion have a row in this run
    grp_links_corr = real[, sum(gate == "linked")],
    grp_links_direct = real[, sum(direct_edge %in% TRUE)],
    grp_corr_edges = nrow(E),
    grp_std_group_rows = sum(stdtab$group_size, na.rm = TRUE),
    grp_std_unexplained_sig_pct = if (nrow(unexp)) round(100 * unexp[!grepl("^unlisted ion|^13C|^other", explanation), sum(signal)] / sum(stdtab$signal_total, na.rm = TRUE), 1) else 0,
    grp_std_unexplained_small = if (nrow(unexp)) unexp[!grepl("^unlisted ion|^13C|^other", explanation), sum(pct_of_main < 1)] else 0L,
    grp_std_unexplained_pct = if (nrow(unexp)) round(100 * unexp[, sum(!grepl("^unlisted ion|^13C|^other", explanation))] / sum(stdtab$group_size, na.rm = TRUE), 1) else 0,
    grp_links_iin = real[, sum(same_iin, na.rm = TRUE)],
    grp_main_labelled = sum(!is.na(rows$iin[na.omit(TL[feature_type == "main ion", row])])),
    grp_main_label_ok = TL[feature_type == "main ion" & !is.na(row), sum(mapply(function(r, ion) grepl(ion, rows$ion_lab[r], fixed = TRUE), row, ion))],
    grp_links_label = real[, sum(label_correct, na.rm = TRUE)],
    grp_miss_rt = real[, sum(gate == "2 RT")], grp_miss_codet = real[, sum(gate == "3 co-detection")],
    grp_miss_hcorr = real[, sum(gate == "4 height corr")], grp_miss_shape = real[, sum(gate == "5 shape (inferred)")],
    grp_std_one_group = stdtab[main_found == TRUE, sum(ion_groups == 1)],
    grp_std_oversplit = stdtab[main_found == TRUE, sum(ion_groups > 1)],
    grp_std_merged = stdtab[main_found == TRUE, sum(other_standards > 0)],
    grp_unexplained = nrow(unexp),
    grp_unexplained_ion = if (nrow(unexp)) unexp[, sum(grepl("^unlisted ion|^13C", explanation))] else 0L)
}

for (sd in commandArgs(trailingOnly = TRUE)) {
  man <- fread(file.path(sd, "manifest.csv")); res_dir <- file.path(sd, "results")
  gfile <- ifelse(file.exists(file.path(man$output_dir, paste0(man$label, "_feature_networks_ms1_shape_correlation.csv"))),
                  file.path(man$output_dir, paste0(man$label, "_feature_networks_ms1_shape_correlation.csv")),
                  file.path(man$output_dir, paste0(man$label, "_mzmine_networking_iimn.graphml")))
  r <- rbindlist(lapply(which(file.exists(gfile)), function(i) { message(man$label[i])
    score_run(man$label[i], man$output_dir[i], file.path(sd, man$batch_file[i]), res_dir) }))
  fwrite(r, file.path(res_dir, "grouping_summary.csv"))
  print(t(r))
}
