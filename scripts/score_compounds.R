#!/usr/bin/env Rscript
################################################################################
# score_compounds.R
# Scores mzmine compound grouping (<run>_compounds.csv, Row selection = compounds) against the
# truth list: per standard, the compound holding its main ion; how many of its expected ions
# (rows found within 5 ppm / 0.1 min) are in that compound; how many compounds its ions are
# spread over; whether the compound's neutral mass is the standard's; other standards inside.
#
# Writes results/<run>_compounds_std.csv and results/compound_summary.csv (one row per run).
# Usage: Rscript scripts/score_compounds.R sweeps/<sweep> [...]
################################################################################
suppressPackageStartupMessages(library(data.table))
TL <- fread("config/expected_features.csv")[as.logical(keep) == TRUE & offset == 0 & feature_type %in% c("main ion", "[M+H]+", "adduct")]
tol <- function(m) pmax(m * 5e-6, 0.001)
src <- readLines("scripts/score_grouping.R"); i1 <- grep("^PART <-", src); i2 <- grep("^neutral_M", src); eval(parse(text = src[i1:i2]))

score_run <- function(label, out_dir, res_dir) {
  run <- file.path(out_dir, label)
  hdr <- names(fread(paste0(run, "_full_feature_table.csv"), nrows = 0)); ac <- grep("^datafile:S[12]_.*:area$", hdr, value = TRUE)
  ft <- fread(paste0(run, "_full_feature_table.csv"), select = c("id", "mz", "rt", "height", ac))
  Am <- as.matrix(ft[, ..ac]); Am[is.na(Am)] <- 0; ckc <- sub("^datafile:(S[12])_.*$", "\\1", ac)
  mS <- list(S1 = rowMeans(Am[, ckc == "S1"]), S2 = rowMeans(Am[, ckc == "S2"]))
  cp <- fread(paste0(run, "_compounds.csv"), select = intersect(c("compound_id", "compound_members_json", "neutral_mass"),
                                                                 names(fread(paste0(run, "_compounds.csv"), nrows = 0))))
  if (!"neutral_mass" %in% names(cp)) cp[, neutral_mass := NA_real_]                     # absent without IIN
  mem <- unique(cp[, .(row = as.integer(regmatches(compound_members_json, gregexpr("(?<=\"\"id\"\":)[0-9]+", compound_members_json, perl = TRUE))[[1]])),
                   by = .(compound_id, neutral_mass)])
  mem[, size := .N, by = compound_id]
  t <- copy(TL)
  t[, row := mapply(function(m, r) { c <- which(abs(ft$mz - m) <= tol(m) & abs(ft$rt - r) <= 0.1)
    if (!length(c)) NA_integer_ else ft$id[c[which.max(ft$height[c])]] }, mz, rt)]
  std <- t[, {
    mr <- row[feature_type == "main ion"]; ion_rows <- na.omit(row[feature_type != "main ion"])
    M <- neutral_M(mz[feature_type == "main ion"], ion[feature_type == "main ion"])
    cmp <- if (is.na(mr)) NA_integer_ else mem[row == mr, compound_id][1]
    my <- na.omit(row); comps <- unique(mem[row %in% my, compound_id])
    others <- setdiff(t[!is.na(row) & compound != .BY$compound, row], my)
    .(main_found = !is.na(mr), compound = cmp, size = if (is.na(cmp)) NA_integer_ else mem[compound_id == cmp, .N],
      ions_with_row = length(ion_rows), ions_in_compound = sum(ion_rows %in% mem[compound_id == cmp, row]),
      compounds_spanned = length(comps),
      neutral_mass = if (is.na(cmp)) NA_real_ else mem[compound_id == cmp, neutral_mass][1], true_M = round(M, 4),
      mass_ok = !is.na(cmp) && isTRUE(abs(mem[compound_id == cmp, neutral_mass][1] - M) <= 0.005),
      other_standards = length(intersect(others, mem[compound_id == cmp, row])),
      background_members = if (is.na(cmp)) NA_integer_ else {
        k <- cocktail[1]; o <- setdiff(c("S1", "S2"), k); j <- match(mem[compound_id == cmp, row], ft$id)
        sum(mS[[k]][j] <= 2 * mS[[o]][j]) })
  }, by = compound]
  fwrite(std, file.path(res_dir, paste0(label, "_compounds_std.csv")))
  s <- std[main_found == TRUE]
  data.table(label = label, cmp_n = uniqueN(mem$compound_id), cmp_multi = uniqueN(mem[size > 1, compound_id]),
    cmp_ions_possible = sum(s$ions_with_row), cmp_ions_in = sum(s$ions_in_compound),
    cmp_std_one = sum(s$compounds_spanned == 1), cmp_std_split = sum(s$compounds_spanned > 1),
    cmp_mass_ok = sum(s$mass_ok), cmp_merged = sum(s$other_standards > 0),
    cmp_std_rows = sum(s$size, na.rm = TRUE), cmp_std_median_size = median(s$size, na.rm = TRUE),
    cmp_std_largest = max(s$size, na.rm = TRUE), cmp_std_background = sum(s$background_members, na.rm = TRUE),
    cmp_largest = max(mem$size))
}
for (sd in commandArgs(TRUE)) {
  man <- fread(file.path(sd, "manifest.csv")); res_dir <- file.path(sd, "results")
  ok <- file.exists(file.path(man$output_dir, paste0(man$label, "_compounds.csv")))
  r <- rbindlist(lapply(which(ok), function(i) score_run(man$label[i], man$output_dir[i], res_dir)))
  fwrite(r, file.path(res_dir, "compound_summary.csv")); print(r)
}
