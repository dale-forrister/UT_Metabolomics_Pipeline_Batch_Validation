#!/usr/bin/env Rscript
################################################################################
# sweep_table.R
# The standard score table for a sweep, as markdown: the same rows, in the same order, for
# every sweep (the metrics of the README "Scoring (every sweep)" section). One column per run,
# in manifest order; the default run is marked "(default)".
#
# Usage (from the project root): Rscript scripts/sweep_table.R sweeps/<sweep>[:<default run>] ...
#   runs labelled *_default are marked automatically; otherwise name it, e.g. sweeps/v2_r1_ms1_noise:ms1nf100
################################################################################

suppressPackageStartupMessages(library(data.table))

ROWS <- list(
  # label                                         , value from summary.csv
  c("Features",                                     "n_features"),
  c("Main ion recovery vs raw EIC",                 "truth_main_recovery", "%"),
  c("Standards found (main ion recovery >= 50%)",   "truth_n_std_main_found", "/21"),
  c("Main ion detected, all / C5",                  "main_detected_pct|main_detected_C5", "%"),
  c("[M+H]+ and adducts found",                     "truth_ions_found"),
  c("Secondary peaks found",                        "truth_secondary_found"),
  c("Merged (resolver)",                            "truth_merged"),
  c("Over-split (resolver)",                        "truth_oversplit"),
  c("Unexpected peaks / extra rows",                "truth_unexpected_peaks|truth_extra_rows"),
  c("Misplaced (alignment: compounds mixed)",       "truth_misplaced"),
  c("Features split over rows (alignment)",         "truth_features_split"),
  c("p- / 3-coumaric mixed",                        "truth_coumaric_mixed"),
  c("Detected in the wrong cocktail",               "main_other_cocktail_pct", "%"),
  c("Standards annotated",                          "n_std_annotated", "/21"),
  c("Run time (min)",                               "batch_minutes")
)
# extra rows from score_gapfill_dups.R (results/extra_summary.csv), shown when that file exists
EXTRA <- list(
  c("Gap-filled values (% of all values)",          "gf_cells_pct", "%"),
  c("Rows mostly gap-filled (detected <= 5, values >= 20)", "gf_rows_mostly_filled"),
  c("Standards: filled values / match raw peak / too low / no raw peak", "gf_std_filled|gf_std_match|gf_std_low|gf_std_noraw"),
  c("Standards: filled values above / at or below the background (other cocktail)", "gf_rescued|gf_noise"),
  c("Standards at C5: detected / detected or filled above background", "c5_det_pct|c5_det_resc_pct", "%"),
  c("Standards: missing although the raw EIC has the peak", "gf_std_missing"),
  c("Standards: values in the wrong cocktail (incl. filled)", "gf_other_pct", "%"),
  c("Same-mass row pairs within 0.1 / 0.2 min (all / on standards)", "pairs_0p1|pairs_0p2|pairs_0p2_std"),
  c("Rows mixing peaks (detection RT spread > 0.3 / 0.5 min)", "mixed_rows_0p3|mixed_rows_0p5")
)

# extra rows from score_grouping.R (results/grouping_summary.csv), shown when that file exists
GROUP <- list(
  c("Run signal in the standards' correlation groups, S1 / S2", "sig_std_groups_S1|sig_std_groups_S2", "%"),
  c("Run signal in background (as strong in both cocktails), S1 / S2", "sig_background_S1|sig_background_S2", "%"),
  c("Rows in a correlation group / in a standard's group", "grp_rows_grouped_pct|grp_rows_std_group_pct", "%"),
  c("Correlation groups / largest (rows)",          "grp_n_groups|grp_largest"),
  c("Rows with an ion identity (IIN)",              "grp_rows_iin_pct", "%"),
  c("Correlation edges",                            "grp_corr_edges"),
  c("Standards: expected ion links / in correlation group / direct edge to main ion", "grp_links_possible|grp_links_corr|grp_links_direct"),
  c("Standards: rows in their groups / unexplained by any m/z difference (% of rows)", "grp_std_group_rows|grp_std_unexplained_pct"),
  c("Standards: unexplained, % of the groups' signal / rows < 1% of their main ion", "grp_std_unexplained_sig_pct|grp_std_unexplained_small"),
  c("Standards: expected ion links in ion network / correct ion label", "grp_links_iin|grp_links_label"),
  c("Standards: main ion with an ion identity / with the correct label", "grp_main_labelled|grp_main_label_ok", "/21"),
  c("Standards: links missed by RT / co-detection / height corr / shape (inferred)", "grp_miss_rt|grp_miss_codet|grp_miss_hcorr|grp_miss_shape"),
  c("Standards: ions in one group / over-split / merged with another standard", "grp_std_one_group|grp_std_oversplit|grp_std_merged"),
  c("Standards: unexplained group members / of these a known ion type or isotope", "grp_unexplained|grp_unexplained_ion")
)

# extra rows from score_compounds.R (results/compound_summary.csv), shown when that file exists
COMPOUND <- list(
  c("Compounds / with more than one member / largest", "cmp_n|cmp_multi|cmp_largest"),
  c("Standards: expected ions in the main ion's compound (of those with a row)", "cmp_ions_in|cmp_ions_possible"),
  c("Standards: ions in one compound / split over several", "cmp_std_one|cmp_std_split"),
  c("Standards: compound neutral mass correct / merged with another standard", "cmp_mass_ok|cmp_merged"),
  c("Standards' compounds: rows / median size / largest / background members", "cmp_std_rows|cmp_std_median_size|cmp_std_largest|cmp_std_background")
)

fmt <- function(x) ifelse(is.na(x), "", ifelse(is.numeric(x) & x >= 1000, format(x, big.mark = ",", trim = TRUE), as.character(x)))

for (a in commandArgs(trailingOnly = TRUE)) {
  sd <- sub(":.*$", "", a); dflt <- if (grepl(":", a)) sub("^[^:]*:", "", a) else ""
  s <- fread(file.path(sd, "results", "summary.csv"))
  m <- fread(file.path(sd, "manifest.csv"))
  s <- s[match(m$label, label)][!is.na(label)]   # runs not scored yet are left out
  ex_file <- file.path(sd, "results", "extra_summary.csv")
  rows <- ROWS
  if (file.exists(ex_file)) { s <- merge(s, fread(ex_file), by = "label", all.x = TRUE, sort = FALSE); rows <- c(ROWS, EXTRA) }
  gr_file <- file.path(sd, "results", "grouping_summary.csv")
  if (file.exists(gr_file)) { s <- merge(s, fread(gr_file), by = "label", all.x = TRUE, sort = FALSE); rows <- c(rows, GROUP) }
  cp_file <- file.path(sd, "results", "compound_summary.csv")
  if (file.exists(cp_file)) { s <- merge(s, fread(cp_file), by = "label", all.x = TRUE, sort = FALSE); rows <- c(rows, COMPOUND) }
  s <- s[match(m$label, label)][!is.na(label)]
  runs <- sub(paste0("^", basename(sd), "_"), "", s$label)
  runs[runs == dflt] <- paste0(runs[runs == dflt], "_default")
  runs <- ifelse(grepl("_default$", runs), paste0("**", sub("_default$", "", runs), " (default)**"), runs)
  cell <- function(r) {
    cols <- strsplit(r[2], "|", fixed = TRUE)[[1]]
    v <- sapply(cols, function(cc) if (cc %in% names(s)) fmt(s[[cc]]) else rep("", nrow(s)))
    v <- if (is.matrix(v)) apply(v, 1, paste, collapse = " / ") else paste(v, collapse = " / ")
    if (length(r) > 2) v <- paste0(v, r[3])
    v
  }
  cat(sprintf("`%s`\n\n", basename(sd)))
  cat("| Metric |", paste(runs, collapse = " | "), "|\n")
  cat("|---|", paste(rep("---", length(runs)), collapse = "|"), "|\n", sep = "")
  for (r in rows) cat("|", r[1], "|", paste(cell(r), collapse = " | "), "|\n")
  cat("\n")
}
