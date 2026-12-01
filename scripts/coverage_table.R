#!/usr/bin/env Rscript
################################################################################
# coverage_table.R
# For each standard and concentration (C1-C5): % of own-cocktail injections in which the
# standard's main-ion row has a value - detected only, and detected or gap-filled above the
# row's background (95th percentile of its values in the other cocktail).
#
# Reads results/<run>_std_values.csv (written by score_gapfill_dups.R).
# Usage: Rscript scripts/coverage_table.R <run>_std_values.csv [<run2>_std_values.csv ...]
################################################################################
suppressPackageStartupMessages(library(data.table))
for (f in commandArgs(TRUE)) {
  d <- fread(f)[cocktail == "own"]
  d[, `:=`(det = state %in% "DETECTED", val = state %in% "DETECTED" | (state %in% "ESTIMATED" & area > noise))]
  s <- d[, .(cell = sprintf("%3.0f / %3.0f", 100 * mean(det), 100 * mean(val))), by = .(compound, conc)]
  w <- dcast(s, compound ~ conc, value.var = "cell")
  tot <- d[, .(det = round(100 * mean(det)), val = round(100 * mean(val))), by = conc]
  cat("\n==", sub("_std_values.csv$", "", basename(f)), " (% detected / % detected or filled above background)\n")
  print(w, row.names = FALSE)
  print(dcast(melt(tot, id.vars = "conc"), variable ~ conc), row.names = FALSE)
}
