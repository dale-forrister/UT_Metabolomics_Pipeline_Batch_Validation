#!/usr/bin/env Rscript
################################################################################
# noise_ceiling.R
# How high can the MS1 noise factor go before standards are lost, counting gap filling?
# For each run, standard and concentration: % of own-cocktail injections where the standard's
# main-ion row is detected, or gap-filled above the row's background (as in coverage_table.R).
# A standard counts as "kept" at a concentration when that % is >= 50.
# A standard whose main-ion row is not found at all scores 0.
#
# Usage: Rscript scripts/noise_ceiling.R sweeps/<sweep>
################################################################################
suppressPackageStartupMessages(library(data.table))
sd <- commandArgs(TRUE)[1]
man <- fread(file.path(sd, "manifest.csv"))
truth <- fread("config/standards_truth_table.csv")
res <- rbindlist(lapply(seq_len(nrow(man)), function(i) {
  f <- file.path(sd, "results", paste0(man$label[i], "_std_values.csv"))
  d <- fread(f)[cocktail == "own"]
  d[, val := state %in% "DETECTED" | (state %in% "ESTIMATED" & area > noise)]
  d[, .(det = 100 * mean(state %in% "DETECTED"), val = 100 * mean(val)), by = .(compound, conc)][, nf := man$ms1_noise_factor[i]]
}))
# fill in standards that have no main-ion row in a run
cmp <- unique(res$compound); grid <- CJ(compound = cmp, conc = paste0("C", 1:5), nf = man$ms1_noise_factor)
res <- merge(grid, res, all.x = TRUE); res[is.na(det), `:=`(det = 0, val = 0)]
fwrite(res, file.path(sd, "results", "noise_ceiling_by_standard.csv"))
cat("Standards kept (>= 50% of own-cocktail injections detected or filled above background), of", length(cmp), "\n")
print(dcast(res[, .(kept = sum(val >= 50)), by = .(nf, conc)], nf ~ conc, value.var = "kept"), row.names = FALSE)
cat("\nSame, detected only (no gap filling)\n")
print(dcast(res[, .(kept = sum(det >= 50)), by = .(nf, conc)], nf ~ conc, value.var = "kept"), row.names = FALSE)
cat("\nMean % of own-cocktail injections with a value (detected or filled above background)\n")
print(dcast(res[, .(v = round(mean(val))), by = .(nf, conc)], nf ~ conc, value.var = "v"), row.names = FALSE)
for (cc in c("C1", "C5")) {
  cat("\n", cc, ": % detected or filled above background, per standard\n", sep = "")
  print(dcast(res[conc == cc], compound ~ nf, value.var = "val", fun.aggregate = function(v) round(v)), row.names = FALSE)
}
