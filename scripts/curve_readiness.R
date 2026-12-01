#!/usr/bin/env Rscript
################################################################################
# curve_readiness.R
# Can each standard's main ion give a response-factor curve (C1-C5) at a given setting?
# Per run and standard, from results/<run>_std_values.csv (score_gapfill_dups.R) and
# docs/noise_sweep/noise_main_by_conc.csv-style recovery (ion_coverage.R):
#   points        concentrations where the main ion has a value (detected, or gap-filled above
#                 background) in >= 50% of the injections where the raw data have it
#   monotonic     median area falls from each usable concentration to the next lower one
#   filled_ok     % of gap-filled values within 0.5-2x of the raw EIC apex height in that injection
#   filled_low    % of gap-filled values below 0.5x (a slice of the peak, e.g. a drifted peak)
# Usage: Rscript scripts/curve_readiness.R sweeps/<sweep> [...]
################################################################################
suppressPackageStartupMessages(library(data.table))
for (sd in commandArgs(TRUE)) {
  man <- fread(file.path(sd, "manifest.csv")); ic <- fread(file.path(sd, "results", "ion_coverage.csv"))
  for (i in seq_len(nrow(man))) {
    l <- man$label[i]
    sv <- fread(file.path(sd, "results", paste0(l, "_std_values.csv")))[cocktail == "own"]
    sv[, ok := state %in% "DETECTED" | (state %in% "ESTIMATED" & area > noise)]
    rc <- ic[label == l & family == "Main ion", .(compound, conc, n_raw, r = ifelse(n_raw > 0, 100 * val / n_raw, NA))]
    pts <- rc[n_raw >= 5 & r >= 50, .(points = .N, levels = paste(sort(conc), collapse = " ")), by = compound]
    med <- sv[ok == TRUE, .(m = median(area)), by = .(compound, conc)]
    med <- merge(med, rc[n_raw >= 5 & r >= 50, .(compound, conc)], by = c("compound", "conc"))
    mono <- med[order(compound, conc), .(monotonic = all(diff(m) < 0)), by = compound]
    fil <- sv[state %in% "ESTIMATED" & area > noise & !is.na(raw_h), .(n_filled = .N, filled_ok = round(100 * mean(ratio >= 0.5 & ratio <= 2)),
                                                                     filled_low = round(100 * mean(ratio < 0.5))), by = compound]
    out <- Reduce(function(a, b) merge(a, b, by = "compound", all = TRUE), list(data.table(compound = unique(rc$compound)), pts, mono, fil))
    out[is.na(points), points := 0L]
    fwrite(out, file.path(sd, "results", paste0(l, "_curve_readiness.csv")))
    cat(sprintf("\n== %s: standards with a 5-point curve %d, >= 4 points %d, >= 3 points %d; monotonic %d of %d with >= 2 points; filled values within 0.5-2x of raw %d%% (%d values)\n",
        l, sum(out$points == 5), sum(out$points >= 4), sum(out$points >= 3), sum(out$monotonic & out$points >= 2, na.rm = TRUE), sum(out$points >= 2),
        round(100 * sv[state %in% "ESTIMATED" & area > noise & !is.na(raw_h), mean(ratio >= 0.5 & ratio <= 2)]),
        sv[state %in% "ESTIMATED" & area > noise & !is.na(raw_h), .N]))
  }
}
