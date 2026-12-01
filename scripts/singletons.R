#!/usr/bin/env Rscript
################################################################################
# singletons.R
# How much of the run is singletons, and would removing them cost standards?
#   detection: number of injections where the row is DETECTED (not gap-filled), within its
#              stronger cocktail (100 injections each)
#   grouping:  the row has no correlation edge (alone in its correlation group)
# Signal = summed area over all S1 + S2 injections (gap-filled values included).
# Standard rows = the truth list's main ions and expected ions (m/z 5 ppm, RT 0.1 min).
#
# Usage: Rscript scripts/singletons.R <run dir>/<run label>
################################################################################
suppressPackageStartupMessages(library(data.table))
run <- commandArgs(TRUE)[1]
f <- paste0(run, "_full_feature_table.csv"); h <- names(fread(f, nrows = 0))
ac <- grep("^datafile:S[12]_.*:area$", h, value = TRUE); sc <- sub("area$", "feature_state", ac)
ft <- fread(f, select = c("id", "mz", "rt", ac, sc))
A <- as.matrix(ft[, ..ac]); A[is.na(A)] <- 0; D <- as.matrix(ft[, ..sc]) == "DETECTED"; D[is.na(D)] <- FALSE
ck <- sub("^datafile:(S[12])_.*$", "\\1", ac)
det <- pmax(rowSums(D[, ck == "S1"]), rowSums(D[, ck == "S2"]))          # detections in the stronger cocktail
E <- fread(paste0(run, "_feature_networks_ms1_shape_correlation.csv"), header = FALSE)
grouped <- ft$id %in% c(E$V1, E$V2)
sig <- rowSums(A); tot <- sum(sig)
TL <- fread("config/expected_features.csv")[as.logical(keep) == TRUE & offset == 0 & feature_type %in% c("main ion", "[M+H]+", "adduct")]
TL[, row := mapply(function(m, r) { c <- which(abs(ft$mz - m) <= pmax(m * 5e-6, 0.001) & abs(ft$rt - r) <= 0.1)
  if (!length(c)) NA_integer_ else c[which.max(sig[c])] }, mz, rt)]
std <- seq_len(nrow(ft)) %in% TL$row; main <- seq_len(nrow(ft)) %in% TL[feature_type == "main ion", row]
bins <- cut(det, c(-1, 0, 1, 2, 4, 9, 24, 49, 100), labels = c("0 (only gap-filled)", "1", "2", "3-4", "5-9", "10-24", "25-49", "50-100"))
x <- data.table(bin = bins, grouped, sig, std, main, late = ft$rt > 11.5)
cat("Detections in the stronger cocktail (of 100 injections):\n")
print(x[, .(rows = .N, pct_rows = round(100 * .N / nrow(x), 1), pct_signal = round(100 * sum(sig) / tot, 2),
            in_corr_group = round(100 * mean(grouped)), standard_ions = sum(std), main_ions = sum(main)), keyby = bin])
cat("\nCorrelation grouping:\n")
print(x[, .(rows = .N, pct_rows = round(100 * .N / nrow(x), 1), pct_signal = round(100 * sum(sig) / tot, 1),
            standard_ions = sum(std), main_ions = sum(main)), by = .(in_correlation_group = grouped)])
cat("\nStandard ions by detections (main ions in brackets):\n")
print(TL[!is.na(row), .(compound, ion, feature_type, detections = det[row], grouped = grouped[row])][order(detections)][1:12])
cat("\nBoth kinds together (detections in the stronger cocktail x correlation group):\n")
x[, det_class := fifelse(as.integer(bin) <= 3, "1-2 detections", fifelse(as.integer(bin) <= 4, "3-4", "5+"))]
print(dcast(x[, .(v = sprintf("%d rows, %.1f%% signal, %d std ions", .N, 100 * sum(sig) / tot, sum(std))), by = .(det_class, grouped)],
            det_class ~ grouped, value.var = "v"))
