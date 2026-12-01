#!/usr/bin/env Rscript
################################################################################
# delta_mz_list.R
# Data-driven list of m/z differences between co-eluting, correlated rows: for every MS1
# correlation edge (mzmine "Export feature networks to csv"), the m/z difference larger - smaller.
# Differences that recur across many independent pairs are neutral losses, adducts exchanges
# (e.g. Na-H) or isotopes; each recurring difference is matched to a list of known formulas.
#
# Usage: Rscript scripts/delta_mz_list.R <run dir>/<run label> <out.csv> [min pairs = 15]
################################################################################
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); run <- a[1]; out <- a[2]; minN <- if (length(a) > 2) as.integer(a[3]) else 15
ft <- fread(paste0(run, "_full_feature_table.csv"), select = c("id", "mz", "rt"))
E  <- fread(paste0(run, "_feature_networks_ms1_shape_correlation.csv"), header = FALSE)[, .(a = V1, b = V2, r = V4)]
E[, `:=`(mz_a = ft$mz[match(a, ft$id)], mz_b = ft$mz[match(b, ft$id)])]
E[, d := abs(mz_a - mz_b)]
E <- E[d > 0.5]                                                   # same-mass side peaks are a separate issue
# cluster differences: sort, start a new cluster when the gap to the previous value is > 2 mDa
E <- E[order(d)][, cl := cumsum(c(1, diff(d) > 0.002))]
C <- E[, .(n = .N, d = round(median(d), 4), d_sd_mDa = round(1000 * sd(d), 2), rows = uniqueN(c(a, b))), by = cl][n >= minN][order(-n)]
# known differences (neutral losses, adduct exchanges, isotopes); masses of the neutral or the exchange
K <- c(H2O = 18.010565, NH3 = 17.026549, CO = 27.994915, CO2 = 43.989829, HCOOH = 46.005479, CH2O = 30.010565,
       C2H2O = 42.010565, CH3OH = 32.026215, C2H4 = 28.031300, "2H2O" = 36.021129, "H2O+CO" = 46.005479, "H2O+CO2" = 62.000394,
       "2H2O+CO" = 64.016044, "CO+CO2" = 71.984744, "NH3+CO2" = 61.016378, "NH3+C2H2O" = 59.037114, "3H2O" = 54.031694,
       "Na-H" = 21.981943, "K-H" = 37.955882, "NH4-H" = 17.026549, "K-Na" = 15.973939, "NH4-Na" = -4.955395,
       "13C" = 1.003355, "2x13C" = 2.006710, C6H10O5 = 162.052823, C6H8O6 = 176.032088, "C3H4O3" = 88.016044, "C2H4O2" = 60.021129,
       CH2 = 14.015650, O = 15.994915, H2 = 2.015650, C5H8O4 = 132.042259, "HCOONa" = 67.987424, "NaCl" = 57.958622, "Na2-H2" = 43.963886)
K <- K[K > 0]
C[, match := vapply(d, function(x) { k <- names(K)[abs(K - x) <= 0.003]; if (length(k)) paste(k, collapse = " / ") else "" }, "")]
fwrite(C[, .(n_pairs = n, delta_mz = d, spread_mDa = d_sd_mDa, rows, match)], out)
print(head(C[, .(n_pairs = n, delta_mz = d, spread_mDa = d_sd_mDa, match)], 40))
