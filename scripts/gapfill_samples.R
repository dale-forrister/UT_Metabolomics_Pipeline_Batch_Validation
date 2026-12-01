#!/usr/bin/env Rscript
# gapfill_samples.R
# What gap filling does to the whole feature table, as a stand-in for sample comparisons
# (README section 11, "Gap filling in sample comparisons"). mzmine's feature table only.
#   1. filled share of values and of signal (area); size of each filled value relative to its
#      row's median DETECTED area
#   2. rows by how many injections they were DETECTED in: rows, filled share, share of signal
#   3. absent-group test: rows DETECTED in >= 10 / 25 / 50 injections of one cocktail and in none
#      of the other; how often gap filling puts a value in the other cocktail and how large it is
#   4. post-export filters: rows and signal removed, expected ions ([M+H]+ and adducts) lost,
#      and for value filters the standards' own fills kept (from gapfill_diag.R's _fills.csv)
# Groups = cocktail x concentration (20 injections each).
# Usage: Rscript scripts/gapfill_samples.R <run_dir>   (run gapfill_diag.R on it first)
suppressMessages(library(data.table))
rd <- commandArgs(TRUE)[1]; lab <- basename(rd)
ft <- fread(file.path(rd, paste0(lab, "_full_feature_table.csv")), colClasses = "character")
st <- grep("^datafile:S[12]_C[1-5]_.*:feature_state$", names(ft), value = TRUE)
f <- sub("^datafile:(.*):feature_state$", "\\1", st); ck <- substr(f, 1, 2); conc <- substr(f, 4, 5); grp <- paste(ck, conc)
S <- as.matrix(ft[, ..st]); S[is.na(S)] <- ""
A <- matrix(suppressWarnings(as.numeric(as.matrix(ft[, sub("feature_state$", "area", st), with = FALSE]))), nrow(ft))
DET <- S == "DETECTED"; EST <- S == "ESTIMATED"; VAL <- DET | EST
mz <- as.numeric(ft$mz); rt <- as.numeric(ft$rt); nd <- rowSums(DET); tot <- sum(A[VAL], na.rm = TRUE)
pct <- function(x) round(100 * x, 1)

med <- apply(ifelse(DET, A, NA), 1, median, na.rm = TRUE); r <- (A / med)[EST]; r <- r[is.finite(r)]
cat(sprintf("1. %d rows, %d injections | filled: %.1f%% of values, %.1f%% of signal\n   filled value / row's median detected area: median %.2f, quartiles %.2f-%.2f; below 0.1: %.0f%%, below 0.01: %.0f%%\n",
            nrow(ft), length(f), pct(sum(EST) / sum(VAL)), pct(sum(A[EST], na.rm = TRUE) / tot),
            median(r), quantile(r, .25), quantile(r, .75), 100 * mean(r < 0.1), 100 * mean(r < 0.01)))

bin <- cut(nd, c(0, 2, 5, 20, 100, Inf), labels = c("1-2", "3-5", "6-20", "21-100", ">100"))
cat("\n2. rows by injections detected in:\n")
print(rbindlist(lapply(levels(bin), function(b) { i <- which(bin == b)
  data.table(detected_in = b, rows = length(i), filled_pct = pct(sum(EST[i, ]) / sum(VAL[i, ])),
             signal_pct = pct(sum(A[i, ][VAL[i, ]], na.rm = TRUE) / tot),
             fill_vs_peak = round(median((A[i, ] / med[i])[EST[i, ]], na.rm = TRUE), 2)) })))

d1 <- rowSums(DET[, ck == "S1"]); d2 <- rowSums(DET[, ck == "S2"])
cat("\n3. rows detected in one cocktail only (absent from the other):\n")
print(rbindlist(lapply(c(10, 25, 50), function(k) { sp <- which((d1 >= k & d2 == 0) | (d2 >= k & d1 == 0))
  z <- rbindlist(lapply(sp, function(i) { pres <- if (d1[i] > 0) ck == "S1" else ck == "S2"
    pm <- median(A[i, pres & DET[i, ]]); e <- EST[i, !pres]
    data.table(filled = mean(e), ratio = if (any(e)) median(A[i, !pres][e] / pm) else NA_real_) }))
  data.table(detected_in_at_least = k, rows = length(sp), absent_injections_filled_pct = pct(mean(z$filled)),
             rows_with_a_fill = sum(z$filled > 0), fill_vs_present_median = signif(median(z$ratio, na.rm = TRUE), 2)) })))

G <- unique(grp); DG <- sapply(G, function(g) rowSums(DET[, grp == g, drop = FALSE])); mx <- apply(DG, 1, max)
fs <- rowSums(EST) / rowSums(VAL)
te <- fread("config/expected_features.csv")[as.logical(keep) == TRUE & feature_type %in% c("[M+H]+", "adduct")]
er <- sapply(seq_len(nrow(te)), function(k) { y <- te[k]; j <- which(abs(mz - y$mz) / y$mz * 1e6 <= 10 & abs(rt - y$rt) <= 0.2)
  if (!length(j)) return(NA_integer_); j[which.max(rowSums(DET[j, ck == y$cocktail, drop = FALSE]))] })
er <- er[!is.na(er)]
rowf <- function(name, drop) data.table(filter = name, rows_removed = sum(drop), rows_removed_pct = pct(mean(drop)),
  signal_removed_pct = pct(sum(A[drop, ][VAL[drop, ]], na.rm = TRUE) / tot), expected_ions_lost = sum(drop[er]))
cat(sprintf("\n4a. row filters (expected ions with a row: %d of %d):\n", length(er), nrow(te)))
print(rbind(rowf("detected in < 2 injections", nd < 2), rowf("detected in < 3 injections", nd < 3),
            rowf("detected in < 3 injections of every group", mx < 3), rowf("detected in < 5 injections of every group", mx < 5),
            rowf("> 90% of values filled", fs > 0.9), rowf("> 80% of values filled", fs > 0.8)))

fl <- fread(file.path("sweeps", basename(dirname(rd)), "results", paste0(lab, "_fills.csv")))
cat("\n4b. value filters:\n")
for (X in c(1e4, 2e4, 5e4)) cat(sprintf("   remove fills below area %g: %.0f%% of all fills removed | standards' own fills above background kept %d of %d\n",
  X, 100 * mean(A[EST] < X, na.rm = TRUE), sum(fl[above_bg == TRUE]$area >= X), sum(fl$above_bg)))
cat(sprintf("   (1st percentile of detected areas: %.0f)\n", quantile(A[DET], 0.01, na.rm = TRUE)))
keep <- EST & DG[, match(grp, G)] >= 1
cat(sprintf("   keep a fill only if the row is detected in >= 1 injection of the same group: %.0f%% of fills kept (%.0f%% of filled signal)\n",
            100 * sum(keep) / sum(EST), 100 * sum(A[keep], na.rm = TRUE) / sum(A[EST], na.rm = TRUE)))
tm <- fread("config/expected_features.csv")[feature_type == "main ion" & as.logical(keep) == TRUE]
s <- rbindlist(lapply(seq_len(nrow(tm)), function(k) { y <- tm[k]; j <- which(abs(mz - y$mz) / y$mz * 1e6 <= 10 & abs(rt - y$rt) <= 0.2)
  if (!length(j)) return(NULL); own <- ck == y$cocktail; j <- j[which.max(rowSums(DET[j, own, drop = FALSE]))]
  data.table(own_fill = sum(EST[j, own]), own_kept = sum(keep[j, own]), absent_fill = sum(EST[j, !own]), absent_kept = sum(keep[j, !own]),
             absent_picked = sum(DET[j, !own])) }))
cat(sprintf("     standards' main ions: own-cocktail fills kept %d of %d; fills where the standard is absent kept %d of %d (plus %d picked peaks there)\n",
            sum(s$own_kept), sum(s$own_fill), sum(s$absent_kept), sum(s$absent_fill), sum(s$absent_picked)))
