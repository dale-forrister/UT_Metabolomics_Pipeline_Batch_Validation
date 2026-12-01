#!/usr/bin/env Rscript
################################################################################
# signal_budget.R
# Where each cocktail's signal goes: the summed peak area of every row over that cocktail's
# injections, split into
#   standards' correlation groups (the group of each standard's main ion):
#     main ion | expected ions (truth list) | other adducts / 13C isotopes (comprehensive (+)) |
#     neutral losses (H2O, NH3, CO, CO2, HCOOH, CH3OH and combinations, from [M+H]+) | unexplained
#   standards' expected ions found as rows but outside the group
#   background: rows about as strong in the other cocktail (max <= 2x min of the cocktail means)
#   the rest: specific to this cocktail, not in a standard's group
# Reported for all rows and for rows eluting up to 11.5 min (before the column wash).
#
# Needs score_grouping.R output (<run>_grouping_links.csv / _grouping_unexplained.csv).
# Usage: Rscript scripts/signal_budget.R <run dir>/<run label> <results dir>/<run label>
################################################################################
suppressPackageStartupMessages({ library(data.table); library(igraph) })
a <- commandArgs(TRUE); run <- a[1]; res <- a[2]
f <- paste0(run, "_full_feature_table.csv"); h <- names(fread(f, nrows = 0))
ac <- grep("^datafile:S[12]_.*:area$", h, value = TRUE)
ft <- fread(f, select = c("id", "mz", "rt", ac)); A <- as.matrix(ft[, ..ac]); A[is.na(A)] <- 0
ck <- sub("^datafile:(S[12])_.*$", "\\1", ac)
E <- fread(paste0(run, "_feature_networks_ms1_shape_correlation.csv"), header = FALSE)
cg <- components(graph_from_data_frame(E[, .(V1, V2)], directed = FALSE, vertices = data.frame(name = ft$id)))$membership
TL <- fread("config/expected_features.csv")[as.logical(keep) == TRUE & offset == 0 & feature_type %in% c("main ion", "[M+H]+", "adduct")]
tol <- function(m) pmax(m * 5e-6, 0.001)
TL[, row := mapply(function(m, r) { c <- which(abs(ft$mz - m) <= tol(m) & abs(ft$rt - r) <= 0.1)
  if (!length(c)) NA_integer_ else c[which.max(rowSums(A[c, , drop = FALSE]))] }, mz, rt)]
u <- fread(paste0(res, "_grouping_unexplained.csv"))
# neutral losses from [M+H]+; M from the main ion via the [M+H]+ truth row or the main ion itself
src <- readLines("scripts/score_grouping.R"); i1 <- grep("^PART <-", src); i2 <- grep("^neutral_M", src); eval(parse(text = src[i1:i2]))
L <- c(H2O = 18.010565, NH3 = 17.026549, CO = 27.994915, CO2 = 43.989829, HCOOH = 46.005479, CH3OH = -32.026215)
combos <- unique(unlist(lapply(1:3, function(k) combn(rep(names(L), 2), k, paste, collapse = "+"))))
combos <- unique(vapply(strsplit(combos, "+", fixed = TRUE), function(x) paste(sort(x), collapse = "+"), ""))
LM <- setNames(vapply(strsplit(combos, "+", fixed = TRUE), function(x) sum(L[x]), 0), combos)
cls <- rep("background or other", nrow(ft))
budget <- list()
for (k in c("S1", "S2")) {
  own <- ck == k; m1 <- rowMeans(A[, ck == "S1"]); m2 <- rowMeans(A[, ck == "S2"])
  lab <- rep(NA_character_, nrow(ft))
  for (cp in unique(TL[cocktail == k, compound])) {
    t <- TL[compound == cp]; mr <- t[feature_type == "main ion", row]; if (is.na(mr)) next
    G <- which(cg == cg[mr]); M <- neutral_M(t[feature_type == "main ion", mz], t[feature_type == "main ion", ion]); MH <- M + 1.007276
    lab[G] <- ifelse(is.na(lab[G]), "group: unexplained", lab[G])
    known <- G[ft$id[G] %in% u[compound == cp & grepl("^unlisted|^13C", explanation), row]]
    lab[known] <- "group: other adducts / 13C"
    nl <- G[vapply(G, function(j) any(abs(ft$mz[j] - (MH - LM)) <= tol(ft$mz[j])), TRUE)]
    lab[intersect(nl, which(lab == "group: unexplained"))] <- "group: neutral losses"
    ex <- na.omit(t[feature_type != "main ion", row])
    lab[intersect(ex, G)] <- "group: expected ions"; lab[setdiff(ex, G)] <- "expected ions outside the group"
    lab[mr] <- "group: main ion"
  }
  bg <- is.na(lab) & pmax(m1, m2) <= 2 * pmin(m1, m2)
  lab[bg] <- "background (both cocktails)"; lab[is.na(lab)] <- "specific to this cocktail, no standard group"
  sig <- rowSums(A[, own])
  for (w in c("all RT", "RT <= 11.5 min")) {
    keep <- if (w == "all RT") rep(TRUE, nrow(ft)) else ft$rt <= 11.5
    budget[[paste(k, w)]] <- data.table(cocktail = k, window = w, class = lab[keep], sig = sig[keep])[, .(rows = .N, signal = sum(sig)), by = .(cocktail, window, class)]
  }
}
B <- rbindlist(budget, idcol = "set")[, pct := round(100 * signal / sum(signal), 1), by = set]
ord <- c("group: main ion", "group: expected ions", "group: other adducts / 13C", "group: neutral losses", "group: unexplained",
         "expected ions outside the group", "background (both cocktails)", "specific to this cocktail, no standard group")
W <- dcast(B, class ~ cocktail + window, value.var = "pct", fill = 0)[match(ord, class)]
R <- dcast(B, class ~ cocktail + window, value.var = "rows", fill = 0)[match(ord, class)]
cat("% of signal\n"); print(W); cat("\nrows\n"); print(R)
fwrite(B, paste0(res, "_signal_budget.csv"))
