#!/usr/bin/env Rscript
# gapfill_diag.R
# How good the gap-filled values are, from mzmine's feature table only (README section 11):
#   per run: share of gap-filled values among all values in the cocktail injections, and rows
#   that are mostly gap-filled (DETECTED in <= 5 injections, a value in >= 20)
#   per standard (its main-ion row: within 10 ppm and 0.2 min of the truth list, the row DETECTED
#   in the most own-cocktail injections), each gap-filled value in an own-cocktail injection:
#     background  above / at or below the row's background = 95th percentile of its values in
#                 the OTHER cocktail's injections, where the standard is absent
#     consistent  0.5-2x the median DETECTED area of the same standard at the same concentration
#                 (low / high outside that; "no picked peak" if none was detected at that level)
#   coverage per standard and concentration: % of own injections DETECTED / DETECTED or filled
#   above background
#   injections whose main-ion areas read far from their concentration (median over standards of
#   area / median area at that concentration)
# Usage: Rscript scripts/gapfill_diag.R <run_dir> [--plot]
suppressMessages({library(data.table); library(ggplot2)})
a <- commandArgs(TRUE); rd <- a[1]; lab <- basename(rd); do_plot <- "--plot" %in% a
ft <- fread(file.path(rd, paste0(lab, "_full_feature_table.csv")), colClasses = "character")
st <- grep("^datafile:S[12]_C[1-5]_.*:feature_state$", names(ft), value = TRUE)
f <- sub("^datafile:(.*):feature_state$", "\\1", st); ck <- substr(f, 1, 2); conc <- substr(f, 4, 5)
S <- as.matrix(ft[, ..st]); S[is.na(S)] <- ""
A <- matrix(suppressWarnings(as.numeric(as.matrix(ft[, sub("feature_state$", "area", st), with = FALSE]))), nrow(ft))
DET <- S == "DETECTED"; EST <- S == "ESTIMATED"; VAL <- DET | EST
mz <- as.numeric(ft$mz); rt <- as.numeric(ft$rt)
nd <- rowSums(DET); nv <- rowSums(VAL)
cat(sprintf("%s: %d rows | gap-filled values %.1f%% of all values | rows mostly gap-filled (detected <= 5, values >= 20): %d\n",
            lab, nrow(ft), 100 * sum(EST) / sum(VAL), sum(nd <= 5 & nv >= 20)))
tl <- fread("config/expected_features.csv")[feature_type == "main ion" & as.logical(keep) == TRUE]
out <- list(); cov <- list(); pts <- list()
for (i in seq_len(nrow(tl))) {
  x <- tl[i]; j <- which(abs(mz - x$mz) / x$mz * 1e6 <= 10 & abs(rt - x$rt) <= 0.2)
  own <- ck == x$cocktail; if (!length(j)) next
  j <- j[which.max(rowSums(DET[j, own, drop = FALSE]))]
  bg <- quantile(c(A[j, !own & VAL[j, ]], 0), 0.95, na.rm = TRUE)
  med <- tapply(ifelse(DET[j, ] & own, A[j, ], NA), conc, median, na.rm = TRUE)
  e <- which(EST[j, ] & own)
  r <- A[j, e] / med[conc[e]]
  out[[x$compound]] <- data.table(compound = x$compound, file = f[e], conc = conc[e], area = A[j, e], above_bg = A[j, e] > bg,
    consistency = fifelse(is.na(r), "no picked peak", fifelse(r < 0.5, "low", fifelse(r > 2, "high", "consistent"))))
  cov[[x$compound]] <- data.table(compound = x$compound, conc = sort(unique(conc)),
    detected = sapply(sort(unique(conc)), function(cc) round(100 * mean(DET[j, own & conc == cc]))),
    with_fill = sapply(sort(unique(conc)), function(cc) round(100 * mean((DET[j, ] | (EST[j, ] & A[j, ] > bg))[own & conc == cc]))))
  pts[[x$compound]] <- data.table(compound = x$compound, conc = ifelse(own, conc, "other cocktail"), area = A[j, ], file = f,
    kind = fifelse(DET[j, ], "detected", fifelse(EST[j, ] & A[j, ] > bg, "filled, above background", fifelse(EST[j, ], "filled, at or below background", "none"))),
    own = own, bg = bg)
}
o <- rbindlist(out)
cat(sprintf("standards' filled values (main ion, own cocktail): %d | above background %d, at or below %d | consistent with picked values at that concentration %d, low %d, high %d, no picked peak %d\n",
            nrow(o), sum(o$above_bg), sum(!o$above_bg), sum(o$consistency == "consistent"), sum(o$consistency == "low"), sum(o$consistency == "high"), sum(o$consistency == "no picked peak")))
fwrite(o, file.path("sweeps", basename(dirname(rd)), "results", paste0(lab, "_fills.csv")))
print(o[, .(filled = .N, above_bg = sum(above_bg), consistent = sum(consistency == "consistent"), low = sum(consistency == "low"), high = sum(consistency == "high")), by = compound][order(-filled)][filled > 0])
cv <- rbindlist(cov)
fwrite(cv, file.path("sweeps", basename(dirname(rd)), "results", paste0(lab, "_coverage.csv")))
cat("\ncoverage, all standards (% own injections, detected / detected or filled above background):\n")
print(cv[, .(detected = round(mean(detected)), with_fill = round(mean(with_fill))), by = conc])
# injections that read far from their concentration
p <- rbindlist(pts)[own == TRUE & kind != "none"]
p[, rel := area / median(area[kind == "detected"], na.rm = TRUE), by = .(compound, conc)]
inj <- p[, .(standards = .N, median_rel = median(rel, na.rm = TRUE)), by = .(file, conc)]
cat("\ninjections whose main-ion areas read > 3x or < 1/3 of their concentration's median (median over standards):\n")
print(inj[median_rel > 3 | median_rel < 1/3][order(-median_rel)])
if (do_plot) {
  q <- rbindlist(pts)[kind != "none"]
  q[, conc := factor(conc, levels = c(paste0("C", 1:5), "other cocktail"))]
  q[, kind := factor(ifelse(!own, paste0(kind, " (other cocktail)"), kind))]
  cols <- c("detected" = "#1f6aa5", "filled, above background" = "#1baf7a", "filled, at or below background" = "#eb6834",
            "detected (other cocktail)" = "grey35", "filled, above background (other cocktail)" = "grey70", "filled, at or below background (other cocktail)" = "grey70")
  g <- ggplot(q, aes(conc, area, colour = kind)) +
    geom_hline(data = unique(q[, .(compound, bg)]), aes(yintercept = pmax(bg, 1)), linetype = "22", colour = "grey40", linewidth = 0.3) +
    geom_point(position = position_jitter(width = 0.2, height = 0, seed = 1), size = 0.7, alpha = 0.8) +
    scale_y_log10() + scale_colour_manual(values = cols, name = NULL) + facet_wrap(~ gsub("_", " ", compound), ncol = 4, scales = "free_y") +
    labs(x = NULL, y = "Area on the main-ion row", title = paste0(lab, ": main-ion values by concentration, and in the other cocktail"),
         subtitle = "Dashed: the row's background (95th percentile of its values in the other cocktail)") +
    theme_minimal(base_size = 8) + theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank())
  ggsave(file.path("sweeps", basename(dirname(rd)), "results", paste0(lab, "_gapfill.png")), g, width = 11, height = 12, dpi = 120, bg = "white")
}
