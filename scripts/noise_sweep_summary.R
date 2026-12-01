#!/usr/bin/env Rscript
################################################################################
# noise_sweep_summary.R
# Tables and figures for the MS1 noise-factor section of the README, from one or more sweeps
# that vary ms1_noise_factor on the same template. Needs, per sweep, results/summary.csv,
# results/<run>_std_values.csv (score_gapfill_dups.R), results/ion_coverage.csv (ion_coverage.R)
# and results/grouping_summary.csv (score_grouping.R).
#
# All recoveries come from ion_coverage.R (one rule for main ions and adducts).
# Writes docs/noise_sweep/: noise_summary.csv, noise_ions.csv, noise_ions_by_ion.csv, noise_kept.csv,
# noise_main_by_conc.csv and three figures:
#   noise_kept.png        standards kept per concentration vs noise factor, detected vs + gap filling
#   noise_ions.png        expected ions found, by ion type, vs noise factor
#   noise_dose.png        main-ion area vs concentration per standard at three noise factors,
#                         coloured by detected / gap-filled above background / gap-filled at background
# Usage: Rscript scripts/noise_sweep_summary.R sweeps/<sweep> [sweeps/<sweep2> ...]
################################################################################
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
sds <- commandArgs(TRUE); OUT <- "docs/noise_sweep"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) rbindlist(lapply(sds, function(s) { p <- file.path(s, "results", f); if (file.exists(p)) fread(p) }), fill = TRUE)
man <- rbindlist(lapply(sds, function(s) fread(file.path(s, "manifest.csv"))[, sweep := s]))
nf_of <- setNames(man$ms1_noise_factor, man$label)

## ---- standard table ----
sm <- rd("summary.csv"); gr <- rd("grouping_summary.csv")
sm <- merge(sm, gr, by = "label", all.x = TRUE)
## ---- the dose-response values (main ion, per injection) ----
sv <- rbindlist(lapply(man$label, function(l) {
  p <- file.path(man$sweep[man$label == l], "results", paste0(l, "_std_values.csv"))
  fread(p)[cocktail == "own"][, label := l] }))
sv[, nf := nf_of[label]]
sv[, cls := fcase(state %in% "DETECTED", "Detected", state %in% "ESTIMATED" & area > noise, "Gap-filled, above background",
                  state %in% "ESTIMATED", "Gap-filled, at background", default = "No value")]
## ---- recovery of every expected ion (ion_coverage.R): one rule for main ions and adducts ----
ic <- rd("ion_coverage.csv")
ic <- ic[, .(n_raw = sum(n_raw), det = sum(det), val = sum(val)), by = .(nf = noise_factor, compound, ion, family, conc)]
rec <- function(x, n) ifelse(n > 0, 100 * x / n, NA_real_)
# per standard x concentration (main ion): kept when >= 50% of the injections with the ion in the raw data.
# A standard is scored at a concentration only when the raw data have its main ion in >= MIN_RAW
# injections there (otherwise there is too little to find, e.g. gallic acid in 2 of 20 C5 injections).
MIN_RAW <- 5
mc <- ic[family == "Main ion", .(compound, nf, conc, n_raw, r_det = rec(det, n_raw), r_val = rec(val, n_raw))]
fwrite(mc, file.path(OUT, "noise_main_by_conc.csv"))
kept <- mc[n_raw >= MIN_RAW, .(n_std = .N, detected = sum(r_det >= 50), with_gapfill = sum(r_val >= 50)), by = .(nf, conc)]
fwrite(kept, file.path(OUT, "noise_kept.csv"))
# per ion, all concentrations together
ii <- ic[, .(n_raw = sum(n_raw), det = sum(det), val = sum(val)), by = .(nf, compound, ion, family)]
ii[, `:=`(r_det = rec(det, n_raw), r_val = rec(val, n_raw))]
fwrite(ii, file.path(OUT, "noise_ions_by_ion.csv"))
fam <- ii[, .(n = .N, found_det = sum(r_det >= 50, na.rm = TRUE), found_val = sum(r_val >= 50, na.rm = TRUE)), by = .(noise_factor = nf, family)]
fwrite(fam, file.path(OUT, "noise_ions.csv"))
mi <- ii[family == "Main ion", .(main_rec_det = round(mean(r_det), 1), main_rec_val = round(mean(r_val), 1),
                                 std_found_det = sum(r_det >= 50), std_found_val = sum(r_val >= 50)), by = nf]
nonmain <- ii[family != "Main ion", .(ions_found_det = sum(r_det >= 50, na.rm = TRUE), ions_found_val = sum(r_val >= 50, na.rm = TRUE), n_ions = .N), by = nf]

## ---- one row per run ----
c1 <- kept[conc == "C1", .(nf, c1_n = n_std, c1_det = detected, c1_val = with_gapfill)]
c5 <- kept[conc == "C5", .(nf, c5_n = n_std, c5_det = detected, c5_val = with_gapfill)]
tab <- sm[, .(nf = ms1_noise_factor, features = n_features, minutes = batch_minutes,
              wrong_cocktail = main_other_cocktail_pct, links_in_group = grp_links_corr, links_possible = grp_links_possible)]
tab <- Reduce(function(a, b) merge(a, b, by = "nf"), list(tab, mi, c1, c5, nonmain))
fwrite(tab[order(nf)], file.path(OUT, "noise_summary.csv")); print(tab[order(nf)])
cat("\nIon types found (detected / with gap filling), of n:\n")
print(dcast(fam[, .(noise_factor, family, x = sprintf("%d / %d of %d", found_det, found_val, n))], family ~ noise_factor, value.var = "x"))
cat("\nStandards kept per concentration (detected / with gap filling, of standards with the main ion in >= 5 raw injections there)\n")
print(dcast(kept[, .(nf, conc, x = sprintf("%d / %d of %d", detected, with_gapfill, n_std))], nf ~ conc, value.var = "x"))

## ---- figures ----
col <- c("Detected only" = "#2a5d9f", "Detected or gap-filled above background" = "#d9822b")
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "top", legend.title = element_blank())
k <- melt(kept, id.vars = c("nf", "conc", "n_std"), measure.vars = c("detected", "with_gapfill"))
k[, variable := factor(variable, c("detected", "with_gapfill"), names(col))]
lab <- unique(kept[, .(conc, n_std)])[, l := sprintf("%s%s: %d scored", conc, fcase(conc == "C1", " (highest)", conc == "C5", " (lowest)", default = ""), n_std)]
k[, conc := factor(conc, lab$conc, lab$l)]
p <- ggplot(k, aes(nf, value, colour = variable)) + geom_vline(xintercept = c(25, 100), linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 0.7) + geom_point(size = 2) + facet_wrap(~conc, nrow = 1) +
  scale_x_log10(breaks = c(25, 50, 100, 200, 400, 800, 1600)) + scale_y_continuous(limits = c(0, 21), breaks = seq(0, 21, 3)) +
  scale_colour_manual(values = col) + labs(x = "MS1 noise factor (log scale; dashed = 25 and 100)", y = "Standards kept (of 21)",
  title = "Standards kept: main ion has a value in >= 50% of the injections where the raw data have it") + th + theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
ggsave(file.path(OUT, "noise_kept.png"), p, width = 11, height = 3.8, dpi = 150, bg = "white")

f <- melt(fam, id.vars = c("noise_factor", "family", "n"), measure.vars = c("found_det", "found_val"))
f[, variable := factor(variable, c("found_det", "found_val"), names(col))]
fo <- c("Main ion", "[M+H]+ (when not the main ion)", "[M+Na]+", "[M+NH4]+, [M+K]+, [M-H+2Na]+",
        "Multimers ([2M+H]+, [2M+Na]+, ...)", "Losses ([M-H2O+H]+, ...)", "Other ([M-e]+, 2+ ions, Fe, Ca)")
nn <- unique(f[, .(family, n)])[match(fo, family)]
f[, family := factor(sprintf("%s (n = %d)", family, n), sprintf("%s (n = %d)", nn$family, nn$n))]
p <- ggplot(f, aes(noise_factor, 100 * value / n, colour = variable)) + geom_vline(xintercept = c(25, 100), linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 0.7) + geom_point(size = 2) + facet_wrap(~family, nrow = 2) +
  scale_x_log10(breaks = c(25, 100, 400, 1600)) + scale_y_continuous(limits = c(0, 100)) + scale_colour_manual(values = col) +
  labs(x = "MS1 noise factor (log scale)", y = "% of these ions found", title = "Expected ions found (recovery >= 50% of the injections where the raw data have the ion)") + th
ggsave(file.path(OUT, "noise_ions.png"), p, width = 11, height = 6, dpi = 150, bg = "white")

dc <- c("Detected" = "#2a5d9f", "Gap-filled, above background" = "#d9822b", "Gap-filled, at background" = "#b0b0b0")
d <- sv[nf %in% c(25, 100, 400) & cls != "No value"]
d[, nf := factor(paste("noise factor", nf), paste("noise factor", c(25, 100, 400)))]
d[, cls := factor(cls, names(dc))]
miss <- sv[nf %in% c(25, 100, 400), .(missing = sum(cls == "No value")), by = .(nf, compound)]
p <- ggplot(d, aes(conc, area, colour = cls)) + geom_jitter(width = 0.2, height = 0, size = 0.7, alpha = 0.8) +
  facet_grid(compound ~ nf, scales = "free_y") + scale_y_log10() + scale_colour_manual(values = dc, drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(x = "Concentration (C1 highest -> C5 lowest)", y = "Main-ion area (log)", title = "Dose response of each standard's main ion: detected vs gap-filled") +
  th + theme(strip.text.y = element_text(angle = 0, hjust = 0, size = 8), axis.text.y = element_text(size = 6))
ggsave(file.path(OUT, "noise_dose_all.png"), p, width = 9, height = 24, dpi = 130, bg = "white", limitsize = FALSE)
# six examples for the README: two unaffected, three that need gap filling, one lost
ex <- c("Piperine", "Formononetin", "Methionine", "Raffinose", "L_Tryptophan", "Gallic_acid")
p <- p %+% d[compound %in% ex][, compound := factor(compound, ex)] + theme(axis.text.y = element_text(size = 7))
ggsave(file.path(OUT, "noise_dose.png"), p, width = 9, height = 9, dpi = 140, bg = "white")
cat("figures ->", OUT, "\n")
