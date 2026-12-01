#!/usr/bin/env Rscript
################################################################################
# plot_gapfill_snr.R
# Gap filling, signal vs background, per standard: the area on the standard's main-ion row in every
# injection of its own cocktail (by concentration C1-C5) and of the other cocktail (where the
# standard is absent, so any value there is background: carryover, contamination, other ions at
# that m/z, or noise). Dashed line = the row's background level (95th
# percentile of its values in the other cocktail). Filled values above it are real values
# rescued; at or below it they cannot be told apart from background.
#
# Reads results/<run>_std_values.csv (written by score_gapfill_dups.R).
# Usage: Rscript scripts/plot_gapfill_snr.R sweeps/<sweep>/results/<run>_std_values.csv <out.png>
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a <- commandArgs(TRUE)
d <- fread(a[1])
d[, kind := fcase(cocktail == "other" & state == "DETECTED", "other cocktail, detected",
                  cocktail == "other" & state == "ESTIMATED", "other cocktail, filled",
                  state == "DETECTED", "detected",
                  state == "ESTIMATED" & area > noise, "filled, above background (rescued)",
                  state == "ESTIMATED", "filled, at or below background",
                  default = "missing")]
d[, x := ifelse(cocktail == "other", "other\ncocktail", conc)]
d[, x := factor(x, levels = c(paste0("C", 1:5), "other\ncocktail"))]
std_rt <- fread("config/expected_features.csv")[feature_type == "main ion", .(compound, rt)]
lab <- d[cocktail == "own", .(resc = sum(kind == "filled, above background (rescued)"), nois = sum(kind == "filled, at or below background"),
                              miss = sum(kind == "missing")), by = compound]
lab <- std_rt[lab, on = "compound"][order(rt)]
lab[, panel := sprintf("%s\nrescued %d | filled at background %d | missing %d", gsub("_", " ", compound), resc, nois, miss)]
d <- lab[, .(compound, panel)][d, on = "compound"]; d[, panel := factor(panel, levels = lab$panel)]
nz <- unique(d[, .(panel, noise)])[noise > 0]
miss <- d[kind == "missing", .N, by = .(panel, x)]

cols <- c("detected" = "#2a78d6", "filled, above background (rescued)" = "#1baf7a",
          "filled, at or below background" = "#eb6834", "other cocktail, detected" = "#3d3c38",
          "other cocktail, filled" = "#c3c1bb")
p <- ggplot(d[kind != "missing" & area > 0], aes(x, area, colour = kind)) +
  geom_hline(data = nz, aes(yintercept = noise), linetype = "22", colour = "#3d3c38", linewidth = 0.4) +
  geom_jitter(width = 0.2, height = 0, size = 1.3, alpha = 0.8) +
  geom_text(data = miss, aes(x, 0, label = paste0("-", N)), inherit.aes = FALSE, vjust = 0, size = 2.3, colour = "#3d3c38") +
  scale_y_log10() + scale_colour_manual(values = cols, name = NULL) +
  facet_wrap(~ panel, ncol = 4, scales = "free_y") +
  labs(x = NULL, y = "area on the standard's main-ion row (log)",
       title = sprintf("Gap filling, signal vs background: %s", sub("_std_values.csv$", "", basename(a[1]))),
       subtitle = paste("Own cocktail by concentration (C1 highest, C5 lowest), and the other cocktail, where the standard is absent.",
                        "\nDashed line = background level (95th percentile of the row's values in the other cocktail).",
                        "\"-n\" at the bottom = injections with no value.")) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), strip.text = element_text(hjust = 0, face = "bold", size = 7.5)) +
  guides(colour = guide_legend(override.aes = list(size = 3)))
ggsave(a[2], p, width = 13, height = 14, dpi = 110, bg = "white")
message("-> ", a[2])
