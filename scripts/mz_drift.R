#!/usr/bin/env Rscript
# mz_drift.R
# How much the m/z of the 21 main ions moves between injections (what the Join aligner's m/z
# tolerance has to absorb), from docs/chrom_builder/main_ion_ppm.csv (scripts/chrom_builder_ppm.R:
# picked peaks of the noise-50 run of Sweep 2). Diagnostic, not a score.
#   left:  each injection's calibration offset = median mass error of the main ions in it, by
#          injection number, coloured by concentration
#   right: each standard's m/z deviation from its own median across injections, as measured and
#          after subtracting the injection's offset
# Writes docs/alignment/mz_drift.png and prints the numbers used in README section 9.
suppressMessages({library(data.table); library(ggplot2)})
d <- fread("docs/chrom_builder/main_ion_ppm.csv")[type == "main ion"]
d[, inj := as.integer(sub("^S[12]_C[1-5]_I([0-9]+).*$", "\\1", file))]
d[, cocktail := substr(file, 1, 2)]
o <- d[, .(offset = median(err_ppm), n = .N), by = .(file, inj, conc, cocktail)]
d[o, on = "file", offset := i.offset]
d[, dev := err_ppm - median(err_ppm), by = compound]
d[, dev_corr := (err_ppm - offset) - median(err_ppm - offset), by = compound]
q <- function(v) round(quantile(abs(v), .95), 1)
cat("per-standard deviation from own median, 95% within: median over standards", median(d[, q(dev), by = compound]$V1),
    "ppm; max", max(d[, q(dev), by = compound]$V1), "\n")
cat("after removing the injection offset: median", median(d[, q(dev_corr), by = compound]$V1), "ppm; max", max(d[, q(dev_corr), by = compound]$V1), "\n")
cat("injection offsets: median", round(median(o$offset), 1), "| 5-95%", round(quantile(o$offset, c(.05, .95)), 1), "| range", round(range(o$offset), 1), "\n")
print(o[, .(injections = .N, median_offset = round(median(offset), 1), min = round(min(offset), 1), max = round(max(offset), 1)), by = .(block = ifelse(inj %in% 19:21, "I19-I21", "other injections"))])
print(o[order(offset)][1:6, .(file, offset = round(offset, 1))])
lev <- d[, .(m = median(err_ppm)), by = compound][order(m), compound]
long <- rbind(d[, .(compound, v = dev, what = "As measured")], d[, .(compound, v = dev_corr, what = "After subtracting each injection's offset")])
long[, what := factor(what, levels = c("As measured", "After subtracting each injection's offset"))]
long[, compound := factor(gsub("_", " ", compound), levels = gsub("_", " ", lev))]
cc <- c(C1 = "#0b3d6b", C2 = "#1f6aa5", C3 = "#4b93cf", C4 = "#86b9e3", C5 = "#bfdaf2")
p1 <- ggplot(o, aes(inj, offset, colour = conc, shape = cocktail)) +
  annotate("rect", xmin = 18.5, xmax = 21.5, ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_point(size = 1.8, position = position_jitter(width = 0.15, height = 0, seed = 1)) +
  scale_colour_manual(values = cc, name = "Concentration") + scale_shape_manual(values = c(S1 = 16, S2 = 17), name = "Cocktail") +
  labs(x = "Injection number (I..)", y = "Calibration offset of the injection (ppm)",
       title = "Each injection's offset", subtitle = "median mass error of the main ions in that injection; grey = I19–I21") +
  theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))
p2 <- ggplot(long, aes(v, compound)) +
  geom_vline(xintercept = c(-5, 5), colour = "grey55", linetype = "22", linewidth = 0.3) +
  geom_vline(xintercept = c(-10, 10), colour = "grey55", linetype = "22", linewidth = 0.3) +
  geom_boxplot(outlier.size = 0.4, width = 0.6, linewidth = 0.3, fill = "#86b9e3") +
  facet_wrap(~ what) +
  labs(x = "m/z deviation from the standard's own median across injections (ppm); dashed = ±5 and ±10 ppm", y = NULL,
       title = "Each standard's m/z drift between injections") +
  theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
                                       plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))
png("docs/alignment/mz_drift.png", width = 1500, height = 650, res = 120)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2, widths = grid::unit(c(0.38, 0.62), "npc"))))
print(p1, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1)); print(p2, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
invisible(dev.off())
