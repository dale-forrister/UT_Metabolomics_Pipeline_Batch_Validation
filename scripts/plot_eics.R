#!/usr/bin/env Rscript
################################################################################
# plot_eics.R
# Raw EICs at each standard's main-ion m/z (chromatogram builder tolerance), the RT groups
# found in them (scripts/eic_groups.R), and how one mzmine run resolved them.
#
# Writes to --out_dir:
#   eics.png               all standards: one trace per own-cocktail injection (scaled to
#                          its max), dashed lines = the standard (black) and the different
#                          compounds at its m/z (orange)
#   <run>_eic_samples.pdf  one page per standard: 6 injections (C1 and C5; first, middle and
#                          last in run order) with absolute intensity, mzmine's DETECTED
#                          peaks as shaded RT ranges, and the EIC apexes marked by what the
#                          resolver did (found / merged / not detected)
#   <run>_eic_samples.png  the same for the standards with a different compound within
#                          0.5 min, two injections each (for the README)
#
# Usage (from the project root; needs eic_groups.R output and the run scored by
# score_mzmine_sweeps.R, which writes <run>_resolver_apexes.csv):
#   Rscript scripts/plot_eics.R --run_dir=mzmine_out/sweeps/r3a_res_top_edge/r3a_res_top_edge_rste2p5 \
#       --results_dir=sweeps/r3a_res_top_edge/results
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

opt <- list(
  run_dir     = "",
  results_dir = "",
  groups_dir  = "config/eic_groups",
  out_dir     = "config/eic_groups",
  near        = "0.5"     # README figure: standards with a different compound within this many min
)
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if (length(kv) != 3 || !kv[2] %in% names(opt)) stop("Unknown argument: ", a)
  opt[[kv[2]]] <- kv[3]
}
lab <- if (nzchar(opt$run_dir)) basename(normalizePath(opt$run_dir)) else ""

eic <- readRDS(file.path(opt$groups_dir, "eic_cache.rds"))
eic[, smooth := { s <- as.numeric(stats::filter(int, rep(1 / 5, 5), sides = 2)); fifelse(is.na(s), int, s) }, by = .(compound, sample)]
eic[, rel := if (max(smooth) > 0) smooth / max(smooth) else 0, by = .(compound, sample)]
grp <- fread(file.path(opt$groups_dir, "eic_groups.csv"))[kind %in% c("standard", "different compound")]
apx <- fread(file.path(opt$groups_dir, "eic_apexes.csv"))
conc_of <- unique(apx[, .(sample, conc, run_order)])
eic <- conc_of[eic, on = "sample"]

kind_cols <- c(standard = "#1a1a19", `different compound` = "#eb6834")
conc_cols <- c(C1 = "#0d366b", C2 = "#1c5cab", C3 = "#2a78d6", C4 = "#5598e7", C5 = "#86b6ef")
# panel title: behaviour group and peaks per injection (standards_summary.csv); panels
# sorted by group, then RT
sm <- fread(file.path(opt$groups_dir, "standards_summary.csv"))
grp_order <- c("single peak", "single peak, drifts", "neighbour", "neighbour, drifts",
               "close neighbour", "close neighbour, drifts", "too few injections")
title_of <- sm[, .(compound, panel = sprintf("%s %s  |  %s\npeaks per injection: 1 = %d%%, 2 = %d%%, 3+ = %d%%",
                                             gsub("_", " ", compound), adduct, toupper(group), pct_1_peak, pct_2_peaks, pct_3plus_peaks),
                   g_rank = match(group, grp_order), standard_rt)]
ord <- title_of[order(g_rank, standard_rt), panel]

# ---- overview: all injections ----------------------------------------------------
d <- title_of[eic, on = "compound", nomatch = NULL][, panel := factor(panel, ord)]
g <- title_of[grp, on = "compound"][, panel := factor(panel, ord)]
nbr <- fread(file.path(opt$groups_dir, "standards_neighbours.csv"))
g <- rbind(g[kind == "standard", .(compound, panel, kind, median_rt, lbl = "standard")],
           title_of[nbr, on = "compound"][, .(compound, panel, kind = ifelse(within_near, "different compound", "far"),
                                              median_rt = neighbour_rt, lbl = sprintf("%+.2f\n%d%%", offset, pct_injections))])
g[, panel := factor(panel, ord)]
d[, rel := pmax(rel, 1e-3)]                              # log scale: floor at 0.1% of the injection's max
p <- ggplot(d, aes(rt, rel)) +
  geom_line(aes(group = sample, colour = conc), linewidth = 0.25, alpha = 0.4) +
  scale_colour_manual(values = c(conc_cols, `different compound` = "#9a3d12", far = "#d9925f"), breaks = names(conc_cols),
                      name = "concentration") +
  geom_vline(data = g[kind == "different compound"], aes(xintercept = median_rt), colour = kind_cols[["different compound"]], linewidth = 0.6, linetype = "22") +
  geom_vline(data = g[kind == "standard"], aes(xintercept = median_rt), colour = kind_cols[["standard"]], linewidth = 0.6, linetype = "22") +
  geom_vline(data = g[kind == "far"], aes(xintercept = median_rt), colour = "#f2b48f", linewidth = 0.5, linetype = "22") +
  geom_text(data = g[kind %in% c("different compound", "far")], aes(x = median_rt, y = 1.6, label = lbl,
            colour = kind), size = 2.3, lineheight = 0.85, vjust = 0, show.legend = FALSE) +
  scale_y_log10(limits = c(1e-3, 4), breaks = c(0.001, 0.01, 0.1, 1), labels = c("0.1%", "1%", "10%", "100%")) +
  facet_wrap(~ panel, scales = "free_x", ncol = 3) +
  labs(x = "RT (min)", y = "intensity, % of the injection's max (log scale)",
       title = "Raw EICs at each standard's main-ion m/z (max of 15 ppm / 0.003 Da), own-cocktail injections; sorted by group",
       subtitle = paste0("One line per injection. Black dashed = the standard's peak. Orange dashed = a different compound at the same m/z (dark: within ",
                         opt$near, " min, the ones scored; light: further away). Label = its RT minus the standard's in the same injection, and % of injections with both.")) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "top", strip.text = element_text(hjust = 0, face = "bold", size = 7.5))
ggsave(file.path(opt$out_dir, "eics.png"), p, width = 15, height = 19, dpi = 110, bg = "white")
message("overview -> ", file.path(opt$out_dir, "eics.png"))
if (!nzchar(lab)) quit(save = "no")

# ---- per injection: mzmine's peaks and the resolver status of each apex ------------
ra <- fread(file.path(opt$results_dir, paste0(lab, "_resolver_apexes.csv")))
truth <- fread("config/standards_truth_table.csv")[main_adduct == TRUE, .(compound, theoretical_mz)]
samples <- unique(eic$sample)
hdr <- names(fread(file.path(opt$run_dir, paste0(lab, "_full_feature_table.csv")), nrows = 0))
samples <- samples[paste0("datafile:", samples, ":rt") %in% hdr]
ft <- fread(file.path(opt$run_dir, paste0(lab, "_full_feature_table.csv")), select = c("id", "mz",
            unlist(lapply(samples, function(s) paste0("datafile:", s, c(":rt", ":rt_range:min", ":rt_range:max", ":feature_state"))))))
peaks_of <- function(cpd, smp) {
  tm <- truth[compound == cpd, theoretical_mz]; r <- ft[abs(mz - tm) <= max(tm * 15e-6, 0.003)]
  if (!nrow(r)) return(NULL)
  x <- data.table(id = r$id, rt = r[[paste0("datafile:", smp, ":rt")]], lo = r[[paste0("datafile:", smp, ":rt_range:min")]],
                  hi = r[[paste0("datafile:", smp, ":rt_range:max")]], st = r[[paste0("datafile:", smp, ":feature_state")]])
  x[st == "DETECTED" & !is.na(lo)]
}
pick <- function(cpd) {                                    # C1 and C5: first, middle, last in run order
  s <- conc_of[sample %in% eic[compound == cpd, unique(sample)] & sample %in% samples & conc %in% c("C1", "C5")][order(run_order)]
  s[, .SD[unique(round(quantile(seq_len(.N), c(0, 0.5, 1), type = 1)))], by = conc]$sample
}
stat_cols <- c(found = "#1baf7a", merged = "#e8a020", `not detected` = "#d03b3b")
one_page <- function(cpd, smp) {
  e <- eic[compound == cpd & sample %in% smp]
  pk <- rbindlist(lapply(smp, function(s) { x <- peaks_of(cpd, s); if (!is.null(x) && nrow(x)) x[, sample := s] }))
  a <- ra[compound == cpd & sample %in% smp]
  a <- e[, .(sample, rt, smooth)][a, on = .(sample, rt = apex_rt), roll = "nearest"]
  lab_s <- conc_of[sample %in% smp, .(sample, strip = sprintf("%s (%s, run #%d)", sub("\\.mzML$", "", sample), conc, run_order))]
  e <- lab_s[e, on = "sample"]; a <- lab_s[a, on = "sample"]; if (nrow(pk)) pk <- lab_s[pk, on = "sample"]
  ggplot(e, aes(rt, smooth)) +
    { if (nrow(pk)) geom_rect(data = pk, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
                              fill = "#2a78d6", alpha = 0.12, colour = "#2a78d6", linewidth = 0.2) } +
    geom_line(linewidth = 0.4, colour = "#1a1a19") +
    geom_point(data = a, aes(colour = status, shape = kind), size = 2.4) +
    scale_colour_manual(values = stat_cols, drop = FALSE, name = "resolver") +
    scale_shape_manual(values = c(standard = 16, `different compound` = 17), name = "EIC apex") +
    facet_wrap(~ strip, ncol = 3, scales = "free_y") +
    labs(x = "RT (min)", y = "intensity (smoothed)",
         title = sprintf("%s: %s", lab, sub("\n.*", "", title_of[compound == cpd, panel])),
         subtitle = "Blue bands = mzmine's detected peaks (RT range) at this m/z. Points = apexes in the raw EIC: found = own mzmine peak, merged = inside another apex's peak, not detected = no peak.") +
    theme_minimal(base_size = 9) +
    theme(panel.grid.minor = element_blank(), legend.position = "top", strip.text = element_text(hjust = 0, size = 7.5))
}
pdf(file.path(opt$out_dir, paste0(lab, "_eic_samples.pdf")), width = 11, height = 6.5)
for (cpd in title_of[match(ord, panel), compound]) { s <- pick(cpd); if (length(s)) print(one_page(cpd, s)) }
invisible(dev.off())

# README figure: standards with a different compound within --near min, C1 + C5 middle injection
near <- unique(grp[kind == "different compound" & abs(median_offset) <= as.numeric(opt$near), compound])
plots <- lapply(near, function(cpd) {
  s <- pick(cpd); s <- s[c(2, min(5, length(s)))]
  one_page(cpd, s) + facet_wrap(~ strip, ncol = 2, scales = "free_y") +
    labs(title = sub("\n.*", "", title_of[compound == cpd, panel]), subtitle = NULL) + theme(legend.position = if (cpd == near[1]) "top" else "none")
})
if (length(plots)) {
  n <- length(plots); png(file.path(opt$out_dir, paste0(lab, "_eic_samples.png")), width = 13, height = 2.6 * ceiling(n / 2), units = "in", res = 100)
  grid::grid.newpage(); lay <- grid::grid.layout(ceiling(n / 2), 2); grid::pushViewport(grid::viewport(layout = lay))
  for (k in seq_len(n)) print(plots[[k]], vp = grid::viewport(layout.pos.row = (k - 1) %/% 2 + 1, layout.pos.col = (k - 1) %% 2 + 1))
  invisible(dev.off())
}
message(sprintf("per-injection pages -> %s", file.path(opt$out_dir, paste0(lab, "_eic_samples.pdf"))))
