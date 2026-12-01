#!/usr/bin/env Rscript
################################################################################
# plot_expected_features.R
# The truth list (config/expected_features.csv) drawn on the raw EICs, for validating it.
#
# Per standard panel: one grey line per own-cocktail injection at the main-ion m/z (max of
# 15 ppm / 0.003 Da), % of the injection's max on a square-root scale; dark blue = their
# average after aligning each injection on its own standard peak (drift removed), so humps in
# it are peaks that occur in the same injections as the standard. Marked from the CSV:
#   black    the standard (main ion)
#   orange   a secondary peak with keep = TRUE (scored); label = RT, offset, % of injections
#   grey     a secondary peak with keep = FALSE (not scored)
# Panel title: main ion, and the adducts / [M+H]+ kept (other m/z, not drawn).
# Re-run after editing keep in the CSV.
#
# Usage (from the project root): Rscript scripts/plot_expected_features.R
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

opt <- list(expected = "config/expected_features.csv", groups_dir = "config/eic_groups",
            out = "config/eic_groups/expected_features_eics.png")
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if (length(kv) != 3 || !kv[2] %in% names(opt)) stop("Unknown argument: ", a)
  opt[[kv[2]]] <- kv[3]
}

ef <- fread(opt$expected)
ef[, keep := as.logical(keep)]
eic <- readRDS(file.path(opt$groups_dir, "eic_cache.rds"))
eic[, smooth := { s <- as.numeric(stats::filter(int, rep(1 / 5, 5), sides = 2)); fifelse(is.na(s), int, s) }, by = .(compound, sample)]
eic[, rel := if (max(smooth) > 0) smooth / max(smooth) else 0, by = .(compound, sample)]

# panel titles, ordered by RT
main <- ef[feature_type == "main ion"]
other_ions <- ef[feature_type %in% c("[M+H]+", "adduct"), .(
  ions = paste0(sum(keep), " of ", .N, " kept: ", paste(ion[keep], collapse = ", "))), by = compound]
main <- other_ions[main, on = "compound"][is.na(ions), ions := "none"]
main[, n_sec := ef[feature_type == "secondary peak" & keep == TRUE, .N, by = compound][main, on = "compound", N]]
main[is.na(n_sec), n_sec := 0L]
main[, panel := sprintf("%s  |  main ion %s %.4f, %.2f min, %d%% of injections  |  %d secondary peak%s\nother ions (%s)",
                        gsub("_", " ", compound), ion, mz, rt, pct_injections, n_sec, if (n_sec == 1) "" else "s",
                        ions), by = compound]
main[, panel := gsub("(.{150}[^,]*),", "\\1,\n", panel)]          # wrap very long adduct lists
ord <- main[order(rt), panel]
d <- main[, .(compound, panel)][eic, on = "compound", nomatch = NULL][, panel := factor(panel, ord)]

# drift-corrected average: each injection shifted so its own standard peak (eic_apexes.csv)
# sits at the standard's median RT, then the scaled traces averaged on a common RT grid.
# A peak at a fixed distance from the standard in the same injection stays sharp; peaks that
# only move between injections (drift) smear out.
ref <- unique(fread(file.path(opt$groups_dir, "eic_apexes.csv"))[kind == "standard", .(compound, sample, ref_rt = apex_rt)],
              by = c("compound", "sample"))
ref[, shift := median(ref_rt) - ref_rt, by = compound]
avg <- rbindlist(lapply(split(ref[d, on = .(compound, sample), nomatch = NULL], by = "compound"), function(x) {
  grid <- seq(min(x$rt), max(x$rt), by = 0.005)
  m <- sapply(split(x, x$sample), function(t) approx(t$rt + t$shift[1], t$rel, xout = grid)$y)
  data.table(compound = x$compound[1], rt = grid, rel = rowMeans(m, na.rm = TRUE), n = rowSums(!is.na(m)))
}))
avg <- main[, .(compound, panel)][avg[n >= 5], on = "compound", nomatch = NULL][, panel := factor(panel, ord)]

mk <- main[, .(compound, panel)][ef[feature_type %in% c("main ion", "secondary peak")], on = "compound"]
mk[, what := fifelse(feature_type == "main ion", "standard", fifelse(keep, "secondary peak (keep)", "secondary peak (not kept)"))]
mk[, lbl := fifelse(feature_type == "main ion", sprintf("%.2f\nstandard", rt),
             sprintf("%.2f\n%+.2f, %d%%%s", rt, offset, pct_injections,
                     fifelse(nzchar(note), paste0("\n", sub(":.*", "", sub("is standard ", "= ", gsub("_", " ", note)))), "")))]
mk[, panel := factor(panel, ord)]
mk <- mk[order(panel, rt)][, slot := seq_len(.N), by = panel]
mk[, ylab := 1.05 + 0.16 * ((slot - 1) %% 2)]                        # alternate label heights
cols <- c(standard = "#1a1a19", `secondary peak (keep)` = "#eb6834", `secondary peak (not kept)` = "#b5b3ad")

p <- ggplot(d, aes(rt, rel)) +
  geom_line(aes(group = sample), colour = "#3d3c38", linewidth = 0.2, alpha = 0.25) +
  geom_line(data = avg, colour = "#0d366b", linewidth = 0.8) +
  geom_vline(data = mk, aes(xintercept = rt, colour = what, linetype = what), linewidth = 0.6) +
  geom_text(data = mk, aes(x = rt, y = ylab, label = lbl, colour = what), size = 2.1, lineheight = 0.8, vjust = 0,
            show.legend = FALSE) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_linetype_manual(values = c(standard = "solid", `secondary peak (keep)` = "solid", `secondary peak (not kept)` = "22"),
                        name = NULL) +
  scale_y_sqrt(limits = c(0, 1.6), breaks = c(0, 0.01, 0.1, 0.25, 0.5, 1), labels = c("0", "1%", "10%", "25%", "50%", "100%")) +
  facet_wrap(~ panel, scales = "free_x", ncol = 2) +
  labs(x = "RT (min)", y = "intensity, % of the injection's max (square-root scale)",
       title = "Truth list (config/expected_features.csv) on the raw EICs at each standard's main-ion m/z",
       subtitle = paste("Grey lines = one per own-cocktail injection. Dark blue = their average after shifting each injection so its own standard peak is",
                        "at the same RT (drift removed): a hump in the blue line = a peak in the SAME injections as the standard; spread in grey without a blue hump = drift.",
                        "\nBlack = the standard. Orange = secondary peak to detect as a separate feature (keep = TRUE); light grey dashed = not kept.",
                        "Label = RT, offset from the standard in the same injection, % of injections.")) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "top", strip.text = element_text(hjust = 0, face = "bold", size = 7))
ggsave(opt$out, p, width = 14, height = 30, dpi = 100, bg = "white", limitsize = FALSE)
message("-> ", opt$out)
