#!/usr/bin/env Rscript
################################################################################
# plot_compare_runs.R
# Two runs side by side, only for the standards whose score differs between them, so the
# difference a setting makes is visible. One row per standard: left = run A (e.g. the
# default), right = run B (e.g. the recommended value), same EICs and drift-corrected average
# as plot_eic_features.R, zoomed to the standard's expected features.
#
# Reads per run (written by run_sweep.py / plot_eic_features.R): <run>_eic_features.csv
# (mzmine feature boxes) and <run>_truth.csv (scores), from sweeps/<sweep>/results/.
#
# Panel title: run, then the standard's score in that run: main ion recovery, adducts found,
# secondary peaks found, merged, misplaced, main ion % on one row, mzmine rows at the m/z.
#
# Usage (from the project root):
#   Rscript scripts/plot_compare_runs.R --a=sweeps/v2_r4_join_rt_tol/results/v2_r4_join_rt_tol_rt0p5_default \
#     --b=sweeps/v2_r4_join_rt_tol/results/v2_r4_join_rt_tol_rt0p3 --a_name="default 0.5" --b_name="0.3" \
#     --out=sweeps/v2_r4_join_rt_tol/results/compare_rt0p5_vs_rt0p3.png
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

opt <- list(a = "", b = "", a_name = "A", b_name = "B", out = "",
            groups_dir = "config/eic_groups", truth_list = "config/expected_features.csv",
            zoom = "0.4")           # min shown either side of the standard's expected features
for (x in commandArgs(trailingOnly = TRUE)) {
  kv <- regmatches(x, regexec("^--([^=]+)=(.*)$", x))[[1]]
  if (length(kv) != 3 || !kv[2] %in% names(opt)) stop("Unknown argument: ", x)
  opt[[kv[2]]] <- kv[3]
}
if (!nzchar(opt$a) || !nzchar(opt$b) || !nzchar(opt$out)) stop("--a, --b and --out are required")

tl <- fread(opt$truth_list)[as.logical(keep) == TRUE]
fm <- tl[feature_type %in% c("main ion", "secondary peak")]

# ---- per-standard score of a run, as text --------------------------------------------
score <- function(prefix) {
  tr <- fread(paste0(prefix, "_truth.csv")); bx <- fread(paste0(prefix, "_eic_features.csv"))
  nb <- bx[, .(rows = .N), by = compound]
  s <- tr[feature_type != "unexpected", .(
    main = recovery[feature_type == "main ion"][1],
    ions = sprintf("%d/%d", sum(recovery[feature_type %in% c("[M+H]+", "adduct")] >= 50), sum(feature_type %in% c("[M+H]+", "adduct"))),
    sec = sprintf("%d/%d", sum(recovery[feature_type == "secondary peak"] >= 50), sum(feature_type == "secondary peak")),
    merged = sum(merged_n, na.rm = TRUE), misplaced = sum(misplaced_n, na.rm = TRUE),
    one_row = one_row_pct[feature_type == "main ion"][1]), by = compound]
  s <- nb[s, on = "compound"][is.na(rows), rows := 0L]
  s[, txt := sprintf("main ion %s%% (%s%% on one row) | adducts %s | secondary %s | merged %d | misplaced %d | mzmine rows %d",
                     main, one_row, ions, sec, merged, misplaced, rows)]
  list(s = s, boxes = bx)
}
A <- score(opt$a); B <- score(opt$b)
cmp <- merge(A$s[, .(compound, ta = txt)], B$s[, .(compound, tb = txt)], by = "compound")
changed <- cmp[ta != tb, compound]
if (!length(changed)) stop("No standard scores differently between the two runs")
std_rt <- tl[feature_type == "main ion", .(compound, std_rt = rt)]
changed <- std_rt[compound %in% changed][order(std_rt), compound]

# ---- EICs and drift-corrected average (as plot_eic_features.R) -------------------------
eic <- readRDS(file.path(opt$groups_dir, "eic_cache.rds"))[compound %in% changed]
eic[, smooth := { s <- as.numeric(stats::filter(int, rep(1 / 5, 5), sides = 2)); fifelse(is.na(s), int, s) }, by = .(compound, sample)]
eic[, rel := if (max(smooth) > 0) smooth / max(smooth) else 0, by = .(compound, sample)]
zoom <- fm[compound %in% changed, .(lo = min(rt) - as.numeric(opt$zoom), hi = max(rt) + as.numeric(opt$zoom)), by = compound]
eic <- zoom[eic, on = "compound"][rt >= lo & rt <= hi]
ref <- unique(fread(file.path(opt$groups_dir, "eic_apexes.csv"))[kind == "standard", .(compound, sample, ref_rt = apex_rt)],
              by = c("compound", "sample"))
ref[, shift := median(ref_rt) - ref_rt, by = compound]
avg <- rbindlist(lapply(split(ref[eic, on = .(compound, sample), nomatch = NULL], by = "compound"), function(x) {
  grid <- seq(min(x$rt), max(x$rt), by = 0.005)
  m <- sapply(split(x, x$sample), function(t) approx(t$rt + t$shift[1], t$rel, xout = grid)$y)
  data.table(compound = x$compound[1], rt = grid, rel = rowMeans(m, na.rm = TRUE), n = rowSums(!is.na(m)))
}))[n >= 5]

# ---- panels: standard x run, A left, B right -------------------------------------------
panel_of <- function(cpd, run) {
  t <- if (run == "A") cmp[compound == cpd, ta] else cmp[compound == cpd, tb]
  sprintf("%s  -  %s\n%s", gsub("_", " ", cpd), if (run == "A") opt$a_name else opt$b_name, t)
}
lv <- unlist(lapply(changed, function(cpd) c(panel_of(cpd, "A"), panel_of(cpd, "B"))))
both <- function(d) rbindlist(lapply(c("A", "B"), function(r) copy(d)[, run := r]))
d <- both(eic[, .(compound, sample, rt, rel)]); av <- both(avg)
mk <- both(fm[compound %in% changed, .(compound, rt, what = fifelse(feature_type == "main ion", "standard", "secondary peak"))])
bx <- rbind(A$boxes[, run := "A"], B$boxes[, run := "B"])[compound %in% changed]
bx <- zoom[bx, on = "compound"][rt_end >= lo & rt_start <= hi]
bx <- bx[order(compound, run, row_rt)][, slot := seq_len(.N), by = .(compound, run)]
fills <- c("#2a78d6", "#eb6834", "#1baf7a", "#8a5cc2", "#e8a020", "#d03b3b")
bx[, `:=`(fill = fills[(slot - 1) %% length(fills) + 1], ylab = 1.05 + 0.13 * ((slot - 1) %% 3),
          lbl = sprintf("F%s\n%d%%", feature_id, pct_detected))]
for (x in list(d, av, mk, bx)) x[, panel := factor(mapply(panel_of, compound, run), levels = lv)]

p <- ggplot(d, aes(rt, rel)) +
  geom_rect(data = bx, aes(xmin = rt_start, xmax = rt_end, ymin = 0, ymax = 1.02, fill = I(fill)), inherit.aes = FALSE, alpha = 0.2) +
  geom_line(aes(group = sample), colour = "#3d3c38", linewidth = 0.2, alpha = 0.25) +
  geom_line(data = av, colour = "#0d366b", linewidth = 0.8) +
  geom_vline(data = mk, aes(xintercept = rt, colour = I(ifelse(what == "standard", "#1a1a19", "#eb6834"))), linewidth = 0.5, linetype = "22") +
  geom_text(data = bx, aes(x = (rt_start + rt_end) / 2, y = ylab, label = lbl, colour = I(fill)), size = 2.3, lineheight = 0.8,
            vjust = 0, fontface = "bold") +
  scale_y_sqrt(limits = c(0, 1.45), breaks = c(0, 0.01, 0.1, 0.25, 0.5, 1), labels = c("0", "1%", "10%", "25%", "50%", "100%")) +
  facet_wrap(~ panel, ncol = 2, scales = "free_x") +
  labs(x = "RT (min)", y = "intensity, % of the injection's max (square-root scale)",
       title = sprintf("%s (left) vs %s (right): only the %d standards whose score differs", opt$a_name, opt$b_name, length(changed)),
       subtitle = paste("Grey = raw EIC per injection; dark blue = drift-corrected average. Boxes = mzmine feature rows at the main-ion m/z",
                        "(median peak start to end; label = feature id, % of injections detected).\nDashed: black = the standard,",
                        "orange = expected secondary peak. Panel title = that standard's score in that run.")) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(hjust = 0, face = "bold", size = 7.5))
ggsave(opt$out, p, width = 14, height = 1.2 + 2.6 * length(changed), dpi = 110, bg = "white", limitsize = FALSE)
message(sprintf("%d standards differ -> %s", length(changed), opt$out))
