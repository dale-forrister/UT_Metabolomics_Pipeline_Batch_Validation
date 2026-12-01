#!/usr/bin/env Rscript
################################################################################
# plot_eic_features.R
# Raw EICs at each standard's main-ion m/z (chromatogram builder tolerance, max of
# 15 ppm / 0.003 Da) with the feature rows mzmine produced at that m/z drawn as boxes.
# Shows how many features mzmine made where, next to how many peaks the raw EIC has.
#
# Per standard panel:
#   lines  one per own-cocktail injection, % of that injection's max, square-root scale
#          (--yscale=log for a log scale down to 0.1%)
#   boxes  one per mzmine feature row at the m/z (same tolerance as the
#          EIC) and inside the zoom, DETECTED in >= --min_pct of own injections. Box = the
#          median per-injection peak start / end. Label = feature id, % of own injections
#          where mzmine DETECTED it, and the annotation if any.
#   title  standard, what the truth list expects, and how this run scored (score_sweep.R outputs
#          <run>_standards.csv, _grouping.csv, _clusters.csv): main ion annotated by peak picking /
#          found incl. gap filling (% of own injections), expected ions with a feature and in the
#          main ion's compound group, duplicate features and merged clusters
#   labels feature id, % detected, annotation, and its mzmine compound group (G<id>; "-" = none)
#
# Writes <out_dir>/<run>_eic_features.png
#
# Usage (from the project root; needs scripts/eic_groups.R output):
#   Rscript scripts/plot_eic_features.R --run_dir=mzmine_out/sweeps/r5_alignment/r5_alignment_join0p5
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

opt <- list(
  run_dir    = "",
  groups_dir = "config/eic_groups",
  out_dir    = "",        # default: the sweep's results folder (sweeps/<sweep>/results)
  results_dir = "",       # where score_sweep.R wrote <run>_standards.csv etc. (default: out_dir)
  truth      = "config/standards_truth_table.csv",
  truth_list = "config/expected_features.csv",
  min_pct    = "5",       # show a feature row if DETECTED in >= this % of own injections
  yscale     = "sqrt"     # sqrt (small peaks visible, noise stays flat) or log (down to 0.1%)
)
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if (length(kv) != 3 || !kv[2] %in% names(opt)) stop("Unknown argument: ", a)
  opt[[kv[2]]] <- kv[3]
}
if (!nzchar(opt$run_dir)) stop("--run_dir is required")
lab <- basename(normalizePath(opt$run_dir))
if (!nzchar(opt$out_dir)) opt$out_dir <- file.path("sweeps", basename(dirname(normalizePath(opt$run_dir))), "results")
if (!nzchar(opt$results_dir)) opt$results_dir <- opt$out_dir
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

eic <- readRDS(file.path(opt$groups_dir, "eic_cache.rds"))
eic[, smooth := { s <- as.numeric(stats::filter(int, rep(1 / 5, 5), sides = 2)); fifelse(is.na(s), int, s) }, by = .(compound, sample)]
eic[, rel := if (max(smooth) > 0) smooth / max(smooth) else 0, by = .(compound, sample)]
is_log <- opt$yscale == "log"
if (is_log) eic[, rel := pmax(rel, 1e-3)]
tl <- fread(opt$truth_list)[as.logical(keep) == TRUE]
tl_main <- tl[feature_type == "main ion"]
truth <- fread(opt$truth)[main_adduct == TRUE, .(compound, cocktail, theoretical_mz)]
md <- fread(file.path(opt$run_dir, paste0(lab, "_metadata.csv")))[Cocktail %in% c("S1", "S2")]
eic <- md[, .(sample = filename, conc = Concentration)][eic, on = "sample"]

# ---- feature rows per standard ------------------------------------------------------
hdr <- names(fread(file.path(opt$run_dir, paste0(lab, "_full_feature_table.csv")), nrows = 0))
md <- md[paste0("datafile:", filename, ":rt") %in% hdr]
ann_col <- "preferred_annotation:compound_name"
ft <- fread(file.path(opt$run_dir, paste0(lab, "_full_feature_table.csv")), select = c("id", "mz", "rt", intersect(ann_col, hdr),
            unlist(lapply(md$filename, function(s) paste0("datafile:", s, c(":rt_range:min", ":rt_range:max", ":feature_state"))))))
boxes <- rbindlist(lapply(seq_len(nrow(truth)), function(i) {
  t <- truth[i]; own <- md[Cocktail == t$cocktail, filename]
  win <- range(eic[compound == t$compound, rt]); if (!all(is.finite(win))) return(NULL)
  r <- ft[abs(mz - t$theoretical_mz) <= max(t$theoretical_mz * 15e-6, 0.003) & rt >= win[1] & rt <= win[2]]
  if (!nrow(r)) return(NULL)
  rbindlist(lapply(seq_len(nrow(r)), function(k) {
    det <- unlist(r[k, paste0("datafile:", own, ":feature_state"), with = FALSE]) == "DETECTED"; det[is.na(det)] <- FALSE
    if (100 * mean(det) < as.numeric(opt$min_pct)) return(NULL)
    lo <- unlist(r[k, paste0("datafile:", own, ":rt_range:min"), with = FALSE])[det]
    hi <- unlist(r[k, paste0("datafile:", own, ":rt_range:max"), with = FALSE])[det]
    an <- if (ann_col %in% names(r)) r[[ann_col]][k] else ""
    data.table(compound = t$compound, id = r$id[k], row_rt = r$rt[k], lo = median(lo), hi = median(hi),
               pct = round(100 * mean(det)), annotation = ifelse(is.na(an), "", an))
  }))
}))
boxes <- boxes[order(compound, row_rt)]
cf <- file.path(opt$run_dir, paste0(lab, "_compounds.csv"))
grp <- if (file.exists(cf)) fread(cf, select = c("compound_id", "compound_members_json"))[, {
  m <- jsonlite::fromJSON(gsub('""', '"', compound_members_json))$members; .(id = as.integer(m$id)) }, by = compound_id] else
  data.table(compound_id = integer(), id = integer())
boxes[, group := grp[match(as.integer(boxes$id), grp$id), compound_id]]
boxes[, slot := seq_len(.N), by = compound]                     # stagger labels, alternate fills
boxes[, lbl := sprintf("F%s %s\n%d%%%s", id, ifelse(is.na(group), "-", paste0("G", group)), pct,
                       ifelse(nzchar(annotation), paste0("\n", gsub("_", " ", annotation)), ""))]
fwrite(boxes[, .(compound, feature_id = id, compound_group = group, row_rt, rt_start = lo, rt_end = hi, pct_detected = pct, annotation)],
       file.path(opt$out_dir, paste0(lab, "_eic_features.csv")))

# ---- plot --------------------------------------------------------------------------
# panel title: the truth list (what to expect) and how this run scored on it (<run>_truth.csv)
rf <- function(x) file.path(opt$results_dir, paste0(lab, "_", x, ".csv"))
tr <- if (file.exists(rf("standards"))) list(std = fread(rf("standards")), grp = fread(rf("grouping")), cl = fread(rf("clusters"))) else NULL
nf <- boxes[, .(n_feat = .N), by = compound]
sm <- nf[tl_main[, .(compound, adduct = ion, standard_rt = rt)], on = "compound"][is.na(n_feat), n_feat := 0L]
sm[, n_sec := tl[feature_type == "secondary peak", .N, by = compound][sm, on = "compound", N]][is.na(n_sec), n_sec := 0L]
score_txt <- function(cpd) {
  if (is.null(tr)) return("not scored (run score_sweep.R first)")
  s <- tr$std[compound == cpd]; g <- tr$grp[compound == cpd]
  cl <- tr$cl[vapply(strsplit(compounds, ";"), function(x) cpd %in% x, TRUE)]
  sprintf("main ion: annotated, peak picking %.0f%% | found %.0f%%  |  ions: feature %d/%d, in main group %d/%d  |  duplicates %d, merged %d",
          s$main_annot_peak_all, 100 - s$main_missing_all, sum(g$has_feature), nrow(g), sum(g$in_main_group), nrow(g),
          sum(cl$duplicates), sum(cl$merged))
}
sm[, panel := sprintf("%s %s  |  expected: 1 standard + %d secondary peak%s
this run: %s | mzmine rows: %d",
                      gsub("_", " ", compound), adduct, n_sec, ifelse(n_sec == 1, "", "s"),
                      vapply(compound, score_txt, ""), n_feat)]
ord <- sm[order(standard_rt), panel]
d <- sm[, .(compound, panel)][eic, on = "compound", nomatch = NULL][, panel := factor(panel, ord)]
b <- sm[, .(compound, panel)][boxes, on = "compound", nomatch = NULL][, panel := factor(panel, ord)]
mk <- sm[, .(compound, panel)][tl[feature_type %in% c("main ion", "secondary peak")], on = "compound", nomatch = NULL]
mk[, what := ifelse(feature_type == "main ion", "standard", "secondary peak")]
mk[, panel := factor(panel, ord)]

# drift-corrected average (as in plot_expected_features.R): each injection shifted so its own
# standard peak (eic_apexes.csv) sits at the standard's median RT, then averaged
ref <- unique(fread(file.path(opt$groups_dir, "eic_apexes.csv"))[kind == "standard", .(compound, sample, ref_rt = apex_rt)],
              by = c("compound", "sample"))
ref[, shift := median(ref_rt) - ref_rt, by = compound]
avg <- rbindlist(lapply(split(ref[d, on = .(compound, sample), nomatch = NULL], by = "compound"), function(x) {
  grid <- seq(min(x$rt), max(x$rt), by = 0.005)
  m <- sapply(split(x, x$sample), function(t) approx(t$rt + t$shift[1], t$rel, xout = grid)$y)
  data.table(compound = x$compound[1], rt = grid, rel = rowMeans(m, na.rm = TRUE), n = rowSums(!is.na(m)))
}))
avg <- sm[, .(compound, panel)][avg[n >= 5], on = "compound", nomatch = NULL][, panel := factor(panel, ord)]
if (is_log) avg[, rel := pmax(rel, 1e-3)]
fills <- c("#2a78d6", "#eb6834", "#1baf7a", "#8a5cc2", "#e8a020", "#d03b3b")
b[, fill := fills[(slot - 1) %% length(fills) + 1]]
b[, ylab := if (is_log) 10^(0.75 - 0.42 * ((slot - 1) %% 3)) else 1.05 + 0.13 * ((slot - 1) %% 3)]   # staggered label heights above the traces
y_min <- if (is_log) 1e-3 else 0

p <- ggplot(d, aes(rt, rel)) +
  geom_rect(data = b, aes(xmin = lo, xmax = hi, ymin = y_min, ymax = if (is_log) 1.15 else 1.02, fill = I(fill)), inherit.aes = FALSE, alpha = 0.18) +
  geom_line(aes(group = sample), colour = "#3d3c38", linewidth = 0.2, alpha = 0.25) +
  geom_line(data = avg, colour = "#0d366b", linewidth = 0.8) +
  geom_vline(data = mk, aes(xintercept = rt, colour = I(ifelse(what == "standard", "#1a1a19", "#eb6834"))),
             linewidth = 0.5, linetype = "22") +
  geom_text(data = b, aes(x = (lo + hi) / 2, y = ylab, label = lbl, colour = I(fill)), size = 2.1, lineheight = 0.8,
            vjust = 0, fontface = "bold") +
  { if (is_log) scale_y_log10(limits = c(1e-3, 30), breaks = c(0.001, 0.01, 0.1, 1), labels = c("0.1%", "1%", "10%", "100%"))
    else scale_y_sqrt(limits = c(0, 1.45), breaks = c(0, 0.01, 0.1, 0.25, 0.5, 1), labels = c("0", "1%", "10%", "25%", "50%", "100%")) } +
  facet_wrap(~ panel, scales = "free_x", ncol = 2) +
  labs(x = "RT (min)", y = sprintf("intensity, %% of the injection's max (%s scale)", if (is_log) "log" else "square-root"),
       title = sprintf("%s: raw EICs at each standard's main-ion m/z, the truth list, and the feature rows mzmine made", lab),
       subtitle = sprintf(paste0("Grey lines = one per own-cocktail injection (m/z tolerance max of 15 ppm / 0.003 Da, as mzmine's chromatogram builder); ",
                                 "dark blue = their average after shifting each injection so its own standard peak is at the same RT (drift removed).\n",
                                 "Boxes = mzmine feature rows at this m/z (median peak start to end), detected in >= %s%% of injections. ",
                                 "Label = feature id, compound group (G..; boxes with the same G are grouped together), %% of injections detected, annotation.\n",
                                 "Dashed: black = the standard, orange = expected secondary peak (truth list). ",
                                 "Title: score_sweep.R, %% of the standard's own-cocktail injections; ions = the truth list's expected ions of this standard."), opt$min_pct)) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(hjust = 0, face = "bold", size = 7))
ggsave(file.path(opt$out_dir, paste0(lab, "_eic_features.png")), p, width = 14, height = 30, dpi = 100, bg = "white", limitsize = FALSE)
message(sprintf("%d feature boxes on %d standards -> %s", nrow(boxes), uniqueN(boxes$compound),
                file.path(opt$out_dir, paste0(lab, "_eic_features.png"))))
