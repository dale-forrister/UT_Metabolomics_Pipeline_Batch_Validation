#!/usr/bin/env Rscript
################################################################################
# plot_rt_shift.R
# RT of every standard across the whole run (all own-cocktail injections), from
# one mzmine run. Per sample: the DETECTED peak of the standard's main adduct
# within mzrt_ppm of its theoretical m/z and closest to its expected cocktail RT
# (within +/- win min; same check as the scorer's mzrt_* columns). Annotation is
# not used.
#
# Writes to --out_dir:
#   <label>_rt_shift.csv          one row per standard x sample (RT, deviation from the standard's median)
#   <label>_rt_shift_summary.csv  one row per standard (n, median, min, max, range, SD, 95% |dev|)
#   <label>_rt_shift.png          one panel per standard: RT deviation vs run date, by concentration
#
# Usage (from the project root):
#   Rscript scripts/plot_rt_shift.R --run_dir=mzmine_out/sweeps/r4_rtcorr/r4_rtcorr_off \
#       --out_dir=sweeps/r4_rtcorr/results
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

opt <- list(
  run_dir     = "",                                   # mzmine output folder of one run
  label       = "",                                   # run label (default: folder name)
  out_dir     = "",
  truth_table = "config/standards_truth_table.csv",
  rt_ref      = "libraries/UT_Austin_in_house_V2_cocktailRT_20261031_rt_patch.csv",
  mzrt_ppm    = "10",
  win         = "0.5",                                # +/- min around the expected RT (shrunk for same-m/z isomers)
  align_tol   = "0.5"                                 # Join aligner RT tolerance, drawn as a reference band
)
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if (length(kv) != 3 || !kv[2] %in% names(opt)) stop("Unknown argument: ", a)
  opt[[kv[2]]] <- kv[3]
}
if (!nzchar(opt$run_dir) || !nzchar(opt$out_dir)) stop("--run_dir and --out_dir are required")
lab <- if (nzchar(opt$label)) opt$label else basename(normalizePath(opt$run_dir))
ppm <- as.numeric(opt$mzrt_ppm); win <- as.numeric(opt$win); align_tol <- as.numeric(opt$align_tol)
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- inputs ------------------------------------------------------------------
f  <- function(suffix) file.path(opt$run_dir, paste0(lab, suffix))
md <- fread(f("_metadata.csv"))[Cocktail %in% c("S1", "S2")]
md[, date := as.Date(substr(run_date, 1, 10))]
hdr <- names(fread(f("_full_feature_table.csv"), nrows = 0))
md <- md[paste0("datafile:", filename, ":rt") %in% hdr]
ft <- fread(f("_full_feature_table.csv"),
            select = c("id", "mz", unlist(lapply(md$filename, function(s) paste0("datafile:", s, c(":rt", ":feature_state"))))))
exp_rt <- fread(opt$rt_ref)[, .(exp_rt = median(new_rt, na.rm = TRUE)), by = compound]
truth  <- fread(opt$truth_table)
ions   <- exp_rt[truth[main_adduct == TRUE, .(compound, cocktail, adduct, theoretical_mz)], on = "compound"]

# ---- per standard x sample: RT of the detected peak ---------------------------
long <- rbindlist(lapply(seq_len(nrow(ions)), function(i) {
  t <- ions[i]; s <- md[Cocktail == t$cocktail]
  if (!is.finite(t$exp_rt)) return(NULL)
  # same-m/z standards of the same cocktail (isomers): window = half their RT distance
  iso <- exp_rt[compound %in% truth[cocktail == t$cocktail & compound != t$compound &
                                    abs(theoretical_mz - t$theoretical_mz) / t$theoretical_mz * 1e6 <= ppm, compound], exp_rt]
  w <- min(c(win, abs(iso - t$exp_rt) / 2))
  cand <- ft[abs(mz - t$theoretical_mz) / t$theoretical_mz * 1e6 <= ppm]
  if (!nrow(cand)) return(NULL)
  rt <- as.matrix(cand[, paste0("datafile:", s$filename, ":rt"), with = FALSE])
  ok <- as.matrix(cand[, paste0("datafile:", s$filename, ":feature_state"), with = FALSE]) == "DETECTED" &
        abs(rt - t$exp_rt) <= w
  ok[is.na(ok)] <- FALSE
  dev <- abs(rt - t$exp_rt); dev[!ok] <- Inf
  hit <- colSums(ok) > 0
  if (!any(hit)) return(NULL)
  best <- apply(dev[, hit, drop = FALSE], 2, which.min)
  data.table(compound = t$compound, adduct = t$adduct, cocktail = t$cocktail, expected_rt = t$exp_rt, window = w,
             sample = s$filename[hit], date = s$date[hit], conc = s$Concentration[hit],
             rt = rt[cbind(best, which(hit))])
}))
long[, dev := rt - median(rt), by = compound]
fwrite(long, file.path(opt$out_dir, paste0(lab, "_rt_shift.csv")))

summ <- long[, .(adduct = adduct[1], cocktail = cocktail[1], n = .N,
                 median_rt = round(median(rt), 3), min_rt = round(min(rt), 3), max_rt = round(max(rt), 3),
                 range = round(max(rt) - min(rt), 3), sd = round(sd(rt), 3),
                 p95_abs_dev = round(quantile(abs(dev), 0.95), 3), max_abs_dev = round(max(abs(dev)), 3)),
             by = compound][order(median_rt)]
fwrite(summ, file.path(opt$out_dir, paste0(lab, "_rt_shift_summary.csv")))

# ---- plot ----------------------------------------------------------------------
# panels ordered by elution; concentration as an ordinal one-hue ramp (C1 darkest)
conc_cols <- c(C1 = "#0d366b", C2 = "#1c5cab", C3 = "#2a78d6", C4 = "#5598e7", C5 = "#86b6ef")
long[, panel := factor(sprintf("%s  (%.2f min)", gsub("_", " ", compound), median(rt)), levels = unique(
  sprintf("%s  (%.2f min)", gsub("_", " ", summ$compound), summ$median_rt))), by = compound]
long[, conc := factor(conc, levels = names(conc_cols))]
lim <- max(align_tol, max(abs(long$dev))) * 1.05
p <- ggplot(long, aes(date, dev)) +
  annotate("rect", xmin = as.Date(-Inf), xmax = as.Date(Inf), ymin = -align_tol, ymax = align_tol,
           fill = "#f0efec") +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_point(aes(colour = conc), size = 1.6, alpha = 0.85) +
  scale_colour_manual(values = conc_cols, drop = FALSE) +
  scale_y_continuous(limits = c(-lim, lim)) +
  scale_x_date(date_labels = "%b %y", date_breaks = "4 months") +
  facet_wrap(~ panel, ncol = 4) +
  labs(x = "acquisition date", y = "RT minus the standard's median RT (min)", colour = "concentration",
       title = paste0(lab, ": RT of each standard across the run (main adduct, detected peaks)"),
       subtitle = sprintf("Shaded band = Join aligner RT tolerance (+/- %.1f min). Panel title = median RT.", align_tol)) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        strip.text = element_text(hjust = 0, face = "bold"), legend.position = "top",
        axis.text.x = element_text(size = 7))
ggsave(file.path(opt$out_dir, paste0(lab, "_rt_shift.png")), p, width = 12, height = 13, dpi = 110, bg = "white")

message(sprintf("%d standards, %d peaks | |dev from median|: 95%% %.3f, 99%% %.3f, max %.3f min -> %s",
                uniqueN(long$compound), nrow(long), quantile(abs(long$dev), .95), quantile(abs(long$dev), .99),
                max(abs(long$dev)), opt$out_dir))
