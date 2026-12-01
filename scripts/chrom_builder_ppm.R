# chrom_builder_ppm.R
# Diagnostic numbers for README section 7 (chromatogram builder), from the noise-50 run of Sweep 2
# (= the Sweep 3 default). Not a score: describes the data the builder works on.
#   1. mass error and scan-to-scan m/z spread of the standards' ions  -> docs/chrom_builder/main_ion_ppm.csv/.png
#   2. points per peak, peak heights, closest co-eluting expected ions (printed)
# Usage: Rscript scripts/chrom_builder_ppm.R
Sys.setenv(S = "docs/chrom_builder")
dir.create("docs/chrom_builder", showWarnings = FALSE)
suppressMessages(library(data.table))
f <- Sys.glob("mzmine_out/sweeps/sweep2_ms1_noise/sweep2_ms1_noise_ms1nf50/*full_feature_table.csv")
ft <- fread(f, colClasses = "character")
tl <- fread("config/expected_features.csv")[keep == TRUE & feature_type != "secondary peak"]
files <- unique(sub("^datafile:(.*):feature_state$", "\\1", grep(":feature_state$", names(ft), value = TRUE)))
mz <- as.numeric(ft$mz); rt <- as.numeric(ft$rt)
out <- list()
for (i in seq_len(nrow(tl))) {
  x <- tl[i]; cand <- which(abs(mz - x$mz) / x$mz * 1e6 < 10 & abs(rt - x$rt) < 0.3)
  if (!length(cand)) next
  own <- files[grepl(paste0("^", x$cocktail, "_"), files)]
  for (fl in own) {
    st <- ft[[paste0("datafile:", fl, ":feature_state")]][cand]
    j <- cand[st == "DETECTED"]; if (!length(j)) next
    j <- j[1]
    m  <- as.numeric(ft[[paste0("datafile:", fl, ":mz")]][j])
    lo <- as.numeric(ft[[paste0("datafile:", fl, ":mz_range:min")]][j]); hi <- as.numeric(ft[[paste0("datafile:", fl, ":mz_range:max")]][j])
    out[[length(out)+1]] <- data.table(compound = x$compound, type = x$feature_type, ion = x$ion, file = fl,
      conc = sub("^S[12]_(C\\d).*", "\\1", fl), mz_theo = x$mz,
      err_ppm = (m - x$mz) / x$mz * 1e6, width_ppm = (hi - lo) / x$mz * 1e6,
      lo_ppm = (lo - x$mz) / x$mz * 1e6, hi_ppm = (hi - x$mz) / x$mz * 1e6)
  }
}
d <- rbindlist(out)
fwrite(d, file.path(Sys.getenv("S"), "main_ion_ppm.csv"))
q <- function(v) sprintf("median %.1f, 95%% %.1f, max %.1f", median(v), quantile(v, .95), max(v))
cat("ion-injections:", nrow(d), "\n")
cat("Mass error of the feature m/z vs theoretical (ppm): median", sprintf("%.2f", median(d$err_ppm)),
    "| |error| ", q(abs(d$err_ppm)), "\n")
cat("Spread of m/z across the scans of a peak (max - min, ppm):", q(d$width_ppm), "\n")
cat("Furthest scan from theoretical (ppm):", q(pmax(abs(d$lo_ppm), abs(d$hi_ppm))), "\n")
cat("\nBy concentration (spread, ppm):\n"); print(d[, .(n = .N, err_median = round(median(err_ppm),2), spread_median = round(median(width_ppm),1), spread_95 = round(quantile(width_ppm,.95),1)), by = conc][order(conc)])
cat("\nBy mass (spread in ppm and in Da):\n"); d[, bin := cut(mz_theo, c(0,200,300,400,1000))]
print(d[, .(n=.N, spread_ppm_median = round(median(width_ppm),1), spread_ppm_95 = round(quantile(width_ppm,.95),1), spread_mDa_95 = round(quantile(width_ppm*mz_theo/1e3,.95),2)), by = bin][order(bin)])
cat("\nWidest 8:\n"); print(d[order(-width_ppm)][1:8, .(compound, ion, file, err_ppm = round(err_ppm,1), width_ppm = round(width_ppm,1))])

suppressMessages({library(data.table); library(ggplot2)})
d <- fread(file.path(Sys.getenv("S"), "main_ion_ppm.csv"))[type == "main ion"]
d[, label := sprintf("%s %s  (m/z %.1f)", gsub("_", " ", compound), ion, mz_theo)]
lev <- d[, .(mz = mz_theo[1]), by = label][order(-mz)]$label
d[, label := factor(label, levels = lev)]
long <- rbind(d[, .(label, conc, ppm = err_ppm, what = "Mass error: feature m/z vs theoretical (ppm)")],
              d[, .(label, conc, ppm = width_ppm, what = "Spread of m/z across the scans of one peak (ppm)")])
long[, what := factor(what, levels = unique(what))]
ref <- data.table(what = factor(levels(long$what)[2], levels = levels(long$what)), x = c(5, 10, 15))
zero <- data.table(what = factor(levels(long$what)[1], levels = levels(long$what)), x = 0)
conc_cols <- c(C1 = "#0b3d6b", C2 = "#1f6aa5", C3 = "#4b93cf", C4 = "#86b9e3", C5 = "#bfdaf2")
p <- ggplot(long, aes(ppm, label)) +
  geom_vline(data = zero, aes(xintercept = x), colour = "grey55", linewidth = 0.4) +
  geom_vline(data = ref, aes(xintercept = x), colour = "grey55", linewidth = 0.4, linetype = "22") +
  geom_point(aes(colour = conc), position = position_jitter(height = 0.18, width = 0, seed = 1), size = 0.9, alpha = 0.8) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey15", width = 0.6, linewidth = 0.35) +
  facet_wrap(~what, scales = "free_x") +
  scale_colour_manual(values = conc_cols, name = "Concentration") +
  labs(x = NULL, y = NULL,
       title = "Mass error and scan-to-scan m/z spread of the 21 main ions",
       subtitle = "Picked peaks in own-cocktail injections, MS1 noise factor 50. Dashed lines: 5, 10 and 15 ppm tolerances tested in Sweep 3.") +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "top", strip.text = element_text(face = "bold", hjust = 0),
        plot.title = element_text(face = "bold"), plot.title.position = "plot")
ggsave("docs/chrom_builder/main_ion_ppm.png", p, width = 10, height = 6.5, dpi = 150, bg = "white")
s <- d[, .(n = .N, err_med = median(err_ppm), err_lo = min(err_ppm), err_hi = max(err_ppm),
           spr_med = median(width_ppm), spr_95 = quantile(width_ppm, .95), spr_max = max(width_ppm), mz = mz_theo[1]), by = .(compound, ion)][order(-spr_max)]
print(s[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 1) else v)])
cat("\nall main ions: n", nrow(d), "| error median", round(median(d$err_ppm),2), "range", round(range(d$err_ppm),1),
    "| |err|95", round(quantile(abs(d$err_ppm),.95),1), "| spread median", round(median(d$width_ppm),1), "95%", round(quantile(d$width_ppm,.95),1),
    "| >5 ppm:", sum(d$width_ppm > 5), "| >10:", sum(d$width_ppm > 10), "\n")

suppressMessages(library(data.table))
SCAN <- 0.736/60  # min per MS1 scan
f <- Sys.glob("mzmine_out/sweeps/sweep2_ms1_noise/sweep2_ms1_noise_ms1nf50/*full_feature_table.csv")
ft <- fread(f, colClasses = "character")
tl <- fread("config/expected_features.csv")[keep == TRUE]
files <- unique(sub("^datafile:(.*):feature_state$", "\\1", grep(":feature_state$", names(ft), value = TRUE)))
mz <- as.numeric(ft$mz); rt <- as.numeric(ft$rt)
g <- function(fl, col, j) as.numeric(ft[[paste0("datafile:", fl, ":", col)]][j])
out <- list()
mi <- tl[feature_type == "main ion"]
for (i in seq_len(nrow(mi))) {
  x <- mi[i]; cand <- which(abs(mz - x$mz)/x$mz*1e6 < 10 & abs(rt - x$rt) < 0.3); if (!length(cand)) next
  for (fl in files[startsWith(files, x$cocktail)]) {
    j <- cand[ft[[paste0("datafile:", fl, ":feature_state")]][cand] == "DETECTED"]; if (!length(j)) next; j <- j[1]
    out[[length(out)+1]] <- data.table(compound = x$compound, mz = x$mz, file = fl, conc = substr(fl, 4, 5),
      height = g(fl,"height",j), width_scans = (g(fl,"rt_range:max",j) - g(fl,"rt_range:min",j))/SCAN,
      fwhm_scans = g(fl,"fwhm",j)/SCAN)
  }
}
d <- rbindlist(out)
cat("== Points per peak (main ions, picked peaks) ==\n")
print(d[, .(n=.N, width_scans_min=round(min(width_scans)), width_scans_p5=round(quantile(width_scans,.05)), width_scans_median=round(median(width_scans)),
            fwhm_scans_p5=round(quantile(fwhm_scans,.05,na.rm=T),1), fwhm_scans_median=round(median(fwhm_scans,na.rm=T),1)), by=conc][order(conc)])
cat("peaks narrower than 8 scans:", d[width_scans < 8, .N], " narrower than 6:", d[width_scans < 6, .N], "\n")
print(d[order(width_scans)][1:6, .(compound, file, width_scans=round(width_scans,1), height=signif(height,2))])
cat("\n== Heights of main-ion peaks ==\n")
print(d[, .(n=.N, min=signif(min(height),2), p5=signif(quantile(height,.05),2), median=signif(median(height),2),
            below_1e5=sum(height < 1e5), below_7.5e4=sum(height<7.5e4)), by=conc][order(conc)])
print(d[height < 1e5, .N, by=compound][order(-N)])
# all features: lowest picked heights in the table
H <- unlist(lapply(files, function(fl) { s <- ft[[paste0("datafile:", fl, ":feature_state")]] == "DETECTED"; g(fl,"height",which(s)) }))
cat("\nall picked peaks in the table:", length(H), " min height", signif(min(H),3), " 1st pct", signif(quantile(H,.01),3),
    " share below 1e5:", round(mean(H < 1e5)*100,1), "%\n")
cat("\n== Closest expected ions of different m/z that co-elute (truth list, same cocktail, RT within 0.2 min) ==\n")
p <- tl[, .(compound, cocktail, ion, mz, rt)]
pp <- p[p, on = .(cocktail), allow.cartesian = TRUE, nomatch = 0][compound != i.compound | ion != i.ion]
pp <- pp[abs(rt - i.rt) < 0.2 & mz < i.mz, .(cocktail, a = paste(compound, ion), b = paste(i.compound, i.ion), mz_a = mz, ppm = (i.mz - mz)/mz*1e6, mDa = (i.mz-mz)*1e3)]
print(pp[order(ppm)][1:6, .(cocktail, a, b, mz_a = round(mz_a,4), ppm = round(ppm,1), mDa = round(mDa,1))])
