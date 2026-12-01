#!/usr/bin/env Rscript
################################################################################
# eic_groups.R
# Ground truth for the resolver and alignment checks, from the RAW data (mzML), not from
# mzmine's peaks: which RT groups at each standard's main-ion m/z are separate compounds.
#
# Per standard (main adduct), in every sample of its own cocktail:
#   1. EIC: per MS1 scan, highest intensity within max(--ppm, --abs_mz) of the theoretical
#      m/z (the chromatogram builder's tolerance), expected RT +/- --rt_range min
#   2. peaks: xcms centWave on each injection's EIC (an established peak detector,
#      independent of mzmine), peak width --cw_peakwidth s, >= --min_height (the builder's
#      minimum height), not at the window edges
#   3. the standard's apex in each injection: the highest apex within --ref_win min of the
#      expected RT (shrunk for same-m/z standards). Every other apex in that injection gets
#      offset = its RT - the standard's RT, so drift cancels (both move together).
#   4. RT groups: Gaussian mixture (mclust, unequal variances, 1..--max_k groups, best BIC)
#      on the offsets. A group is a DIFFERENT COMPOUND when it is tight (MAD of offset
#      <= --max_mad min) and present in >= --min_pct % (and >= --min_co) of the injections
#      with a standard apex; one compound gives one apex per injection, so a consistent
#      second apex in the same injection is a second compound. Otherwise: scattered peaks.
#
# Writes to --out_dir (config/eic_groups):
#   eic_cache.rds        extracted EICs (delete to re-read the mzML files)
#   eic_apexes.csv       every apex: compound, sample, apex RT, height, group, kind
#   eic_groups.csv       one row per standard x group (group 0 = the standard)
#   standards_summary.csv  one row per standard: peaks per injection, neighbours, behaviour group
#   standards_neighbours.csv  one row per neighbour (different compound within the window; within_near flag)
#
# Usage (from the project root; --run_dir only supplies the sample metadata):
#   Rscript scripts/eic_groups.R --run_dir=mzmine_out/sweeps/r5_alignment/r5_alignment_join0p5
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(mclust)     # Mclust() calls its own helpers unqualified, so it must be attached
  library(mzR)
})

opt <- list(
  run_dir     = "",
  mzml_dir    = "data/mzML",
  out_dir     = "config/eic_groups",
  truth       = "config/standards_truth_table.csv",
  rt_ref      = "libraries/UT_Austin_in_house_V2_cocktailRT_20261031_rt_patch.csv",
  ppm         = "15",       # chromatogram builder m/z tolerance ...
  abs_mz      = "0.003",    # ... or this, whichever is larger
  rt_range    = "1",
  min_height  = "50000",    # chromatogram builder minimum absolute height
  apex_half_w = "0.05",
  cw_peakwidth = "4,20",    # centWave peak width range (s)
  cw_snthresh = "3",
  max_k       = "8",
  min_n       = "5",
  min_co      = "5",
  max_mad     = "0.1",      # a compound's group: MAD of its offset <= this (min)
  ref_win     = "0.5",      # the standard's apex: within this of the expected RT
  min_pct     = "10",       # a compound's group: in >= this % of injections with a standard apex
  near        = "0.5"       # summary: peaks / neighbours within this many min of the standard
)
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if (length(kv) != 3 || !kv[2] %in% names(opt)) stop("Unknown argument: ", a)
  opt[[kv[2]]] <- kv[3]
}
if (!nzchar(opt$run_dir)) stop("--run_dir is required")
num <- function(k) as.numeric(opt[[k]])
rt_range <- num("rt_range"); max_k <- num("max_k"); min_n <- num("min_n"); min_co <- num("min_co")
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)
mz_tol <- function(m) max(m * num("ppm") / 1e6, num("abs_mz"))

lab <- basename(normalizePath(opt$run_dir))
md <- fread(file.path(opt$run_dir, paste0(lab, "_metadata.csv")))[Cocktail %in% c("S1", "S2")]
md[, run_order := rank(as.POSIXct(sub("T", " ", run_date), tz = "UTC"), ties.method = "first")]
exp_rt <- fread(opt$rt_ref)[, .(exp_rt = median(new_rt, na.rm = TRUE)), by = compound]
ions <- exp_rt[fread(opt$truth)[main_adduct == TRUE, .(compound, cocktail, adduct, theoretical_mz)], on = "compound"][is.finite(exp_rt)]

# ---- 1. EICs ----------------------------------------------------------------------
cache <- file.path(opt$out_dir, "eic_cache.rds")
if (file.exists(cache)) eic <- readRDS(cache) else {
  eic <- rbindlist(lapply(seq_len(nrow(md)), function(i) {
    fn <- md$filename[i]; path <- file.path(opt$mzml_dir, fn)
    if (!file.exists(path)) path <- file.path(opt$mzml_dir, sub("\\.mzml$", ".mzML", fn, ignore.case = TRUE))
    ms <- openMSfile(path); on.exit(close(ms))
    h <- header(ms); ms1 <- which(h$msLevel == 1); rt <- h$retentionTime[ms1] / 60
    t <- ions[cocktail == md$Cocktail[i]]
    keep <- ms1[rt >= min(t$exp_rt) - rt_range & rt <= max(t$exp_rt) + rt_range]
    pk <- peaks(ms, keep); rtk <- h$retentionTime[keep] / 60
    rbindlist(lapply(seq_len(nrow(t)), function(j) {
      w <- abs(rtk - t$exp_rt[j]) <= rt_range; m <- t$theoretical_mz[j]; tol <- mz_tol(m)
      int <- vapply(pk[w], function(p) { s <- abs(p[, 1] - m) <= tol; if (any(s)) max(p[s, 2]) else 0 }, 0)
      data.table(compound = t$compound[j], sample = fn, rt = rtk[w], int = int)
    }))
  }))
  saveRDS(eic, cache)
}

# ---- 2. apexes --------------------------------------------------------------------
# centWave (xcms::peaksWithCentWave) on each injection's EIC; prefilter = 4 scans >= 1e4 (as
# the chromatogram builder's minimum consecutive scans / intensity). S/N threshold low on
# purpose: on zero-filled Orbitrap EICs centWave's S/N is not meaningful (noise ~ 1 for small
# peaks, the tails for large ones), so size is judged by --min_height and, in the truth list,
# by height relative to the standard.
pw <- as.numeric(strsplit(opt$cw_peakwidth, ",")[[1]])
find_apexes <- function(rt, y) {
  if (length(y) < 10 || max(y) < num("min_height")) return(NULL)
  pk <- suppressWarnings(xcms::peaksWithCentWave(y, rt * 60, peakwidth = pw, snthresh = num("cw_snthresh"),
                                                 prefilter = c(4, 1e4)))
  if (!nrow(pk)) return(NULL)
  a <- pk[, "rt"] / 60; hw <- num("apex_half_w")
  ok <- pk[, "maxo"] >= num("min_height") & a - min(rt) > hw & max(rt) - a > hw
  if (!any(ok)) return(NULL)
  data.table(apex_rt = a[ok], height = pk[ok, "maxo"], rt_start = pk[ok, "rtmin"] / 60, rt_end = pk[ok, "rtmax"] / 60)
}
apx <- eic[, find_apexes(rt, int), by = .(compound, sample)]
apx <- md[, .(sample = filename, run_order, conc = Concentration)][apx, on = "sample"]

# ---- 3. RT groups, relative to the standard's apex in the same injection ------------
# Reference = the highest apex within +/- --ref_win min of the expected RT (shrunk to half
# the RT distance to a same-m/z standard of the cocktail, i.e. isomers). Every other apex in
# that injection gets offset = its RT - the reference RT. Drift moves both, so it cancels;
# a separate compound is a tight group of offsets, and being in the same injection as the
# standard is built in. Offsets are clustered with mclust (1..max_k groups, best BIC).
fit_best <- function(x) {
  fits <- lapply(seq_len(min(max_k, length(x) %/% min_n)), function(k) {
    m <- tryCatch(Mclust(x, G = k, modelNames = if (k == 1) "X" else "V", verbose = FALSE), error = function(e) NULL)
    if (is.null(m) || any(tabulate(m$classification, k) < min_n)) return(NULL)
    list(k = k, mu = as.numeric(m$parameters$mean), cl = m$classification, bic = -m$bic)
  })
  fits <- Filter(Negate(is.null), fits); if (!length(fits)) return(NULL)
  f <- fits[[which.min(vapply(fits, `[[`, 0, "bic"))]]
  o <- order(f$mu); f$cl <- match(f$cl, o); f$mu <- f$mu[o]; f
}
apx[, `:=`(ref_rt = NA_real_, offset = NA_real_, group = NA_integer_, kind = "no standard apex")]
groups <- list()
for (i in seq_len(nrow(ions))) {
  t <- ions[i]; sel <- apx$compound == t$compound
  iso <- ions[cocktail == t$cocktail & compound != t$compound &
              abs(theoretical_mz - t$theoretical_mz) <= mz_tol(t$theoretical_mz), exp_rt]
  w <- min(c(num("ref_win"), abs(iso - t$exp_rt) / 2))
  ref <- apx[sel & abs(apex_rt - t$exp_rt) <= w, .SD[which.max(height)], by = sample]
  if (nrow(ref) < min_n) next
  apx[sel, ref_rt := ref$apex_rt[match(sample, ref$sample)]]
  apx[sel & !is.na(ref_rt), `:=`(offset = apex_rt - ref_rt, kind = "scattered peaks")]
  apx[sel & !is.na(ref_rt) & apex_rt == ref_rt, `:=`(group = 0L, kind = "standard")]
  g <- data.table(compound = t$compound, group = 0L, kind = "standard", median_rt = round(median(ref$apex_rt), 3),
                  mad_rt = round(mad(ref$apex_rt), 3), median_offset = 0, mad_offset = 0,
                  n_samples = nrow(ref), median_height = signif(median(ref$height), 3))
  oth <- which(sel & apx$kind == "scattered peaks")
  fit <- if (length(oth) >= min_n) fit_best(apx$offset[oth]) else NULL
  if (!is.null(fit)) {
    apx[oth, group := fit$cl]
    go <- apx[oth, .(median_rt = round(median(apex_rt), 3), mad_rt = round(mad(apex_rt), 3),
                     median_offset = round(median(offset), 3), mad_offset = round(mad(offset), 3),
                     n_samples = uniqueN(sample), median_height = signif(median(height), 3)), by = group][order(group)]
    go[, kind := ifelse(n_samples >= max(min_co, num("min_pct") / 100 * nrow(ref)) & mad_offset <= num("max_mad"),
                        "different compound", "scattered peaks")]
    go[, compound := t$compound]
    apx[oth, kind := go$kind[match(group, go$group)]]
    g <- rbind(g, go, use.names = TRUE)
  }
  g[, `:=`(adduct = t$adduct, cocktail = t$cocktail, mz = round(t$theoretical_mz, 6), expected_rt = round(t$exp_rt, 3),
           ref_window = round(w, 3), n_groups = nrow(g))]
  groups[[t$compound]] <- g
}
groups <- rbindlist(groups, use.names = TRUE)
setcolorder(groups, c("compound", "adduct", "cocktail", "mz", "expected_rt", "ref_window", "n_groups", "group", "kind"))
groups <- groups[order(compound, median_rt)]
fwrite(apx[order(compound, run_order, apex_rt)], file.path(opt$out_dir, "eic_apexes.csv"))
fwrite(groups, file.path(opt$out_dir, "eic_groups.csv"))

# ---- per-standard summary: peaks per injection and behaviour group -------------------
#   peaks per injection: apexes within +/- --near min of the standard's apex, same injection
#   group: single peak / neighbour (a different compound 0.25-0.5 min away) / close neighbour
#          (<= 0.25 min: most at risk of being merged by the resolver or the aligner);
#          "drifts" added when the standard's own RT varies (MAD >= 0.05 min)
near <- num("near")
cnt <- apx[!is.na(ref_rt) & abs(offset) <= near, .(n = .N), by = .(compound, sample)]
cnt <- cnt[, .(n_injections = .N, pct_1_peak = round(100 * mean(n == 1)), pct_2_peaks = round(100 * mean(n == 2)),
               pct_3plus_peaks = round(100 * mean(n >= 3))), by = compound]
nb_all <- groups[kind == "different compound"][order(compound, -n_samples)]
nb_all <- nb_all[, { keep <- integer(0)                                   # one entry per neighbour: drift-split groups merged, the larger kept
  for (j in seq_len(.N)) if (all(abs(median_rt[j] - median_rt[keep]) >= 0.05)) keep <- c(keep, j)
  .(rt = median_rt[keep], offset = median_offset[keep], pct = n_samples[keep]) }, by = compound][order(compound, rt)]
n_ref <- groups[kind == "standard", .(compound, adduct, mz, standard_rt = median_rt, rt_mad = mad_rt, n_ref = n_samples)]
nb_all <- n_ref[, .(compound, n_ref)][nb_all, on = "compound"][, pct := round(100 * pct / n_ref)]
nb <- nb_all[abs(offset) <= near]
summ <- cnt[n_ref, on = "compound"]
summ <- nb[, .(neighbours = paste(sprintf("%.2f (%+.2f, %d%%)", rt, offset, pct), collapse = "; "),
               closest = min(abs(offset))), by = compound][summ, on = "compound"]
summ[, group := fifelse(n_ref < 20, "too few injections",
                fifelse(is.na(closest), "single peak", fifelse(closest <= 0.25, "close neighbour", "neighbour")))]
summ[rt_mad >= 0.05 & group != "too few injections", group := paste0(group, ", drifts")]
summ[is.na(neighbours), neighbours := ""]
setcolorder(summ, c("compound", "adduct", "mz", "standard_rt", "rt_mad", "group", "neighbours", "n_injections",
                    "pct_1_peak", "pct_2_peaks", "pct_3plus_peaks"))
summ[, c("closest", "n_ref") := NULL]
fwrite(summ[order(standard_rt)], file.path(opt$out_dir, "standards_summary.csv"))
fwrite(nb_all[, .(compound, neighbour_rt = rt, offset, pct_injections = pct, within_near = abs(offset) <= near)],
       file.path(opt$out_dir, "standards_neighbours.csv"))

message(sprintf("%d apexes in %d standards; %d with no other compound, %d with a different compound at their m/z -> %s",
                nrow(apx), uniqueN(groups$compound), uniqueN(groups$compound) - uniqueN(groups[kind == "different compound", compound]),
                uniqueN(groups[kind == "different compound", compound]), opt$out_dir))
