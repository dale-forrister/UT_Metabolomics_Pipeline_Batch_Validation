#!/usr/bin/env Rscript
################################################################################
# build_expected_features.R
# The truth list every sweep is scored against: what we want mzmine to detect, and to keep
# separate, for each standard. Built from the raw data (mzML), so it does not depend on any
# mzmine setting. Reviewed by eye against the EIC plots, then fixed.
#
# Per standard, in its own-cocktail injections:
#   main ion        the main adduct (truth table) at the standard's RT
#   [M+H]+          always listed when it is not the main ion
#   adduct          every other adduct of the truth table that is in the spectral library
#   secondary peak  a robust other peak at the main-ion m/z, at a consistent distance from the
#                   standard in the same injection (scripts/eic_groups.R); keep = TRUE when in
#                   >= --min_pct of injections and >= --min_rel % of the standard's mean height. Named after a standard when it is that standard (isomers at
#                   the same m/z, e.g. p- / 3-coumaric acid: must not be mixed)
#
# For the ions (main, [M+H]+, adducts): EIC per injection at max(15 ppm, 0.003 Da), 5-scan
# smoothing; the ion counts as present when the highest point within +/- --apex_win min of the
# standard's apex in THAT injection (eic_apexes.csv) is >= --min_height and is not at the edge
# of that window (a real apex, not the tail of something else).
#
# The output is the automatic proposal. The truth list used for scoring is
# config/expected_features.csv: this proposal, reviewed by hand against the EIC plot
# (keep column edited, a Reasoning column added, rows added where centWave missed a peak).
# Rebuilding writes --out only and never touches the curated file.
#
# Also writes --presence_out (config/eic_groups/ion_presence_by_injection.csv): per ion and
# own-cocktail injection, present TRUE/FALSE and the raw height; the per-injection denominator
# of every ion score (scripts/ion_coverage.R).
#
# Writes --out (config/expected_features_auto.csv): compound, cocktail, feature_type, ion, mz,
# rt, offset (min from the standard), pct_injections, mean_height (mean apex intensity over the
# injections where present), note, keep (TRUE/FALSE, edit while validating)
#
# Usage (from the project root; run scripts/eic_groups.R first):
#   Rscript scripts/build_expected_features.R --run_dir=mzmine_out/sweeps/r5_alignment/r5_alignment_join0p5
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(mzR)
})

opt <- list(
  run_dir    = "",                                 # only for the sample metadata
  mzml_dir   = "data/mzML",
  groups_dir = "config/eic_groups",
  truth      = "config/standards_truth_table.csv",
  out        = "config/expected_features_auto.csv",   # NOT the curated list: config/expected_features.csv is edited by hand
  presence_out = "config/eic_groups/ion_presence_by_injection.csv",  # per injection: is each ion in the raw EIC?
  ppm        = "15",
  abs_mz     = "0.003",
  apex_win   = "0.1",
  min_height = "50000",
  min_pct    = "25",       # secondary peak: in >= this % of injections ...
  min_rel    = "0.5",      # ... and mean height >= this % of the standard's mean height (keep = TRUE)
  ion_keep   = "10"        # adduct: keep = TRUE when present in >= this % of injections
)
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if (length(kv) != 3 || !kv[2] %in% names(opt)) stop("Unknown argument: ", a)
  opt[[kv[2]]] <- kv[3]
}
if (!nzchar(opt$run_dir)) stop("--run_dir is required")
num <- function(k) as.numeric(opt[[k]])
mz_tol <- function(m) pmax(m * num("ppm") / 1e6, num("abs_mz"))

lab <- basename(normalizePath(opt$run_dir))
md <- fread(file.path(opt$run_dir, paste0(lab, "_metadata.csv")))[Cocktail %in% c("S1", "S2")]
truth <- fread(opt$truth)
truth[, in_lib := tolower(as.character(in_json)) == "true"]
truth[, main_adduct := as.logical(main_adduct)]
ions <- truth[main_adduct | adduct == "[M+H]+" | in_lib, .(compound, cocktail, adduct, mz = theoretical_mz,
              feature_type = fifelse(main_adduct, "main ion", fifelse(adduct == "[M+H]+", "[M+H]+", "adduct")))]
# [M+H]+ is always listed: from the neutral mass when the truth table has no [M+H]+ row
no_mh <- setdiff(truth$compound, truth[adduct == "[M+H]+", compound])
if (length(no_mh)) ions <- rbind(ions, unique(truth[compound %in% no_mh, .(compound, cocktail, adduct = "[M+H]+",
  mz = neutral_mass[1] + 1.007276, feature_type = "[M+H]+")], by = "compound"))
apx <- fread(file.path(opt$groups_dir, "eic_apexes.csv"))
ref <- unique(apx[kind == "standard", .(compound, sample, ref_rt = apex_rt)])
summ <- fread(file.path(opt$groups_dir, "standards_summary.csv"))

# ---- ions: present at the standard's apex in each injection? ----------------------
w <- num("apex_win")
hits <- rbindlist(lapply(seq_len(nrow(md)), function(i) {
  fn <- md$filename[i]; r <- ref[sample == fn]; if (!nrow(r)) return(NULL)
  t <- ions[cocktail == md$Cocktail[i] & compound %in% r$compound]; if (!nrow(t)) return(NULL)
  t <- r[t, on = "compound"]
  path <- file.path(opt$mzml_dir, fn)
  if (!file.exists(path)) path <- file.path(opt$mzml_dir, sub("\\.mzml$", ".mzML", fn, ignore.case = TRUE))
  ms <- openMSfile(path); on.exit(close(ms))
  h <- header(ms); ms1 <- which(h$msLevel == 1); rt <- h$retentionTime[ms1] / 60
  keep <- ms1[vapply(rt, function(x) any(abs(x - t$ref_rt) <= w + 0.05), TRUE)]
  pk <- peaks(ms, keep); rtk <- h$retentionTime[keep] / 60
  rbindlist(lapply(seq_len(nrow(t)), function(j) {
    s <- which(abs(rtk - t$ref_rt[j]) <= w + 0.05); if (length(s) < 5) return(NULL)
    tol <- mz_tol(t$mz[j])
    y <- vapply(pk[s], function(p) { q <- abs(p[, 1] - t$mz[j]) <= tol; if (any(q)) max(p[q, 2]) else 0 }, 0)
    ys <- as.numeric(stats::filter(y, rep(1 / 5, 5), sides = 2)); ys[is.na(ys)] <- y[is.na(ys)]
    inner <- abs(rtk[s] - t$ref_rt[j]) <= w
    m <- which(inner)[which.max(ys[inner])]
    edge <- m == min(which(inner)) || m == max(which(inner))
    data.table(compound = t$compound[j], adduct = t$adduct[j], sample = fn,
               present = ys[m] >= num("min_height") && !edge, height = ys[m])
  }))
}))
fwrite(hits[, .(compound, ion = adduct, file = sample, present, raw_height = signif(height, 4))], opt$presence_out)
# % of ALL own-cocktail injections (an injection without the standard's apex counts as absent)
n_own <- md[, .(n_own = .N), by = .(cocktail = Cocktail)]
ion_tab <- hits[, .(n_present = sum(present), mean_height = signif(mean(height[present]), 3)), by = .(compound, adduct)]
ion_tab <- ions[ion_tab, on = .(compound, adduct)]
ion_tab <- n_own[ion_tab, on = "cocktail"][, pct_injections := round(100 * n_present / n_own)]
ion_tab <- summ[, .(compound, rt = standard_rt)][ion_tab, on = "compound"]
ion_tab[, `:=`(offset = 0, note = "", ion = adduct)]
ion_tab[!is.finite(mean_height), mean_height := NA]
ion_tab[, keep := feature_type %in% c("main ion", "[M+H]+") | pct_injections >= num("ion_keep")]

# ---- secondary peaks at the main-ion m/z ---------------------------------------------
nb <- fread(file.path(opt$groups_dir, "standards_neighbours.csv"))   # pct: of injections with the standard's apex
nb_h <- apx[kind == "different compound"]
nb[, mean_height := vapply(seq_len(.N), function(k)
  signif(mean(nb_h[compound == nb$compound[k] & abs(offset - nb$offset[k]) <= 0.05, height]), 3), 0)]
main <- ions[feature_type == "main ion"]
sec <- main[, .(compound, cocktail, ion = adduct, mz)][nb, on = "compound"]
# a secondary peak that is another standard of the same cocktail at the same m/z (isomer)
std_rt <- summ[, .(other = compound, other_rt = standard_rt, other_mz = mz)]
sec[, note := vapply(seq_len(.N), function(k) {
  o <- std_rt[other != compound[k] & abs(other_mz - mz[k]) <= mz_tol(mz[k]) & abs(other_rt - neighbour_rt[k]) <= 0.1 &
              other %in% main[cocktail == sec$cocktail[k], compound], other]
  if (length(o)) paste0("is standard ", o[1], ": must not be mixed") else ""
}, "")]
std_h <- ion_tab[feature_type == "main ion", .(compound, std_height = mean_height)]
sec <- std_h[sec, on = "compound"]
sec <- sec[, .(compound, cocktail, feature_type = "secondary peak", ion, mz, rt = neighbour_rt, offset,
               pct_injections, mean_height, note,
               keep = (pct_injections >= num("min_pct") & 100 * mean_height / std_height >= num("min_rel")) | nzchar(note))]

out <- rbind(ion_tab[, .(compound, cocktail, feature_type, ion, mz, rt, offset, pct_injections, mean_height, note, keep)], sec)
type_order <- c("main ion", "[M+H]+", "adduct", "secondary peak")
out <- summ[, .(compound, std_rt = standard_rt)][out, on = "compound"][order(std_rt, match(feature_type, type_order), rt)][, std_rt := NULL]
out[, mz := round(mz, 5)]
fwrite(out, opt$out)
message(sprintf("%d expected features (%d keep) for %d standards: %s -> %s", nrow(out), sum(out$keep), uniqueN(out$compound),
                paste(out[keep == TRUE, .N, by = feature_type][, paste(N, feature_type)], collapse = ", "), opt$out))
