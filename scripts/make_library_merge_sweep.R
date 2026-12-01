#!/usr/bin/env Rscript
################################################################################
# make_library_merge_sweep.R
# Sweep how the spectral library search merges a row's MS/MS scans before matching
# ("Merge & select fragment scans" in the Spectral library search step). Only that one
# parameter of that one step changes; every other step is the template's.
#
# Why: with the template's setting (Merged (simple), representative scans = all scans of
# all samples merged, maximum intensity per signal), dihydroxycoumarin [M+H]+ and
# 3-coumaric acid [M-H2O+H]+ are not annotated although most of their single scans match
# the library (cosine >= 0.7, >= 4 signals). Taking the maximum over hundreds of scans
# keeps the noise of the weak scans and pulls the merged spectrum's cosine below 0.7.
#
# Usage (from the project root):
#   Rscript scripts/make_library_merge_sweep.R [template] [sweep_name]
# Defaults: config/templates/r9_iin_common4.mzbatch, lib1_fragment_merge
#
# Variants (option names as stored in mzmine 4.10.90 batch files):
#   max_all       Merged (simple), representative scans: all samples, MAXIMUM  (template)
#   sum_all       Merged (preset), representative scans: across samples, SUMMED
#   avg_all       Merged (preset), representative scans: across samples, AVERAGE
#   sum_each      Merged (preset), representative scans: each sample + across samples, SUMMED
#   top_all       Input scans: most intense scan across samples (no merging)
#   top_each      Input scans: most intense scan per sample (no merging)
################################################################################
source("scripts/make_mzmine_sweep.R")

args <- commandArgs(TRUE)
template   <- if (length(args) >= 1) args[1] else "config/templates/r9_iin_common4.mzbatch"
sweep_name <- if (length(args) >= 2) args[2] else "lib1_fragment_merge"

VARIANTS <- list(
  max_all  = list(sel = "simple_merged"),
  sum_all  = list(sel = "preset_merged", merge = "across_samples", mode = "SUMMED"),
  avg_all  = list(sel = "preset_merged", merge = "across_samples", mode = "AVERAGE"),
  sum_each = list(sel = "preset_merged", merge = c("each_sample", "across_samples"), mode = "SUMMED"),
  top_all  = list(sel = "input_scans", input = "most_intense_across_samples"),
  top_each = list(sel = "input_scans", input = "most_intense_per_sample")
)

# edit the "Merge & select fragment scans" parameter inside the library search step only
set_library_merge <- function(txt, v) {
  st <- regexpr('<batchstep method="[^"]*SpectralLibrarySearchModule"[^>]*>', txt)
  stopifnot(st > 0)
  en <- st + regexpr("</batchstep>", substring(txt, st)) - 1
  step <- substring(txt, st, en)
  p0 <- regexpr('<parameter name="Merge &amp; select fragment scans" selected_item="[^"]*">', step)
  stopifnot(p0 > 0)
  step <- sub('(<parameter name="Merge &amp; select fragment scans" selected_item=")[^"]*(">)',
              paste0("\\1", v$sel, "\\2"), step)
  if (!is.null(v$mode))
    step <- sub('(?s)(<module name="preset_merged">.*?<parameter name="Intensity merge mode">)[A-Z]+(</parameter>)',
                paste0("\\1", v$mode, "\\2"), step, perl = TRUE)
  if (!is.null(v$merge))
    step <- sub('(?s)(<module name="preset_merged">.*?<parameter name="Merge">)\\s*(<selected>[^<]*</selected>\\s*)+(</parameter>)',
                paste0("\\1", paste0("<selected>", v$merge, "</selected>", collapse = ""), "\\3"), step, perl = TRUE)
  if (!is.null(v$input))
    step <- sub('(<module name="input_scans">\\s*<parameter name="Select input scans">)[a-z_]+(</parameter>)',
                paste0("\\1", v$input, "\\2"), step, perl = TRUE)
  paste0(substring(txt, 1, st - 1), step, substring(txt, en + 1))
}

txt <- paste(readLines(template, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
sweep_dir <- file.path("sweeps", sweep_name); batch_dir <- file.path(sweep_dir, "batches")
out_root <- file.path("mzmine_out", "sweeps", sweep_name)
dir.create(batch_dir, showWarnings = FALSE, recursive = TRUE); dir.create(out_root, showWarnings = FALSE, recursive = TRUE)
batch_dir_abs <- normalizePath(batch_dir); out_root_abs <- normalizePath(out_root)
file.copy(template, file.path(sweep_dir, "template_snapshot.mzbatch"), overwrite = TRUE)


rows <- list()
for (nm in names(VARIANTS)) {
  v <- VARIANTS[[nm]]
  label <- paste0(sweep_name, "_", nm)
  out_dir <- file.path(out_root_abs, label); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  new <- set_library_merge(txt, v)
  new <- .redirect_outputs(new, out_dir, label)
  new <- .fix_relative_paths(new, batch_dir_abs)
  writeLines(new, file.path(batch_dir, paste0(label, ".mzbatch")), useBytes = TRUE)
  rows[[nm]] <- data.frame(label = label, batch_file = file.path("batches", paste0(label, ".mzbatch")),
                           output_dir = out_dir, fragment_merge = nm, stringsAsFactors = FALSE)
}
write.csv(do.call(rbind, rows), file.path(sweep_dir, "manifest.csv"), row.names = FALSE)
message(length(rows), " batch files written to ", batch_dir)
