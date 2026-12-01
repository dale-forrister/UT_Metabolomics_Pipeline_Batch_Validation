################################################################################
# make_mzmine_sweep.R
# Create one .mzbatch per parameter combination from the base template.
#   batches  -> sweeps/<sweep_name>/batches/<label>.mzbatch
#   manifest -> sweeps/<sweep_name>/manifest.csv
#   outputs  -> mzmine_out/sweeps/<sweep_name>/<label>/<label>_<file>   (set inside each batch)
#
# Run from the project root:
#   source("scripts/make_mzmine_sweep.R")
#   read_sweep_params("config/base_template.mzbatch")            # current values
#   make_sweep("config/base_template.mzbatch", "r1_ms1_noise",
#              data.frame(ms1_noise_factor = c(5, 10, 25, 50, 100, 200)))
#
# After choosing a value, fix it in the base template for the next round:
#   fix_params("config/base_template.mzbatch", list(ms1_noise_factor = 25))
################################################################################

# Parameters that can be swept. step = module_name in the batch, occurrence = which
# copy of that step (e.g. 1st Mass detection = MS1, 2nd = MS2), param = parameter name.
SWEEP_TARGETS <- list(
  ms1_noise_factor          = list(step = "Mass detection", occurrence = 1, param = "Noise factor", short = "ms1nf"),
  ms2_noise_factor          = list(step = "Mass detection", occurrence = 2, param = "Noise factor", short = "ms2nf"),
  chrom_min_height          = list(step = "Chromatogram builder", occurrence = 1, param = "Minimum absolute height", short = "chmh"),
  chrom_min_consec_intensity= list(step = "Chromatogram builder", occurrence = 1, param = "Minimum intensity for consecutive scans", short = "chci"),
  chrom_min_consec_scans    = list(step = "Chromatogram builder", occurrence = 1, param = "Minimum consecutive scans", short = "chcs"),
  # m/z tolerance is nested: mzmine uses the LARGER of the ppm and absolute values
  chrom_mz_tol_ppm          = list(step = "Chromatogram builder", occurrence = 1, param = "m/z tolerance (scan-to-scan)", child = "ppmtolerance", short = "chppm"),
  chrom_mz_tol_abs          = list(step = "Chromatogram builder", occurrence = 1, param = "m/z tolerance (scan-to-scan)", child = "absolutetolerance", short = "chabs"),
  resolver_min_height       = list(step = "Local minimum feature resolver", occurrence = 1, param = "Minimum absolute height", short = "rsmh"),
  resolver_top_edge         = list(step = "Local minimum feature resolver", occurrence = 1, param = "Min ratio of peak top/edge", short = "rste"),
  resolver_search_range     = list(step = "Local minimum feature resolver", occurrence = 1, param = "Minimum search range RT/Mobility (absolute)", short = "rssr"),
  resolver_chrom_threshold  = list(step = "Local minimum feature resolver", occurrence = 1, param = "Chromatographic threshold", short = "rsct"),
  resolver_min_scans        = list(step = "Local minimum feature resolver", occurrence = 1, param = "Minimum scans (data points)", short = "rsms"),
  resolver_max_duration     = list(step = "Local minimum feature resolver", occurrence = 1, param = "Peak duration range (min/mobility)", child = "max", short = "rsdur"),
  # replace the Join aligner step: "join" keeps it, "ransac" swaps in config/ransac_aligner_step.xml
  aligner                   = list(step = "Join aligner", occurrence = 1, replace = list(ransac = "config/ransac_aligner_step.xml"), short = "align"),
  ransac_rt_tol             = list(step = "RANSAC aligner", occurrence = 1, param = "RT tolerance", short = "rart"),
  ransac_rt_tol_after       = list(step = "RANSAC aligner", occurrence = 1, param = "RT tolerance after correction", short = "rarta"),
  ransac_threshold          = list(step = "RANSAC aligner", occurrence = 1, param = "Threshold value", short = "rath"),
  ransac_min_points         = list(step = "RANSAC aligner", occurrence = 1, param = "Minimum number of points", short = "ramp"),
  join_rt_tol               = list(step = "Join aligner", occurrence = 1, param = "Retention time tolerance", short = "jart"),
  join_mz_tol_ppm           = list(step = "Join aligner", occurrence = 1, param = "m/z tolerance (sample-to-sample)", child = "ppmtolerance", short = "jappm"),
  join_mz_tol_abs           = list(step = "Join aligner", occurrence = 1, param = "m/z tolerance (sample-to-sample)", child = "absolutetolerance", short = "jaabs"),
  join_mz_weight            = list(step = "Join aligner", occurrence = 1, param = "Weight for m/z", short = "jamw"),
  join_rt_weight            = list(step = "Join aligner", occurrence = 1, param = "Weight for RT", short = "jarw"),
  # MS/MS similarity in the Join aligner: "on"/"off" (the optional parameter's selected="..."),
  # and the minimum weighted cosine inside it
  join_ms2_compare          = list(step = "Join aligner", occurrence = 1, param = "Compare spectra similarity", attr = "selected", short = "jams2"),
  join_ms2_min_cos          = list(step = "Join aligner", occurrence = 1, param = "Minimum  cos similarity", module = "Weighted cosine similarity", short = "jacos"),
  # spectral library search: minimum matched fragment signals, minimum weighted cosine, and the
  # library RT check on/off ("true"/"false")
  lib_min_signals           = list(step = "Spectral library search", occurrence = 1, param = "Minimum  matched signals", short = "libsig"),
  lib_min_cos               = list(step = "Spectral library search", occurrence = 1, param = "Minimum  cos similarity", module = "Weighted cosine similarity", short = "libcos"),
  lib_rt_check              = list(step = "Spectral library search", occurrence = 1, param = "Retention time tolerance", attr = "selected", short = "librt"),
  # step on/off: value "on" keeps the step, "off" removes it from the batch
  rtcorr_step               = list(step = "Retention time correction on scans", occurrence = 1, toggle = TRUE, short = "rtcorr"),
  metadata_file             = list(step = "Import MS data", occurrence = 1, param = "Metadata file", child = "current_file", short = "meta"),
  blank_subtraction_step    = list(step = "Feature list blank subtraction", occurrence = 1, toggle = TRUE, short = "blanksub"),
  isotope_filter_step       = list(step = "13C isotope filter (formerly: isotope grouper)", occurrence = 1, toggle = TRUE, short = "isofilt"),
  isotope_keep_ms2          = list(step = "13C isotope filter (formerly: isotope grouper)", occurrence = 1, param = "Never remove feature with MS2", short = "isoms2"),
  # gap filling (Feature finder) and the duplicate peak filter
  gapfill_step              = list(step = "Feature finder (multithreaded)", occurrence = 1, toggle = TRUE, short = "gapfill"),
  gapfill_rt_tol            = list(step = "Feature finder (multithreaded)", occurrence = 1, param = "Retention time tolerance", short = "gfrt"),
  gapfill_min_scans         = list(step = "Feature finder (multithreaded)", occurrence = 1, param = "Minimum scans (data points)", short = "gfsc"),
  gapfill_int_tol           = list(step = "Feature finder (multithreaded)", occurrence = 1, param = "Intensity tolerance", short = "gfint"),
  gapfill_mz_ppm            = list(step = "Feature finder (multithreaded)", occurrence = 1, param = "m/z tolerance (sample-to-sample)", child = "ppmtolerance", short = "gfppm"),
  gapfill_mz_abs            = list(step = "Feature finder (multithreaded)", occurrence = 1, param = "m/z tolerance (sample-to-sample)", child = "absolutetolerance", short = "gfabs"),
  dup_rt_tol                = list(step = "Duplicate peak filter", occurrence = 1, param = "RT tolerance", short = "duprt"),
  dup_mz_ppm                = list(step = "Duplicate peak filter", occurrence = 1, param = "m/z tolerance", child = "ppmtolerance", short = "dupppm"),
  dup_mz_abs                = list(step = "Duplicate peak filter", occurrence = 1, param = "m/z tolerance", child = "absolutetolerance", short = "dupabs"),
  # "NEW AVERAGE" (default), "SINGLE FEATURE" or "OLD AVERAGE"
  dup_mode                  = list(step = "Duplicate peak filter", occurrence = 1, param = "Filter mode", short = "dupmode"),
  dup_step                  = list(step = "Duplicate peak filter", occurrence = 1, toggle = TRUE, short = "dup"),
  # ion identity networking: annotation refinement on/off, its "delete smaller networks" link
  # threshold (on/off and value), "delete networks without monomer", and the feature check mode
  # ("ONE FEATURE" (default), "ALL FEATURES" or "AVGERAGE" - mzmine's spelling)
  iin_refine                = list(step = "Ion identity networking", occurrence = 1, param = "Annotation refinement", attr = "selected", short = "iinref"),
  iin_link_thr_use          = list(step = "Ion identity networking", occurrence = 1, param = "Delete smaller networks: Link threshold", attr = "selected", short = "iinthr"),
  iin_link_thr              = list(step = "Ion identity networking", occurrence = 1, param = "Delete smaller networks: Link threshold", short = "iinthrv"),
  iin_need_monomer          = list(step = "Ion identity networking", occurrence = 1, param = "Delete networks without monomer", short = "iinmono"),
  iin_check                 = list(step = "Ion identity networking", occurrence = 1, param = "Check", short = "iinchk"),
  # correlation grouping (metaCorrelate): RT window, peak-shape and height correlation, intensity
  # overlap, and whether gap-filled values are left out of the correlation
  corr_rt_tol               = list(step = "Correlation grouping (metaCorrelate)", occurrence = 1, param = "RT tolerance", short = "crt"),
  corr_shape_min            = list(step = "Correlation grouping (metaCorrelate)", occurrence = 1, param = "Min feature shape correlation", short = "cshape"),
  corr_shape_use            = list(step = "Correlation grouping (metaCorrelate)", occurrence = 1, param = "Feature shape correlation", attr = "selected", short = "cshuse"),
  corr_int_thr              = list(step = "Correlation grouping (metaCorrelate)", occurrence = 1, param = "Intensity threshold for correlation", short = "cint"),
  corr_total_use            = list(step = "Correlation grouping (metaCorrelate)", occurrence = 1, param = "Min total correlation", attr = "selected", short = "ctotuse"),
  corr_total_min            = list(step = "Correlation grouping (metaCorrelate)", occurrence = 1, param = "Min total correlation", short = "ctot"),
  corr_height_use           = list(step = "Correlation grouping (metaCorrelate)", occurrence = 1, param = "Feature height correlation", attr = "selected", short = "chuse"),
  corr_height_min           = list(step = "Correlation grouping (metaCorrelate)", occurrence = 1, param = "Min correlation", short = "cheight"),
  corr_overlap              = list(step = "Correlation grouping (metaCorrelate)", occurrence = 1, param = "Min %-intensity overlap", short = "cover"),
  corr_excl_gapfilled       = list(step = "Correlation grouping (metaCorrelate)", occurrence = 1, param = "Exclude gap-filled features", short = "cexgf"),
  # blank subtraction: fold change (sample / blank), whole row by its highest feature
  # ("maximum_feature") or each feature separately ("each_feature"), blank level MAXIMUM or AVERAGE
  blank_fold_change         = list(step = "Feature list blank subtraction", occurrence = 1, param = "Fold change increase", short = "bfc"),
  blank_check               = list(step = "Feature list blank subtraction", occurrence = 1, param = "Check abundance of", short = "bchk"),
  blank_ratio_type          = list(step = "Feature list blank subtraction", occurrence = 1, param = "Blank abundance ratio type", short = "bratio"),
  # ion identity networking ion library: replaces the whole IIN step with a prepared step file
  # (scripts/make_iin_step.py); value = library name
  iin_library               = list(step = "Ion identity networking", occurrence = 1, short = "iinlib",
                                   replace = list(comprehensive27 = "config/iin_steps/iin_comprehensive27.xml",
                                                  main_ions_pm = "config/iin_steps/iin_main_ions_pm.xml",
                                                  common4 = "config/iin_steps/iin_common4.xml",
                                                  detected8 = "config/iin_steps/iin_detected8.xml",
                                                  detected8_losses = "config/iin_steps/iin_detected8_losses.xml")),
  # ion identity networking on/off, and compound grouping (beta) settings
  iin_step                  = list(step = "Ion identity networking", occurrence = 1, toggle = TRUE, short = "iin"),
  cmp_density               = list(step = "Compound grouping (beta)", occurrence = 1, param = "Min network density", short = "cmpdens"),
  cmp_rt_tol                = list(step = "Compound grouping (beta)", occurrence = 1, param = "RT tolerance", short = "cmprt"),
  # CSV export row selection: "all_major_ions" (default here), "all_feature_rows" or "compounds"
  csv_row_selection         = list(step = "Export to CSV file (modular)", occurrence = 1, param = "Row selection", short = "csvrows"),
  # reference sample type(s) (mzmine_sample_type, lower case); several types separated by "|"
  rtcorr_ref_samples        = list(step = "Retention time correction on scans", occurrence = 1, param = "Reference samples", child = "selected", short = "rcref"),
  rtcorr_rt_tol             = list(step = "Retention time correction on scans", occurrence = 1, param = "Retention time tolerance", short = "rcrt"),
  rtcorr_min_intensity      = list(step = "Retention time correction on scans", occurrence = 1, param = "Minimum standard intensity", short = "rcmi"),
  rtcorr_bandwidth          = list(step = "Retention time correction on scans", occurrence = 1, param = "Interpolation bandwidth", short = "rcbw")
)

`%||%` <- function(a, b) if (is.null(a)) b else a

# steps whose <current_file> is an output that must be redirected
EXPORT_STEPS <- c("Project metadata export", "Export to CSV file (modular)", "Export for SIRIUS",
                  "Export all annotations to CSV file", "Save current batch",
                  "Export spectral networks to graphml (FBMN/IIMN)",
                  "Export molecular networking files (e.g., GNPS, FBMN, IIMN, MetGem)",
                  "Export feature networks to csv")

.step_bounds <- function(txt) {
  starts <- gregexpr("<batchstep ", txt, fixed = TRUE)[[1]]
  ends   <- gregexpr("</batchstep>", txt, fixed = TRUE)[[1]] + nchar("</batchstep>") - 1
  names  <- regmatches(txt, gregexpr('module_name="[^"]*"', txt))[[1]]
  data.frame(start = as.integer(starts), end = as.integer(ends),
             module = sub('module_name="([^"]*)"', "\\1", names), stringsAsFactors = FALSE)
}

.edit_step <- function(txt, step, occurrence, fun) {
  b <- .step_bounds(txt)
  idx <- which(b$module == step)
  if (length(idx) < occurrence) stop("Step '", step, "' occurrence ", occurrence, " not found in batch")
  i <- idx[occurrence]
  block <- substr(txt, b$start[i], b$end[i])
  new_block <- fun(block)
  paste0(substr(txt, 1, b$start[i] - 1), new_block, substr(txt, b$end[i] + 1, nchar(txt)))
}

.set_param <- function(block, param, value, child = NULL) {
  esc <- gsub("([][(){}.*+?^$|\\\\/])", "\\\\\\1", param)
  if (!is.null(child)) {
    # list parameters: "a|b" -> <selected>a</selected><selected>b</selected> (replaces all current entries)
    if (child == "selected") {
      pat <- paste0('(?s)(<parameter [^>]*name="', esc, '"[^>]*>)\\s*(?:<selected>[^<]*</selected>\\s*)+(</parameter>)')
      if (!grepl(pat, block, perl = TRUE)) stop("Parameter '", param, "' (list) not found in step")
      sel <- paste0("\n            <selected>", strsplit(as.character(value), "|", fixed = TRUE)[[1]], "</selected>", collapse = "")
      return(sub(pat, paste0("\\1", sel, "\n        \\2"), block, perl = TRUE))
    }
    # <parameter name="X"> ... <child>old</child> ... </parameter>
    pat <- paste0('(?s)(<parameter name="', esc, '"[^>]*>(?:(?!</parameter>).)*?<', child, '>)[^<]*(</', child, '>)')
    if (!grepl(pat, block, perl = TRUE)) stop("Parameter '", param, "/", child, "' not found in step")
    return(sub(pat, paste0("\\1", format(value, scientific = FALSE, trim = TRUE), "\\2"), block, perl = TRUE))
  }
  # <parameter name="X" ...>old</parameter>  or  <parameter name="X" .../>
  pat_full  <- paste0('(<parameter name="', esc, '"[^>]*?)(?:/>|>[^<]*</parameter>)')
  m <- regexpr(pat_full, block, perl = TRUE)
  if (m < 0) stop("Parameter '", param, "' not found in step")
  hit <- regmatches(block, m)
  open_tag <- sub(pat_full, "\\1", hit, perl = TRUE)
  repl <- paste0(open_tag, ">", format(value, scientific = FALSE, trim = TRUE), "</parameter>")
  regmatches(block, m) <- repl
  block
}

.apply_params <- function(txt, vals) {
  bad <- setdiff(names(vals), names(SWEEP_TARGETS))
  if (length(bad)) stop("Unknown sweep parameter(s): ", paste(bad, collapse = ", "))
  for (p in names(vals)) {
    tg <- SWEEP_TARGETS[[p]]
    if (!is.null(tg$replace)) {
      v <- tolower(as.character(vals[[p]]))
      if (v %in% names(tg$replace)) {
        b <- .step_bounds(txt); i <- which(b$module == tg$step)[tg$occurrence]
        if (is.na(i)) stop("Step '", tg$step, "' not found in batch")
        new_step <- sub("^\\s+", "", paste(readLines(tg$replace[[v]], warn = FALSE), collapse = "\n"))
        txt <- paste0(substr(txt, 1, b$start[i] - 1), new_step, substr(txt, b$end[i] + 1, nchar(txt)))
      } else if (v != "join") stop(p, " must be one of: join, ", paste(names(tg$replace), collapse = ", "))
      next
    }
    if (isTRUE(tg$toggle)) {
      v <- tolower(as.character(vals[[p]]))
      if (!v %in% c("on", "off")) stop(p, " must be \"on\" or \"off\"")
      if (v == "off") {
        b <- .step_bounds(txt); i <- which(b$module == tg$step)[tg$occurrence]
        if (is.na(i)) stop("Step '", tg$step, "' not found in batch")
        txt <- paste0(substr(txt, 1, b$start[i] - 1), sub("^\\s*\n", "", substr(txt, b$end[i] + 1, nchar(txt))))
      }
      next
    }
    if (!is.null(tg$attr)) {
      # optional parameter switched on/off: <parameter name="X" selected="true|false">
      v <- tolower(as.character(vals[[p]])); v <- c(on = "true", off = "false", true = "true", false = "false")[v]
      if (is.na(v)) stop(p, " must be \"on\" or \"off\"")
      txt <- .edit_step(txt, tg$step, tg$occurrence, function(block) {
        pat <- paste0('(<parameter name="', tg$param, '" ', tg$attr, '=")[^"]*(")')
        if (!grepl(pat, block, perl = TRUE)) stop("Parameter '", tg$param, "' with ", tg$attr, " not found in step")
        sub(pat, paste0("\\1", v, "\\2"), block, perl = TRUE)
      })
      next
    }
    if (!is.null(tg$module)) {
      # parameter inside a <module name="..."> ... </module> of the step
      txt <- .edit_step(txt, tg$step, tg$occurrence, function(block) {
        s <- regexpr(paste0('<module name="', tg$module, '">'), block, fixed = FALSE)
        if (s < 0) stop("Module '", tg$module, "' not found in step")
        e <- s + regexpr("</module>", substring(block, s), fixed = TRUE) + nchar("</module>") - 2
        paste0(substr(block, 1, s - 1), .set_param(substr(block, s, e), tg$param, vals[[p]]), substring(block, e + 1))
      })
      next
    }
    txt <- .edit_step(txt, tg$step, tg$occurrence, function(block) .set_param(block, tg$param, vals[[p]], tg$child))
  }
  txt
}

.redirect_outputs <- function(txt, out_dir, label) {
  b <- .step_bounds(txt)
  for (i in rev(which(b$module %in% EXPORT_STEPS))) {
    txt <- .edit_step(txt, b$module[i], sum(b$module[seq_len(i)] == b$module[i]), function(block) {
      # templates saved from the mzmine GUI may omit the relative_path attribute
      pat <- '<current_file(?: relative_path="[^"]*")?>([^<]*)</current_file>'
      m <- regexpr(pat, block, perl = TRUE)
      if (m < 0) return(block)
      abs <- sub(pat, "\\1", regmatches(block, m), perl = TRUE)
      base <- basename(abs)
      # keep only the part after the project prefix, e.g. "full_feature_table.csv"
      suffix <- sub("^.*?_V\\d+_", "", base)
      new_abs <- file.path(out_dir, paste0(label, "_", suffix))
      regmatches(block, m) <- paste0('<current_file relative_path="x">', new_abs, '</current_file>')
      block
    })
  }
  txt
}

# relative path from directory `from` to file `to` (both absolute)
.relpath <- function(to, from) {
  a <- strsplit(to, "/", fixed = TRUE)[[1]]; b <- strsplit(from, "/", fixed = TRUE)[[1]]
  n <- 0; while (n < min(length(a), length(b)) && a[n + 1] == b[n + 1]) n <- n + 1
  paste(c(rep("..", length(b) - n), a[-seq_len(n)]), collapse = "/")
}

# make every relative_path attribute consistent with where the batch file lives
.fix_relative_paths <- function(txt, batch_dir) {
  pat <- '(<(?:file|current_file) relative_path=")[^"]*(">)([^<]*)(<)'
  m <- gregexpr(pat, txt, perl = TRUE)
  hits <- regmatches(txt, m)[[1]]
  if (!length(hits)) return(txt)
  regmatches(txt, m) <- list(vapply(hits, function(h) {
    abs <- sub(pat, "\\3", h, perl = TRUE)
    sub(pat, paste0("\\1", .relpath(abs, batch_dir), "\\2\\3\\4"), h, perl = TRUE)
  }, character(1), USE.NAMES = FALSE))
  txt
}

#' Make one batch per row of `grid`.
#' @param template   path to the base template .mzbatch
#' @param sweep_name short name for this round, e.g. "r1_ms1_noise"
#' @param grid       data.frame; column names must be in names(SWEEP_TARGETS)
#' @param labels     optional short run names (one per grid row), used instead of the values
make_sweep <- function(template, sweep_name, grid, labels = NULL,
                       sweep_dir = file.path("sweeps", sweep_name),
                       out_root  = file.path("mzmine_out", "sweeps", sweep_name)) {
  txt <- paste(readLines(template, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  batch_dir <- file.path(sweep_dir, "batches")
  dir.create(batch_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(out_root, showWarnings = FALSE, recursive = TRUE)
  batch_dir_abs <- normalizePath(batch_dir)
  out_root_abs  <- normalizePath(out_root)

  manifest <- list()
  for (r in seq_len(nrow(grid))) {
    vals <- grid[r, , drop = FALSE]
    short <- sapply(names(vals), function(p) SWEEP_TARGETS[[p]]$short %||% p)
    label <- if (!is.null(labels)) paste0(sweep_name, "_", labels[r]) else
      paste0(sweep_name, "_", paste0(short, sapply(vals, function(v) format(v, scientific = FALSE, trim = TRUE)), collapse = "_"))
    # no "." in labels: mzmine treats it as a file extension and truncates export names
    label <- gsub("[^A-Za-z0-9_-]", "", gsub(".", "p", label, fixed = TRUE))
    out_dir <- file.path(out_root_abs, label)
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    new <- .apply_params(txt, vals)
    new <- .redirect_outputs(new, out_dir, label)
    new <- .fix_relative_paths(new, batch_dir_abs)
    writeLines(new, file.path(batch_dir, paste0(label, ".mzbatch")), useBytes = TRUE)
    manifest[[r]] <- cbind(data.frame(label = label,
                                      batch_file = file.path("batches", paste0(label, ".mzbatch")),
                                      output_dir = out_dir, stringsAsFactors = FALSE), vals)
  }
  manifest <- do.call(rbind, manifest)
  write.csv(manifest, file.path(sweep_dir, "manifest.csv"), row.names = FALSE)
  message(nrow(manifest), " batch files written to ", batch_dir)
  message("outputs will go to ", out_root)
  invisible(manifest)
}

#' Fix chosen value(s) in a template (e.g. after a sweep round). Writes in place
#' unless `out` is given; the previous version is kept as <template>.bak
fix_params <- function(template, values, out = template) {
  txt <- paste(readLines(template, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  if (identical(out, template)) file.copy(template, paste0(template, ".bak"), overwrite = TRUE)
  writeLines(.apply_params(txt, values), out, useBytes = TRUE)
  message("Set ", paste(names(values), unlist(values), sep = " = ", collapse = ", "), " in ", out)
  invisible(read_sweep_params(out))
}

#' Read the current value of every sweepable parameter in a batch (sanity check)
read_sweep_params <- function(batch) {
  txt <- paste(readLines(batch, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  b <- .step_bounds(txt)
  sapply(SWEEP_TARGETS, function(tg) {
    idx <- which(b$module == tg$step)
    if (isTRUE(tg$toggle)) return(if (length(idx) >= tg$occurrence) "on" else "off")
    if (!is.null(tg$replace)) return(if (length(idx) >= tg$occurrence) "join" else
      paste(names(tg$replace)[sapply(names(tg$replace), function(k) any(grepl(k, tolower(b$module))))], collapse = ","))
    if (length(idx) < tg$occurrence) return(NA_character_)
    block <- substr(txt, b$start[idx[tg$occurrence]], b$end[idx[tg$occurrence]])
    esc <- gsub("([][(){}.*+?^$|\\\\/])", "\\\\\\1", tg$param)
    if (!is.null(tg$child)) {
      m <- regmatches(block, regexpr(paste0('(?s)<parameter name="', esc, '"[^>]*>(?:(?!</parameter>).)*?<', tg$child, '>[^<]*'), block, perl = TRUE))
      return(if (length(m)) sub(".*>", "", m) else NA_character_)
    }
    m <- regmatches(block, regexpr(paste0('<parameter name="', esc, '"[^>]*?(/>|>[^<]*</parameter>)'), block, perl = TRUE))
    if (!length(m)) return(NA_character_)
    if (grepl("/>$", m)) return("(empty)")
    sub(".*>([^<]*)</parameter>$", "\\1", m)
  })
}
