#!/usr/bin/env Rscript
# sweep_tables_html.R
# The two README tables of a sweep section, as HTML with grouped headers, from score_sweep.R output.
#   Table A: size, explained signal, standards annotated / found (all, C1, C5), expected ions,
#            duplicate features and merged clusters, main ion found in the other cocktail
#   Table B: main-ion recovery by concentration, cumulative over the four outcomes
# Usage: Rscript scripts/sweep_tables_html.R sweeps/<sweep> "<label suffix>=<row name>" ...
#   e.g. Rscript scripts/sweep_tables_html.R sweeps/sweep3_chromatogram_builder "default=Default" "ppm5=5 ppm"
suppressMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE); sw <- a[1]; rows <- a[-1]
key <- sub("=.*", "", rows); nm <- sub("^[^=]*=", "", rows)
res <- file.path(sw, "results"); s <- fread(file.path(res, "score_summary.csv"))
pre <- paste0(basename(sw), "_")
f0 <- function(x) format(round(x), big.mark = ","); td <- function(x) paste0("<td>", x, "</td>", collapse = "")
A <- character(); B <- character()
for (i in seq_along(key)) {
  r <- s[label == paste0(pre, key[i])]; if (!nrow(r)) stop("no run ", key[i])
  st <- fread(file.path(res, paste0(r$label, "_standards.csv")))
  io <- fread(file.path(res, paste0(r$label, "_ions.csv")))[conc == "all"]
  g <- function(o, c) st[[paste0("main_", o, "_", c)]]
  cnt <- function(c) c(sum(g("annot_peak", c) + g("annot_gapfill", c) >= 50),
                       sum(g("annot_peak", c) + g("noannot_peak", c) >= 50), sum(100 - g("missing", c) >= 50))
  al <- cnt("all"); c1 <- cnt("C1"); c5 <- cnt("C5")
  other <- r$false_annot_peak + r$false_annot_gapfill + r$false_noannot_peak + r$false_noannot_gapfill
  A <- c(A, paste0("<tr><td>", nm[i], "</td>", td(c(f0(r$features), paste0(round(r$explained_signal_pct), "%"), r$run_minutes,
      al[1], al[3], c1[1], c1[2], c1[3], c5[1], c5[2], c5[3],
      io[, sum(annot_peak + noannot_peak >= 50)], io[, sum(100 - missing >= 50)], r$ions_in_main_group,
      r$duplicate_features, r$merged_clusters, r$clusters_no_feature, paste0(round(other), "%"))), "</tr>"))
  cum <- 0; v <- c()
  for (o in c("annot_peak", "annot_gapfill", "noannot_peak", "noannot_gapfill")) {
    cum <- cum + sapply(paste0("main_", o, "_C", 1:5), function(cc) r[[cc]]); v <- c(v, paste0(round(cum), "%")) }
  B <- c(B, paste0("<tr><td>", nm[i], "</td>", td(v), "</tr>"))
}
C5h <- paste0("<th>", paste0("C", 1:5), "</th>", collapse = "")
cat('<table>\n<tr><th rowspan="2">Run</th><th colspan="3">Size</th><th colspan="2">Standards, all concentrations (of 21)</th><th colspan="3">Standards at C1 (of 21)</th><th colspan="3">Standards at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th colspan="3">Truth-list clusters (of 100)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>\n',
    '<tr><th>Features</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th><th>Duplicate features</th><th>Merged into a neighbour</th><th>No feature</th></tr>\n',
    paste(A, collapse = "\n"), "\n</table>\n\n", sep = "")
cat('<table>\n<tr><th rowspan="2">Run</th><th colspan="5">Annotated (peak picking)</th><th colspan="5">+ Annotated (gap filling)</th><th colspan="5">+ Detected, not annotated (peak picking)</th><th colspan="5">+ Detected, not annotated (gap filling)</th></tr>\n<tr>',
    C5h, C5h, C5h, C5h, "</tr>\n", paste(B, collapse = "\n"), "\n</table>\n", sep = "")
