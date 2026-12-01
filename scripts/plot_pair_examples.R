#!/usr/bin/env Rscript
################################################################################
# plot_pair_examples.R
# One example of each kind of same-mass row pair (see classify_pairs.R): for each injection,
# the RT of the peak mzmine detected on row A and on row B, against the injection's run date.
# Shows at a glance whether the two rows hold one peak or two, and how the rows share them.
#
# Usage (from the project root): Rscript scripts/plot_pair_examples.R <out.png>
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
out <- commandArgs(TRUE)[1]
run <- function(x) sprintf("mzmine_out/sweeps/v2_r4_join_rt_tol/v2_r4_join_rt_tol_%s/v2_r4_join_rt_tol_%s", x, x)

EX <- list(
  list(kind = "Separate peaks (keep both)", what = "rosmarinic acid [M+Na]+, Join RT 0.5", run = run("rt0p5_default"), a = 4337, b = 4838),
  list(kind = "Duplicate (merge the rows)", what = "dihydroxycoumarin [M+H]+ 5.2, Join RT 0.5", run = run("rt0p5_default"), a = 1967, b = 2092),
  list(kind = "Drift split (merge the rows)", what = "L-tryptophan [M+H]+, Join RT 0.3", run = run("rt0p3"), a = 1322, b = 1372),
  list(kind = "Swapped peaks (rows are mixtures)", what = "abscisic acid [M+H]+, Join RT 0.75", run = run("rt0p75"), a = 5068, b = 4839)
)

d <- rbindlist(lapply(EX, function(e) {
  ft <- fread(paste0(e$run, "_full_feature_table.csv"), colClasses = "character")[id %in% c(e$a, e$b)]
  md <- fread(paste0(e$run, "_metadata.csv"))[, .(file = filename, run_date = as.POSIXct(run_date, format = "%Y-%m-%dT%H:%M:%S"))]
  m <- melt(ft, id.vars = "id", measure.vars = grep("^datafile:.*:(feature_state|rt)$", names(ft), value = TRUE))
  m[, `:=`(file = sub("^datafile:(.*?\\.mzML):.*$", "\\1", variable), key = sub("^.*:", "", variable))]
  w <- dcast(m, id + file ~ key, value.var = "value")[feature_state == "DETECTED"]
  w <- md[w, on = "file"]
  w[, `:=`(rt = as.numeric(rt), row = ifelse(id == e$a, "row A", "row B"),
           panel = sprintf("%s\n%s (rows F%s / F%s)", e$kind, e$what, e$a, e$b))]
  w
}))
d[, panel := factor(panel, levels = unique(panel))]

p <- ggplot(d, aes(run_date, rt, colour = row, shape = row)) +
  geom_point(size = 2.2, alpha = 0.85, stroke = 0.6) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = c("row A" = "#2a78d6", "row B" = "#eb6834")) +
  scale_shape_manual(values = c("row A" = 16, "row B" = 17)) +
  labs(x = "injection run date", y = "RT of the detected peak (min)", colour = NULL, shape = NULL,
       title = "Two mzmine rows with the same m/z: where each row's peak sits, injection by injection",
       subtitle = paste("One point per injection in which mzmine detected a peak on that row.",
                        "Separate: two RT bands, one colour each. Duplicate: one band, shared by both rows.",
                        "\nDrift split: one band that drifts, early injections on one row and late ones on the other.",
                        "Swapped: two bands, both colours in both bands.")) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), strip.text = element_text(hjust = 0, face = "bold"))
ggsave(out, p, width = 12, height = 8, dpi = 120, bg = "white")
message("-> ", out)
