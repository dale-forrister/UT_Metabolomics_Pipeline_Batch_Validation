#!/usr/bin/env Rscript
# blank_diag.R
# Where the signal of a run comes from (diagnostic for README section 10, not a score), from
# mzmine's outputs of ONE run WITHOUT blank subtraction (mzmine drops the blank injections from
# the subtracted feature list, so only an "off" run has them):
#   every row is put in the first group that applies:
#     standards        a truth-list cluster (score_sweep.R <run>_clusters.csv) or a member of a
#                      compound group annotated as a standard (as score_sweep.R "explained")
#     in a blank       detected in >= 1 of the blank injections
#     both cocktails   not in a blank, detected in >= 5% of the S1 AND >= 5% of the S2 injections
#     one cocktail     detected in >= 5% of the injections of one cocktail only
#     rare             the rest (< 5% of the injections of either cocktail)
#   signal = summed DETECTED height over the cocktail injections
# Outputs (docs/blanks/): signal_groups.csv, blank_ratio.png; numbers printed for the README.
# Usage: Rscript scripts/blank_diag.R <run_dir> <results_dir>
suppressMessages({library(data.table); library(ggplot2)})
a <- commandArgs(TRUE); rd <- a[1]; res <- a[2]; lab <- basename(rd)
ft <- fread(file.path(rd, paste0(lab, "_full_feature_table.csv")), colClasses = "character")
st <- grep(":feature_state$", names(ft), value = TRUE)
blk <- st[grepl("BLK", st)]; s1 <- st[grepl("datafile:S1_C", st)]; s2 <- st[grepl("datafile:S2_C", st)]
if (!length(blk)) stop("no blank injections in this feature table: use a run without blank subtraction")
H <- function(cols) { M <- matrix(suppressWarnings(as.numeric(as.matrix(ft[, sub("feature_state$", "height", cols), with = FALSE]))), nrow(ft))
  D <- as.matrix(ft[, ..cols]) == "DETECTED"; M[!D | is.na(D)] <- 0; M }
HB <- H(blk); H1 <- H(s1); H2 <- H(s2)
id <- as.integer(ft$id); rt <- as.numeric(ft$rt); mz <- as.numeric(ft$mz)
sig <- rowSums(H1) + rowSums(H2)
# standards: truth-list cluster features + compound groups annotated as a standard
cl <- fread(file.path(res, paste0(lab, "_clusters.csv")))
cl_ids <- as.integer(unlist(strsplit(cl$feature_ids[nzchar(cl$feature_ids)], ";")))
cp <- fread(file.path(rd, paste0(lab, "_compounds.csv")), select = c("compound_id", "compound_members_json"))
cg <- cp[, { m <- jsonlite::fromJSON(gsub('""', '"', compound_members_json))$members; .(id = as.integer(m$id)) }, by = compound_id]
ann <- fread(file.path(rd, paste0(lab, "_annotations.csv")))[method == "spectral_library_annotation"]
std_groups <- unique(cg[id %in% ann$id, compound_id])
std_rows <- union(cl_ids, cg[compound_id %in% std_groups, id])
f1 <- rowMeans(H1 > 0); f2 <- rowMeans(H2 > 0); inblank <- rowSums(HB > 0) > 0
grp <- fifelse(id %in% std_rows, "standards",
       fifelse(inblank, "in a blank",
       fifelse(f1 >= 0.05 & f2 >= 0.05, "both cocktails",
       fifelse(f1 >= 0.05 | f2 >= 0.05, "one cocktail", "rare"))))
win <- cut(rt, c(0, 11, 16), labels = c("0-11 min", "11-15 min (wash)"))
dt <- data.table(id, mz, rt, grp, win, sig, inblank, f1, f2, max_sample = pmax(apply(H1, 1, max), apply(H2, 1, max)), max_blank = apply(HB, 1, max))
tot <- sum(dt$sig)
cat(sprintf("%s: %d rows, %d blank injections\n", lab, nrow(dt), length(blk)))
o <- dt[, .(rows = .N, signal_pct = round(100 * sum(sig) / tot, 1)), by = grp]
o2 <- dcast(dt[, .(s = round(100 * sum(sig) / tot, 1)), by = .(grp, win)], grp ~ win, value.var = "s", fill = 0)
print(merge(o, o2, by = "grp")[order(-signal_pct)])
fwrite(merge(o, o2, by = "grp")[order(-signal_pct)], "docs/blanks/signal_groups.csv")
cat("\nall rows detected in a blank (whatever group):", sum(dt$inblank), "rows,", round(100 * sum(dt[inblank == TRUE]$sig) / tot, 1), "% of signal\n")
# ratio of highest sample to highest blank, rows detected in a blank
b <- dt[inblank == TRUE][, ratio := max_sample / max_blank][, kind := fifelse(grp == "standards", "standard (truth list or its compound group)", "other")]
cat("rows in a blank by highest sample / highest blank:\n")
print(b[, .N, by = .(kind, bin = cut(ratio, c(0, 2, 5, 10, 50, Inf), right = FALSE))][order(kind, bin)])
cat("signal of rows in a blank kept at fold change 2/5/10/50 (% of their signal):",
    paste(sapply(c(2, 5, 10, 50), function(f) round(100 * sum(b[ratio >= f]$sig) / sum(b$sig))), collapse = " / "), "\n")
p <- ggplot(b, aes(max_blank, max_sample, colour = kind)) +
  geom_abline(slope = 1, intercept = log10(c(2, 5, 10, 50)), colour = "grey60", linetype = "22", linewidth = 0.3) +
  annotate("text", x = max(b$max_blank) * 0.8, y = max(b$max_blank) * 0.8 * c(2, 5, 10, 50), label = paste0(c(2, 5, 10, 50), "×"),
           hjust = 1, vjust = -0.3, size = 2.6, colour = "grey40") +
  geom_point(size = 1, alpha = 0.6) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c("standard (truth list or its compound group)" = "#d03b3b", other = "#4b93cf"), name = NULL) +
  labs(x = "Highest height in a blank", y = "Highest height in a cocktail injection",
       title = "Rows detected in a blank: highest sample vs highest blank",
       subtitle = "Blank subtraction (maximum feature) keeps a row above the dashed line of its fold change") +
  theme_minimal(base_size = 9) + theme(legend.position = "top", plot.title = element_text(face = "bold"))
ggsave("docs/blanks/blank_ratio.png", p, width = 7, height = 6, dpi = 140, bg = "white")
cat("\nstandards' main ions in the blanks (carryover):\n")
tl <- fread("config/expected_features.csv")[feature_type == "main ion" & as.logical(keep) == TRUE]
cs <- rbindlist(lapply(seq_len(nrow(tl)), function(i) { x <- tl[i]; j <- which(abs(mz - x$mz) / x$mz * 1e6 < 10 & abs(rt - x$rt) < 0.2)
  if (!length(j)) return(NULL); j <- j[which.max(dt$sig[j])]
  data.table(compound = x$compound, blanks_detected = sum(HB[j, ] > 0), max_blank = signif(dt$max_blank[j], 2), max_sample = signif(dt$max_sample[j], 2),
             ratio = round(dt$max_sample[j] / max(dt$max_blank[j], 1))) }))
print(cs[blanks_detected > 0][order(ratio)])

cat("\nsignal by how often the row is detected (all cocktail injections), % of total signal:\n")
dt[, freq := cut((f1 * length(s1) + f2 * length(s2)) / (length(s1) + length(s2)), c(0, .05, .25, .5, 1), include.lowest = TRUE)]
print(dcast(dt[, .(s = round(100 * sum(sig) / tot, 1)), by = .(freq, grp)], freq ~ grp, value.var = "s", fill = 0)[order(freq)])
cat("\nlargest rows in the wash:\n")
print(dt[win == "11-15 min (wash)"][order(-sig)][1:10, .(mz = round(mz, 4), rt = round(rt, 2), grp, signal_pct = round(100 * sig / tot, 1),
      detected_pct = round(100 * (f1 * length(s1) + f2 * length(s2)) / (length(s1) + length(s2))), max_sample = signif(max_sample, 2), max_blank = signif(max_blank, 2))])
