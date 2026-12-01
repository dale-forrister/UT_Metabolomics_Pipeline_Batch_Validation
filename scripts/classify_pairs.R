#!/usr/bin/env Rscript
################################################################################
# classify_pairs.R
# Every pair of mzmine rows with the same m/z (5 ppm / 0.001 Da) and row RT within 0.5 min,
# classified from where each row's peaks sit injection by injection (DETECTED only):
#
#   separate peaks  both rows are detected in the same injections (>= 3) and the peak of row a
#                   is always on the same side of the peak of row b (>= 80% of those
#                   injections): two real peaks, e.g. isomers. Keep both.
#   swapped peaks   both rows detected in the same injections (>= 3), but which row holds the
#                   earlier peak flips (minority side >= 20%): two real peaks the aligner
#                   assigns inconsistently, so each row is a mixture. Fix: tighter alignment.
#   split peak      both rows detected in the same injections (>= 3), always in the same order,
#                   at the same median RT (<= 0.05 min apart) and within 0.1 min of each other
#                   in each injection: the resolver cut one peak into two pieces. Fix: resolver
#                   (or sum the two rows).
#   duplicate       otherwise, the median RT of the two rows' detections is within 0.05 min:
#                   one peak split over two rows - by drift, or because a neighbouring junk peak
#                   took the row in some injections. Fix: merge the rows.
#   drift split     the two rows are (almost) never detected in the same injection (co-detected
#                   <= 10% of the smaller row, both rows >= 5 detections) and their median RTs
#                   differ: one compound whose RT drifted, early injections on one row and late
#                   ones on the other. Fix: wider alignment tolerance, or merge the rows.
#   unclear         anything else (mostly rows detected in few injections).
#
# Usage: Rscript scripts/classify_pairs.R <full_feature_table.csv> <out.csv>
################################################################################

suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); ff <- a[1]
TL <- fread("config/expected_features.csv")[as.logical(keep) == TRUE]
tol <- function(m) pmax(m * 5e-6, 0.001)

hdr <- names(fread(ff, nrows = 0)); st <- grep(":feature_state$", hdr, value = TRUE); rc <- sub("feature_state$", "rt", st)
f <- fread(ff, select = c("id", "mz", "rt", st, rc), colClasses = "character")
files <- sub("^datafile:(.*):feature_state$", "\\1", st)
smp <- grepl("^S[12]_", files)
S <- as.matrix(f[, ..st]) == "DETECTED"; S[is.na(S)] <- FALSE
R <- suppressWarnings(matrix(as.numeric(as.matrix(f[, ..rc])), nrow(f))); R[!S] <- NA; R <- R[, smp]
ft <- f[, .(id = as.integer(id), mz = as.numeric(mz), rt = as.numeric(rt))]
med <- apply(R, 1, median, na.rm = TRUE); ndet <- rowSums(!is.na(R))

o <- order(ft$mz); pr <- list()
for (i in seq_along(o)[-length(o)]) {
  j <- i + 1
  while (j <= length(o) && ft$mz[o[j]] - ft$mz[o[i]] <= tol(ft$mz[o[i]])) {
    if (abs(ft$rt[o[j]] - ft$rt[o[i]]) <= 0.5) pr[[length(pr) + 1]] <- c(o[i], o[j])
    j <- j + 1
  }
}
pr <- as.data.table(do.call(rbind, pr)); setnames(pr, c("a", "b"))
pr[, c("co", "flip", "med_gap", "inj_gap") := {
  d <- R[a, ] - R[b, ]                       # per injection, only where both detected
  co <- rowSums(!is.na(d)); pos <- rowSums(d > 0, na.rm = TRUE); neg <- rowSums(d < 0, na.rm = TRUE)
  list(co, ifelse(co > 0, pmin(pos, neg) / co, NA_real_), abs(med[a] - med[b]), apply(abs(d), 1, median, na.rm = TRUE))
}]
pr[, kind := fcase(co >= 3 & flip >= 0.2, "swapped peaks",
                   co >= 3 & flip < 0.2 & med_gap > 0.05, "separate peaks",
                   co >= 3 & flip < 0.2 & inj_gap <= 0.1, "split peak",
                   med_gap <= 0.05, "duplicate",
                   co <= 0.1 * pmin(ndet[a], ndet[b]) & pmin(ndet[a], ndet[b]) >= 5, "drift split",
                   default = "unclear")]
pr[, `:=`(id_a = ft$id[a], id_b = ft$id[b], mz = round(ft$mz[a], 4), rt_a = round(ft$rt[a], 3), rt_b = round(ft$rt[b], 3),
          drt = round(abs(ft$rt[a] - ft$rt[b]), 3), med_a = round(med[a], 3), med_b = round(med[b], 3),
          det_a = ndet[a], det_b = ndet[b], med_gap = round(med_gap, 3), flip = round(flip, 2), inj_gap = round(inj_gap, 3))]
pr[, standard := vapply(seq_len(.N), function(k) {
  hit <- TL[abs(mz - pr$mz[k]) <= tol(pr$mz[k]) & (abs(rt - pr$rt_a[k]) <= 0.5 | abs(rt - pr$rt_b[k]) <= 0.5), paste0(compound, " ", ion)]
  paste(sort(unique(hit[nzchar(trimws(hit))])), collapse = " + ")
}, "")]
out <- pr[, .(kind, standard, id_a, id_b, mz, rt_a, rt_b, drt, med_a, med_b, med_gap, det_a, det_b, co, flip, inj_gap)]
fwrite(out[order(kind, drt)], a[2])
cat(basename(ff), "\n"); print(dcast(out, kind ~ cut(drt, c(0, 0.1, 0.2, 0.3, 0.5), include.lowest = TRUE), fun.aggregate = length))
cat("on truth-list features:\n"); print(out[nzchar(standard), .N, by = kind])
