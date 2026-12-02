# Lane ordmix fix round 1: dev/reviews/ordmix-rv-survey.R, the review's
# base log against the fix build's. Counts as the review gives them.
#   Rscript dev/ordmix-r86-rvsurvey.R [lane dir]
rd <- function(f) utils::read.delim(f, stringsAsFactors = FALSE)
b <- rd("dev/rel086-log/kt/ordmix-out/rv/survey-base.tsv")
ld <- commandArgs(TRUE)[1]
if (is.na(ld)) ld <- "dev/rel086-log/kt/ordmix-out/rv"
l <- rd(file.path(ld, "survey-lane.tsv"))
k <- function(x) paste(x$case, x$seed)
l <- l[match(k(b), k(l)), ]
stopifnot(identical(k(b), k(l)))
d <- l$ll - b$ll
wb <- !(b$warn %in% c("", "-", NA))
wl <- !(l$warn %in% c("", "-", NA))
cat("fits", nrow(b), "mean weight", signif(mean(b$meanw), 6),
    "| warn base", sum(wb), "lane", sum(wl), "| lane warns, base silent",
    sum(wl & !wb), "\n")
cat("lane ll below base by >1e-4:", sum(d < -1e-4), "; above by >1e-4:",
    sum(d > 1e-4), "; d from", signif(min(d), 4), "to", signif(max(d), 4),
    "\n")
cat("headroom >1e-3: base", sum(b$headroom > 1e-3, na.rm = TRUE), "lane",
    sum(l$headroom > 1e-3, na.rm = TRUE), "| lane headroom larger on",
    sum(l$headroom > b$headroom, na.rm = TRUE), "of", nrow(b), "\n")
cat("median headroom: base", signif(median(b$headroom, na.rm = TRUE), 3),
    "lane", signif(median(l$headroom, na.rm = TRUE), 3), "\n")
print(data.frame(case = b$case, seed = b$seed, d = signif(d, 3),
                 hb = signif(b$headroom, 3), hl = signif(l$headroom, 3),
                 wb = b$warn, wl = l$warn, ev_b = b$evals, ev_l = l$evals),
      row.names = FALSE)
