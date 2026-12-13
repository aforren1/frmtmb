# Lane cert: summary of dev/cert-out/timing.tsv (dev/cert-timing.R).
#   Rscript dev/cert-timing-sum.R
t <- utils::read.delim("dev/cert-out/timing.tsv", stringsAsFactors = FALSE)
t$build <- ifelse(grepl("wt-cert-lib", t$lib), "lane", "base")
t$frm <- pmin(t$frm_a, t$frm_b)
cat("rows", nrow(t), " cases", length(unique(t$id)), "\n")
w <- reshape(t[, c("id", "build", "frm", "frm_a", "frm_b")], idvar = "id",
             timevar = "build", direction = "wide")
cat("summed frm(): base", round(sum(w$frm.base), 3), "s, lane",
    round(sum(w$frm.lane), 3), "s, ratio",
    round(sum(w$frm.lane) / sum(w$frm.base), 4), "\n")
cat("per case lane / base: median", round(median(w$frm.lane / w$frm.base), 4),
    " quartiles", round(quantile(w$frm.lane / w$frm.base, c(0.25, 0.75)), 4), "\n")
cat("timing control frm_a / frm_b, summed: base",
    round(sum(w$frm_a.base) / sum(w$frm_b.base), 4), " lane",
    round(sum(w$frm_a.lane) / sum(w$frm_b.lane), 4), "\n")
cat("control a/b per case, median: base",
    round(median(w$frm_a.base / w$frm_b.base), 4), " lane",
    round(median(w$frm_a.lane / w$frm_b.lane), 4), "\n")
