# Lane startchk, step 0: summary of dev/startchk-out/s0/*.tsv per case.
#   bash dev/fitcorpus/rscript.sh dev/startchk-s0-sum.R > dev/startchk-out/s0-sum.log
fs <- list.files("dev/startchk-out/s0", "[.]tsv$", full.names = TRUE)
r <- do.call(rbind, lapply(fs, function(f) {
  x <- utils::read.delim(f, stringsAsFactors = FALSE)
  for (c in c("m_ad_ratio", "m_rich_asym", "m_rich_ratio", "m_fnh_ratio",
              "m_line_p1", "m_line_m1", "f_rich_asym", "B_level", "B_status",
              "m_hsrc"))
    if (is.null(x[[c]])) x[[c]] <- NA
  x[, c("id", "k", "nrand", "moved", "m_hsrc", "m_ad_ratio", "m_rich_asym",
        "m_rich_ratio", "m_fnh_ratio", "m_line_p1", "m_line_m1",
        "f_rich_asym", "B_status", "B_level")]
}))
rg <- function(v) {
  v <- v[is.finite(v) | is.infinite(v)]
  if (!length(v)) return("NA")
  if (length(unique(signif(v, 2))) == 1L) return(format(signif(v[1], 2)))
  paste(format(signif(min(v), 2)), "to", format(signif(max(v), 2)))
}
m <- r[r$moved %in% TRUE, ]
out <- do.call(rbind, lapply(split(m, m$id), function(x) data.frame(
  id = x$id[1], moved = nrow(x), nrand = x$nrand[1],
  hess = paste(unique(x$m_hsrc), collapse = "/"),
  ad_ratio = rg(x$m_ad_ratio),
  rich_asym = rg(x$m_rich_asym), rich_ratio = rg(x$m_rich_ratio),
  fnh_ratio = rg(x$m_fnh_ratio),
  line_min = rg(pmin(x$m_line_p1, x$m_line_m1)),
  asym_at_frm = rg(x$f_rich_asym),
  routeB = paste(names(table(ifelse(x$B_status == "fit", x$B_level,
                                    "error"))),
                 table(ifelse(x$B_status == "fit", x$B_level, "error")),
                 collapse = " "))))
cat("draws read:", nrow(r), " moved:", nrow(m), "\n")
print(out, row.names = FALSE, right = FALSE)
cat("STARTCHK S0 SUM DONE\n")
