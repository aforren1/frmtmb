# Item 5: the cost of check_re_structure() on one grouped block that is
# not observation-level, before (the a7d3a6d2 copy of the function and
# olre_confounded(), evaluated in the namespace) and after (the
# installed lane build), interleaved in one process on the same frame.
source("dev/olre-hdr.R")
stopifnot(identical(olre_arm, "after"))
ns <- asNamespace("frmtmb")
base_env <- new.env(parent = ns)
ex <- parse("dev/olre-base/fit.R", keep.source = FALSE)
want <- c("check_re_structure", "olre_confounded")
for (e in ex) {
  if (is.call(e) && identical(e[[1L]], as.name("<-")) &&
      as.character(e[[2L]]) %in% want) eval(e, base_env)
}
stopifnot(all(want %in% ls(base_env)))
ctrl <- frmtmb_control()
for (n in c(1e5, 1e6)) {
  set.seed(1)
  d <- data.frame(x = rnorm(n), g = factor(sample(seq_len(1000), n, TRUE)))
  d$y <- 1 + d$x + rnorm(1000)[d$g] + rnorm(n)
  fr <- suppressWarnings(frm(y ~ x + (1 | g), data = d, dry_run = "frame"))
  spec <- fr$spec
  tb <- ta <- numeric(0)
  for (rep in 1:7) {
    tb <- c(tb, system.time(rb <- base_env$check_re_structure(spec, fr, ctrl))[["elapsed"]])
    ta <- c(ta, system.time(ra <- ns$check_re_structure(spec, fr, ctrl))[["elapsed"]])
  }
  stopifnot(identical(rb, ra))
  cat(sprintf("rows %g: before %s s (median %.3f); after %s s (median %.3f)\n", n,
              paste(sprintf("%.3f", tb), collapse = " "), median(tb),
              paste(sprintf("%.3f", ta), collapse = " "), median(ta)))
  # the cost the move saves: olre_confounded() alone on this block
  lp <- fr$linpreds[[fr$re_blocks[[1]]$components[[1]]$lp_key]]
  to <- vapply(1:5, function(i) system.time(ns$olre_confounded(fr, lp))[["elapsed"]], 0)
  cat(sprintf("rows %g: olre_confounded() alone %s s\n", n,
              paste(sprintf("%.3f", to), collapse = " ")))
  rm(fr, d); gc()
}
