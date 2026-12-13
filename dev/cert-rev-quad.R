# Reviewer of lane cert: search for a fit that warns frmtmb_quad_unsettled
# ("the estimate is not the maximum") while fit$cert$level is "certified".
#   Rscript dev/cert-rev-quad.R
.libPaths(c("C:/Users/adf44/source/r/wt-cert-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
lab <- function(x) {
  r <- ns$cert_reason(x)
  paste0(class(x)[1L], if (length(r)) paste0("{", paste(r, collapse = "+"), "}"))
}
grab <- function(expr) {
  w <- character(0)
  v <- tryCatch(withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, lab(x)); invokeRestart("muffleWarning")
  }, message = function(x) invokeRestart("muffleMessage")),
  error = function(e) e)
  list(value = v, w = w)
}
quad_nest_mk <- function(seed, n_s, ncl, nr, sd_a, sd_i, gen) {
  set.seed(seed)
  d <- do.call(rbind, lapply(seq_len(n_s), function(s) {
    do.call(rbind, lapply(seq_len(ncl[(s - 1) %% length(ncl) + 1]),
                          function(c) {
      k <- nr[sample.int(length(nr), 1)]
      data.frame(school = s, cls = c, x = rnorm(k))
    }))
  }))
  d$school <- factor(d$school)
  d$cls_uni <- factor(paste0(d$school, "_", d$cls))
  ua <- rnorm(nlevels(d$school), 0, sd_a)
  ui <- rnorm(nlevels(d$cls_uni), 0, sd_i)
  d$ua <- ua[d$school]
  d$ui <- ui[d$cls_uni]
  gen(d)
}
t0 <- proc.time()[["elapsed"]]
for (slope in c(4, 2)) for (seed in 20261100 + 1:10) {
  if (proc.time()[["elapsed"]] - t0 > 480) break
  d <- quad_nest_mk(seed, 10, c(2, 3), c(2, 3), 0.5, 0.5, function(d) {
    d$y <- as.integer(slope * d$x + d$ua + d$ui +
                        stats::rlogis(nrow(d), scale = 0.3) > 0)
    d
  })
  r <- grab(frm(bf(y ~ x + (1 | school/cls_uni)) + bernoulli(), data = d,
                quadrature = TRUE))
  f <- r$value
  cat(sprintf("slope %g seed %d level %s settled %s w=[%s]\n", slope, seed,
              if (inherits(f, "error")) paste("ERROR", conditionMessage(f))
              else f$cert$level,
              if (inherits(f, "error")) NA else format(f$quad_nested$settled),
              paste(r$w, collapse = " ")))
}
cat("DONE\n")
