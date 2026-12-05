# Lane cox, item 1: frmtmb.survival's cox() baseline basis against brms's
# standata() (Zbhaz, Zcbhaz and the knots), on a set of designs.
#   Rscript dev/cox-probe-basis.R <arm>
# arm "after" (wt-cox-lib + brms 2.24.0), "before" (rellib-r25 + brms
# 2.24.0), "b223" (wt-cox-lib + brms 2.23.0). Seeds are in each design.
local({
arm <- commandArgs(trailingOnly = TRUE)[1]
LIB <- "C:/Users/adf44/source/r/wt-cox-lib"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(switch(arm, after = c(LIB, UP, REL, USR),
                 before = c(UP, REL, USR), b223 = c(LIB, REL, USR)))
suppressMessages({
  library(frmtmb)
  library(frmtmb.survival)
})
cat("lib: arm=", arm, " frmtmb ", format(packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "; frmtmb.survival ",
    format(packageVersion("frmtmb.survival")), " ",
    dirname(find.package("frmtmb.survival")), "; brms ",
    format(packageVersion("brms")), " ", dirname(find.package("brms")),
    "\n", sep = "")

bhaz_data <- function(seed = 11, n = 200) {
  set.seed(seed)
  x <- stats::rnorm(n)
  tt <- stats::rexp(n, exp(-0.5 + 0.7 * x))
  ct <- stats::rexp(n, 0.2)
  data.frame(time = pmin(tt, ct), cens = as.numeric(tt > ct), x = x)
}
heavy <- function(seed = 31, n = 200) {
  # about 85 percent right censored
  set.seed(seed)
  x <- stats::rnorm(n)
  tt <- stats::rexp(n, exp(-2 + 0.7 * x))
  ct <- stats::rexp(n, 1)
  data.frame(time = pmin(tt, ct), cens = as.numeric(tt > ct), x = x)
}
beyond <- function(seed = 1234) {
  # brms 2.24.0's own test design: censoring far beyond the last event
  set.seed(seed)
  data.frame(time = c(stats::rexp(80), rep(1000, 20)),
             cens = c(rep(0, 80), rep(1, 20)), x = stats::rnorm(100))
}
ties <- function(seed = 32, n = 200) {
  d <- bhaz_data(seed, n)
  d$time <- pmax(round(d$time * 2) / 2, 0.5)
  d
}
mixed <- function(seed = 33, n = 200) {
  # right, left and interval censoring beside exact events
  d <- bhaz_data(seed, n)
  set.seed(seed + 1)
  k <- sample(c("none", "right", "left", "interval"), n, replace = TRUE,
              prob = c(0.4, 0.3, 0.15, 0.15))
  d$cc <- k
  d$t2 <- ifelse(k == "interval", d$time * 1.5, NA)
  d
}
allcens <- function(seed = 34) {
  d <- bhaz_data(seed)
  d$cens <- 1
  d
}
designs <- list(
  list("bhaz18 df6", bhaz_data(18), "time | cens(cens) + bhaz(df = 6)"),
  list("bhaz18 knots+bk", bhaz_data(18),
       "time | cens(cens) + bhaz(knots = c(0.5, 1.1), Boundary.knots = c(0, 16))"),
  list("bhaz18 deg2 noint", bhaz_data(18),
       "time | cens(cens) + bhaz(df = 5, degree = 2, intercept = FALSE)"),
  list("bhaz18 default", bhaz_data(18), "time | cens(cens)"),
  list("bhaz18 no cens", bhaz_data(18), "time"),
  list("heavy default", heavy(), "time | cens(cens)"),
  list("heavy df8", heavy(), "time | cens(cens) + bhaz(df = 8)"),
  list("beyond df8", beyond(), "time | cens(cens) + bhaz(df = 8)"),
  list("beyond default", beyond(), "time | cens(cens)"),
  list("ties default", ties(), "time | cens(cens)"),
  list("ties df7", ties(), "time | cens(cens) + bhaz(df = 7)"),
  list("bhaz18 bk wide", bhaz_data(18),
       "time | cens(cens) + bhaz(Boundary.knots = c(0, 40))"),
  list("bhaz18 bk range", bhaz_data(18),
       "time | cens(cens) + bhaz(Boundary.knots = c(0.001, 31))"),
  # brms reads bhaz()'s arguments from the deparsed formula, so a
  # literal keeps 15 significant digits; times rounded to 6 decimals
  # make the range exact in both
  list("bk range rounded", local({
    d <- bhaz_data(18)
    d$time <- round(d$time, 6)
    d
  }), "time | cens(cens)"),
  list("bk at min event rounded", local({
    d <- bhaz_data(18)
    d$time <- round(d$time, 6)
    d$cens[which.min(d$time)] <- 0
    d$cens[which.max(d$time)] <- 0
    d
  }), "time | cens(cens)"),
  list("mixed cens", mixed(), "time | cens(cc, t2)"),
  list("all censored", allcens(), "time | cens(cens)")
)
for (dz in designs) {
  lab <- dz[[1]]
  dd <- dz[[2]]
  fo <- stats::as.formula(paste(dz[[3]], "~ x"))
  if (lab == "bhaz18 bk range") {
    # Boundary.knots exactly at the observed range, written as literals
    bk <- range(dd$time)
    fo <- stats::as.formula(paste(
      "time | cens(cens) + bhaz(Boundary.knots = c(", sprintf("%.17g", bk[1]),
      ",", sprintf("%.17g", bk[2]), ")) ~ x"))
  }
  if (grepl(" rounded$", lab)) {
    bk <- range(dd$time)
    fo <- stats::as.formula(paste0(
      dz[[3]], " + bhaz(Boundary.knots = c(", sprintf("%.15g", bk[1]), ", ",
      sprintf("%.15g", bk[2]), ")) ~ x"))
  }
  bw <- character(0)
  sd <- withCallingHandlers(
    tryCatch(brms::standata(brms::bf(fo), data = dd, family = brms::cox()),
             error = function(e) e),
    warning = function(w) {
      bw <<- c(bw, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  fw <- character(0)
  fr <- withCallingHandlers(
    tryCatch(frm(bf(fo), family = cox(), data = dd, dry_run = "frame"),
             error = function(e) e),
    warning = function(w) {
      fw <<- c(fw, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  ne <- if (is.null(dd$cens)) nrow(dd) else
    if (!is.null(dd$cc)) sum(dd$cc == "none") else sum(dd$cens == 0)
  cat(sprintf("== %s: n=%d events=%d\n", lab, nrow(dd), ne))
  if (length(bw)) cat("  brms warning: ", substr(bw[1], 1, 70), "\n")
  if (length(fw)) cat("  frmtmb warning: ", substr(fw[1], 1, 70), "\n")
  if (inherits(sd, "error")) {
    cat("  brms error: ", conditionMessage(sd), "\n")
    next
  }
  if (inherits(fr, "error")) {
    cat("  frmtmb error: ", conditionMessage(fr), "\n")
    next
  }
  av <- fr$aterm_values$time
  sp <- av$bhaz_spec
  bk <- attr(sd$Zbhaz, "knots")
  bb <- attr(sd$Zbhaz, "Boundary.knots")
  cat(sprintf("  brms knots: %s | boundary: %s\n",
              paste(signif(bk, 7), collapse = " "),
              paste(signif(bb, 7), collapse = " ")))
  cat(sprintf("  frm  knots: %s | boundary: %s\n",
              paste(signif(sp$internal, 7), collapse = " "),
              paste(signif(sp$boundary, 7), collapse = " ")))
  kn_rel <- if (length(bk) == length(sp$internal) && length(bk)) {
    max(abs(sp$internal - bk)) / max(abs(bk))
  } else if (!length(bk) && !length(sp$internal)) 0 else NA
  cat(sprintf("  knots rel diff %.3g, boundary rel diff %.3g\n", kn_rel,
              max(abs(sp$boundary - bb)) / max(abs(bb))))
  for (nm in c("Zbhaz", "Zcbhaz")) {
    ref <- matrix(as.numeric(sd[[nm]]), nrow(sd[[nm]]))
    if (!identical(dim(av[[nm]]), dim(ref))) {
      cat(sprintf("  %s dim frm %s brms %s\n", nm,
                  paste(dim(av[[nm]]), collapse = "x"),
                  paste(dim(ref), collapse = "x")))
      next
    }
    d <- max(abs(av[[nm]] - ref))
    cat(sprintf("  %s max abs diff %.3g, in eps*max|ref| units %.3g\n", nm,
                d, d / (.Machine$double.eps * max(abs(ref)))))
  }
}
cat("DONE\n")
})
