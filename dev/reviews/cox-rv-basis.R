# Reviewer of lane cox: frmtmb.survival's cox() baseline basis against brms
# 2.24.0's standata() on designs the lane did not use.
#   Rscript dev/reviews/cox-rv-basis.R
# Libraries: wt-cox-lib (lane), uplib-r87 (brms 2.24.0), rellib-r25, user.
local({
LIB <- "C:/Users/adf44/source/r/wt-cox-lib"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(c(LIB, UP, REL, USR))
suppressMessages({
  library(frmtmb)
  library(frmtmb.survival)
})
cat("lib: frmtmb ", format(packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "; frmtmb.survival ",
    format(packageVersion("frmtmb.survival")), " ",
    dirname(find.package("frmtmb.survival")), "; brms ",
    format(packageVersion("brms")), " ", dirname(find.package("brms")),
    "; splines2 ", format(packageVersion("splines2")), "\n", sep = "")

base <- function(seed, n = 200, rate_c = 0.2) {
  set.seed(seed)
  x <- stats::rnorm(n)
  tt <- stats::rexp(n, exp(-0.5 + 0.7 * x))
  ct <- stats::rexp(n, rate_c)
  data.frame(time = pmin(tt, ct), cens = as.numeric(tt > ct), x = x)
}
d_left <- local({
  d <- base(41); set.seed(42)
  k <- sample(c("none", "right", "left"), nrow(d), TRUE, c(.5, .3, .2))
  d$cc <- k; d
})
d_int_in <- local({
  # interval upper bounds all below the largest time: no widening
  d <- base(43); set.seed(44)
  k <- sample(c("none", "right", "interval"), nrow(d), TRUE, c(.5, .3, .2))
  d$cc <- k
  d$t2 <- ifelse(k == "interval", pmin(d$time * 1.3, max(d$time) * 0.9), NA)
  d$t2 <- ifelse(k == "interval" & d$t2 <= d$time, d$time * 1.01, d$t2)
  d
})
d_int_out <- local({
  d <- base(45); set.seed(46)
  k <- sample(c("none", "interval"), nrow(d), TRUE, c(.6, .4))
  d$cc <- k
  d$t2 <- ifelse(k == "interval", d$time * 2, NA)
  d
})
d_w <- local({ d <- base(47); set.seed(48); d$w <- stats::runif(nrow(d), 0.2, 3); d })
d_w0 <- local({
  d <- base(49); set.seed(50); d$w <- stats::rgamma(nrow(d), 2)
  # zero weights on the latest event rows: do they still set knots?
  ev <- which(d$cens == 0)
  d$w[ev[order(-d$time[ev])][1:20]] <- 0
  d
})
d_na <- local({
  d <- base(51)
  d$x[order(d$time)[c(3, 50, 90, 120)]] <- NA    # NA predictors on events
  d$time[7] <- NA
  d$cens[c(11, 12)] <- NA
  d
})
d_one <- local({ d <- base(52, 60); d$cens <- 1; d$cens[17] <- 0; d })
d_two <- local({ d <- base(53, 60); d$cens <- 1; d$cens[c(5, 40)] <- 0; d })
d_tied3 <- local({
  d <- base(54, 80); d$cens <- 1
  i <- c(3, 9, 30); d$time[i] <- 1.7; d$cens[i] <- 0; d
})
d_big <- base(55, 100000, 0.4)
d_fewev <- local({
  d <- base(56, 120); d$cens <- 1
  d$cens[c(2, 8, 15, 33, 61, 99)] <- 0; d
})
d_lgl <- local({ d <- base(57); d$cl <- d$cens == 1; d })
d_chr <- local({ d <- base(58); d$cs <- ifelse(d$cens == 1, "right", "none"); d })
d_tie79 <- local({
  # cox-rv-ties2.R seed 79: splines2's quantiles of tied events differ by
  # an ulp, so splines2 keeps (unsorted) knots and frmtmb spaces evenly
  set.seed(79)
  n <- sample(c(10, 15, 20, 30, 40, 60, 100), 1)
  k <- sample(2:8, 1)
  vals <- round(stats::runif(k, 0.1, 9), 1)
  ev <- sample(vals, n, replace = TRUE, prob = stats::runif(k))
  y <- c(ev, round(stats::runif(n, 0.1, 12), 1))
  df <- sample(5:12, 1)
  stopifnot(df == 8)
  set.seed(1)
  data.frame(time = y, cens = rep(c(0, 1), each = n), x = stats::rnorm(2 * n))
})
d_lung <- local({
  l <- survival::lung
  data.frame(time = l$time, cens = as.numeric(l$status == 1), x = l$age)
})
d_vet <- local({
  v <- survival::veteran
  data.frame(time = v$time, cens = as.numeric(v$status == 0), x = v$karno)
})
d_trunc <- local({
  d <- base(59); d$entry <- d$time * 0.3; d
})

designs <- list(
  list("left cens default", d_left, "time | cens(cc) ~ x"),
  list("left cens df8", d_left, "time | cens(cc) + bhaz(df = 8) ~ x"),
  list("interval inside range df7", d_int_in, "time | cens(cc, t2) + bhaz(df = 7) ~ x"),
  list("interval beyond range df7", d_int_out, "time | cens(cc, t2) + bhaz(df = 7) ~ x"),
  list("weights df7", d_w, "time | cens(cens) + weights(w) + bhaz(df = 7) ~ x"),
  list("weights with zeros df7", d_w0, "time | cens(cens) + weights(w) + bhaz(df = 7) ~ x"),
  list("NA rows df7", d_na, "time | cens(cens) + bhaz(df = 7) ~ x"),
  list("one event default", d_one, "time | cens(cens) ~ x"),
  list("one event df7", d_one, "time | cens(cens) + bhaz(df = 7) ~ x"),
  list("two events default", d_two, "time | cens(cens) ~ x"),
  list("two events df7", d_two, "time | cens(cens) + bhaz(df = 7) ~ x"),
  list("three tied events default", d_tied3, "time | cens(cens) ~ x"),
  list("three tied events df6", d_tied3, "time | cens(cens) + bhaz(df = 6) ~ x"),
  list("n=1e5 df9", d_big, "time | cens(cens) + bhaz(df = 9) ~ x"),
  list("df at minimum (4)", base(60), "time | cens(cens) + bhaz(df = 4) ~ x"),
  list("df3 deg2 noint min", base(60), "time | cens(cens) + bhaz(df = 2, degree = 2, intercept = FALSE) ~ x"),
  list("6 events, df 12 (> events)", d_fewev, "time | cens(cens) + bhaz(df = 12) ~ x"),
  list("Boundary.knots inside data", base(61), "time | cens(cens) + bhaz(Boundary.knots = c(0.5, 4)) ~ x"),
  list("cens logical", d_lgl, "time | cens(cl) + bhaz(df = 7) ~ x"),
  list("cens character", d_chr, "time | cens(cs) + bhaz(df = 7) ~ x"),
  list("ulp-tied events (ties2 seed 79) df8", d_tie79, "time | cens(cens) + bhaz(df = 8) ~ x"),
  list("lung default", d_lung, "time | cens(cens) ~ x"),
  list("lung df10", d_lung, "time | cens(cens) + bhaz(df = 10) ~ x"),
  list("veteran df8", d_vet, "time | cens(cens) + bhaz(df = 8) ~ x"),
  list("delayed entry trunc(lb) df7", d_trunc, "time | cens(cens) + trunc(lb = entry) + bhaz(df = 7) ~ x"),
  list("nl df7", base(62), "nl")
)
cap <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
    })
  list(v = v, w = w)
}
for (dz in designs) {
  lab <- dz[[1]]; dd <- dz[[2]]
  if (dz[[3]] == "nl") {
    fo <- brms::bf(time | cens(cens) + bhaz(df = 7) ~ a0 + a1 * x,
                   a0 + a1 ~ 1, nl = TRUE)
    ffo <- bf(time | cens(cens) + bhaz(df = 7) ~ a0 + a1 * x,
              a0 + a1 ~ 1, nl = TRUE)
  } else {
    fo <- brms::bf(stats::as.formula(dz[[3]]))
    ffo <- bf(stats::as.formula(dz[[3]]))
  }
  t0 <- proc.time()[["elapsed"]]
  sd <- cap(brms::standata(fo, data = dd, family = brms::cox()))
  t1 <- proc.time()[["elapsed"]]
  fr <- cap(frm(ffo, family = cox(), data = dd, dry_run = "frame"))
  t2 <- proc.time()[["elapsed"]]
  cat(sprintf("== %s (brms %.1fs, frmtmb %.1fs)\n", lab, t1 - t0, t2 - t1))
  for (w in unique(sd$w)) cat("  brms warning: ", substr(w, 1, 110), "\n")
  for (w in unique(fr$w)) cat("  frmtmb warning: ", substr(w, 1, 110), "\n")
  if (inherits(sd$v, "error")) cat("  brms error: ", substr(conditionMessage(sd$v), 1, 160), "\n")
  if (inherits(fr$v, "error")) cat("  frmtmb error: ", substr(conditionMessage(fr$v), 1, 200), "\n")
  if (inherits(sd$v, "error") || inherits(fr$v, "error")) next
  s <- sd$v
  av <- fr$v$aterm_values$time
  sp <- av$bhaz_spec
  bk <- as.numeric(attr(s$Zbhaz, "knots")); bb <- as.numeric(attr(s$Zbhaz, "Boundary.knots"))
  cat(sprintf("  rows brms %d frmtmb %d\n", nrow(s$Zbhaz), nrow(av$Zbhaz)))
  cat(sprintf("  brms knots: %s | boundary: %s\n",
              paste(sprintf("%.10g", bk), collapse = " "), paste(sprintf("%.10g", bb), collapse = " ")))
  cat(sprintf("  frm  knots: %s | boundary: %s\n",
              paste(sprintf("%.10g", sp$internal), collapse = " "),
              paste(sprintf("%.10g", sp$boundary), collapse = " ")))
  kn <- if (length(bk) == length(sp$internal)) {
    if (length(bk)) max(abs(sp$internal - bk)) / max(abs(bb)) else 0
  } else NA
  cat(sprintf("  knots |diff|/max(bk) %.3g (identical %s), boundary rel diff %.3g\n", kn,
              identical(bk, as.numeric(sp$internal)), max(abs(sp$boundary - bb)) / max(abs(bb))))
  for (nm in c("Zbhaz", "Zcbhaz")) {
    ref <- matrix(as.numeric(s[[nm]]), nrow(s[[nm]]))
    if (!identical(dim(av[[nm]]), dim(ref))) {
      cat(sprintf("  %s dim frm %s brms %s\n", nm, paste(dim(av[[nm]]), collapse = "x"),
                  paste(dim(ref), collapse = "x")))
      next
    }
    d <- max(abs(av[[nm]] - ref))
    cat(sprintf("  %s max abs diff %.3g = %.3g eps*max|ref|; brms min %.3g\n", nm, d,
                d / (.Machine$double.eps * max(abs(ref))), min(ref)))
  }
}
cat("DONE\n")
})
