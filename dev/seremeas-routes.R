# Lane seremeas, item 7146: the non-local limit test (jc_limit_extrap())
# runs on fitted()'s expected response only. On the two limit fits of
# test-se-limit.R ("a prediction a limit moves away from the data" and
# "a row inside the data that the limit moves"), ask every other route
# at the rows the limit moves and at rows it does not, and print each
# standard error, beside how far the quantity moves over the level range
# (the limit direction's ends, jc$limit_range).
#   Rscript dev/seremeas-routes.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "arm", arm, "\n")
q <- function(tag, expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) {
    cat("    ", tag, " ERROR: ", conditionMessage(e), "\n", sep = "")
    NULL
  }), warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
show <- function(tag, r, se) {
  cat(sprintf("  %-34s SE %s | warn %d%s\n", tag,
              paste(format(se, digits = 3), collapse = " "), length(r$w),
              if (length(r$w)) paste0(": ", substr(r$w[1], 1, 70)) else ""))
}
# the zi linear predictor at the level range's ends, from the limit
# direction itself
zi_ends <- function(f, nd) {
  jc <- frmtmb:::get_joint_cov(f)
  lr <- jc$limit_range
  om <- frmtmb:::outer_par_map(f)
  p <- f$opt$par
  out <- NULL
  for (e in lr) {
    for (t in e$t) {
      pp <- p
      w <- numeric(length(p))
      w[match(e$pos, seq_along(p))] <- e$w
      b <- numeric(length(p))
      if (length(e$base)) b[match(e$pos, seq_along(p))] <- e$base
      pp <- p + b + w * t
      g <- f
      g$opt$par <- pp
      out <- rbind(out, pp)
    }
  }
  out
}
run <- function(label, f, far, near, hyp) {
  cat("== ", label, " lost [", paste(names(frmtmb:::sdr_of(f)$se_lost),
                                     frmtmb:::sdr_of(f)$se_lost,
                                     collapse = ","), "]\n", sep = "")
  lr <- frmtmb:::get_joint_cov(f)$limit_range
  cat("  limit ranges:", length(lr), " t:",
      paste(vapply(lr, function(e) paste(format(range(e$t), digits = 3),
                                         collapse = ".."), ""),
            collapse = "; "), "\n")
  for (nm in c("far", "near")) {
    nd <- if (nm == "far") far else near
    cat(" rows", nm, ":", paste(apply(nd, 1, paste, collapse = ","),
                                collapse = " | "), "\n")
    r <- q("fitted", stats::fitted(f, newdata = nd))
    show("fitted() mean", r, r$v[, "Est.Error"])
    r <- q("fitted zi", stats::fitted(f, newdata = nd, dpar = "zi"))
    show("fitted(dpar = 'zi')", r, r$v[, "Est.Error"])
    r <- q("linpred zi resp", frm_linpred(f, newdata = nd, dpar = "zi",
                                          type = "response", se.fit = TRUE))
    show("frm_linpred(zi, response)", r, r$v$se.fit)
    r <- q("linpred zi link", frm_linpred(f, newdata = nd, dpar = "zi",
                                          type = "link", se.fit = TRUE))
    show("frm_linpred(zi, link)", r, r$v$se.fit)
    r <- q("linpred mu resp", frm_linpred(f, newdata = nd, type = "response",
                                          se.fit = TRUE))
    show("frm_linpred(mu, response)", r, r$v$se.fit)
    set.seed(3)
    r <- q("predict", stats::predict(f, newdata = nd, ndraws = 2000))
    show("predict()", r, if (!is.null(r$v)) r$v[, "Est.Error"])
    set.seed(3)
  }
  for (h in hyp) {
    r <- q("hypothesis", hypothesis(f, h))
    show(paste0("hypothesis(", h, ")"), r,
         if (!is.null(r$v)) r$v$hypothesis$Est.Error)
  }
  r <- q("ce", conditional_effects(f, "x", dpar = "zi"))
  if (!is.null(r$v)) {
    e <- r$v[[1]]
    cat(sprintf("  conditional_effects(x, zi): x %.3g..%.3g, se__ NaN %d of %d, max se__ %.3g, warn %d\n",
                min(e$x), max(e$x), sum(is.nan(e$se__)), nrow(e),
                max(e$se__, na.rm = TRUE), length(r$w)))
  }
}
set.seed(7)
d <- data.frame(x = stats::rnorm(200), N = sample(5:15, 200, TRUE))
d$y <- stats::rbinom(200, d$N, stats::plogis(0.3 + 0.5 * d$x))
f <- q("frm", frm(bf(y | trials(N) ~ x, zi ~ x),
                  family = zero_inflated_binomial(), data = d))$v
run("ZIB zi ~ x (seed 7)", f, data.frame(x = c(-10, 10), N = 10),
    data.frame(x = c(-1, 0, 3), N = 10),
    c("zi_Intercept - 10 * zi_x = 0", "zi_Intercept + 10 * zi_x = 0"))
set.seed(31)
zA <- stats::runif(200)
yA <- ifelse(stats::runif(200) < stats::plogis(-9 + 18 * zA), 0L,
             stats::rpois(200, 4))
xB <- stats::runif(100, 1, 2)
d <- data.frame(x = c(rep(0, 200), xB), z = c(zA, rep(0, 100)),
                y = c(yA, 1L + stats::rpois(100, 3)))
f <- q("frm", frm(bf(y ~ 1, zi ~ x + z), data = d,
                  family = zero_inflated_poisson()))$v
run("ZIP zi ~ x + z (seed 31)", f, data.frame(x = c(1, 1, 1.5), z = c(1, 0.8, 0.9)),
    data.frame(x = c(0, 3), z = c(0.5, 0)),
    c("zi_Intercept + zi_x + zi_z = 0"))
