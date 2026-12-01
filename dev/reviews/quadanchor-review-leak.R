# Review of lane quadanchor: does score() (a rule taped at another point)
# change the fit's tape, its last point, or what logLik(), vcov(),
# fitted() and ranef() return afterwards?
#   Rscript quadanchor-review-leak.R <case> <k>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
stash <- new.env()
orig <- get("escape_stationary", ns)
unlockBinding("escape_stationary", ns)
assign("escape_stationary", function(obj, opt, frame, control, bounds,
                                     par_units = NULL, verbose = 0L,
                                     tally = NULL, score = NULL) {
  if (is.function(score)) {
    stash$score <- score
    stash$obj <- obj
    stash$saved_before <- frmtmb:::obj_state_save(obj)
    stash$tl0 <- if (!is.null(tally)) as.list(tally)
  }
  r <- orig(obj, opt, frame, control, bounds, par_units, verbose, tally,
            score)
  if (is.function(score)) {
    # the same escape again after scores at unrelated points: a leak of
    # score()'s tapes into the escape would change its result
    st <- frmtmb:::obj_state_save(obj)
    tl <- if (!is.null(tally)) as.list(tally)
    invisible(lapply(list(opt$par + 0.5, opt$par - 0.5,
                          replace(opt$par, length(opt$par) - 1L, 1e7)),
                     score))
    if (!is.null(tally)) for (nm in names(stash$tl0)) {
      assign(nm, stash$tl0[[nm]], tally)
    }
    frmtmb:::obj_state_restore(obj, stash$saved_before)
    r2 <- orig(obj, opt, frame, control, bounds, par_units, verbose, tally,
               score)
    if (!is.null(tally)) for (nm in names(tl)) assign(nm, tl[[nm]], tally)
    stash$rerun_identical <- identical(r[setdiff(names(r), "evals")],
                                       r2[setdiff(names(r2), "evals")])
    stash$rerun_state_identical <- identical(st,
                                             frmtmb:::obj_state_save(obj))
    cat("escape rerun after foreign scores identical:",
        stash$rerun_identical, "state identical:",
        stash$rerun_state_identical, "\n")
    stash$state_after <- frmtmb:::obj_state_save(obj)
    stash$opt_after <- r
  }
  r
}, ns)
case <- a[1]
k <- as.integer(a[2])
if (case == "symsmall") {
  set.seed(1001)
  d <- data.frame(x = rnorm(60), g = factor(rep(1:15, each = 4)))
  d$y <- 0.5 * d$x + rnorm(15, 0, 0.8)[d$g] + rnorm(60)
} else {
  # an ordinary right-skewed fit whose alpha the escape does not touch
  # unless it stalls at 0
  set.seed(77)
  d <- data.frame(x = rnorm(80), g = factor(rep(1:16, each = 5)))
  d$y <- 0.5 * d$x + rnorm(16, 0, 0.8)[d$g] + rnorm(80)
}
d$y <- d$y * (1 + 2e-15 * k)
fit <- suppressWarnings(frm(bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1),
                            family = skew_normal(), data = d,
                            quadrature = TRUE,
                            start = list(betad = c(0, 0))))
cat("score captured:", is.function(stash$score), "\n")
snap <- function() {
  p <- fit$opt$par
  list(ll = logLik(fit), vc = tryCatch(vcov(fit), error = function(e) NULL),
       fn = fit$obj$fn(p), gr = fit$obj$gr(p),
       lp = fit$obj$env$last.par, lpb = fit$obj$env$last.par.best,
       fitted = fitted(fit), re = tryCatch(ranef(fit),
                                           error = function(e) NULL))
}
# the reads above move the tape's state; read twice so the snapshot is of
# a settled state
invisible(snap())
s1 <- snap()
p <- fit$opt$par
ia <- length(p) - 1L
if (is.function(stash$score)) {
  sc <- stash$score
  pts <- list(p, replace(p, ia, 1e7), replace(p, ia, -3), p + 0.3, p - 0.3)
  v <- vapply(pts, sc, 0)
  cat("scores:", format(v, digits = 12), "\n")
  cat(sprintf("score at estimate %.12f, opt$objective %.12f, -logLik %.12f\n",
              v[1], fit$opt$objective, -as.numeric(logLik(fit))))
  # the escape's own objective: is its state where obj_settle() left it?
  cat("escape obj state unchanged by later scores:",
      identical(frmtmb:::obj_state_save(stash$obj), stash$state_after),
      "\n")
}
s2 <- snap()
for (nm in names(s1)) {
  cat(sprintf("%-7s identical after scores: %s\n", nm,
              identical(s1[[nm]], s2[[nm]])))
}
cat("END\n")
