# Lane nlpole2 copy of the consolidation probe dev/rel088-ms4-nlslope.R (worktree rel088), unchanged below.
# Merge step 4 of the 0.88.0 consolidation: a nonlinear body with a pole
# (y ~ a / (x + b), the band design of test-fit-restart.R, 1 / (x - 2))
# whose `a` has a random slope on a column far from zero
# (t = 2000 + 3 z, centered by the default), so that the nonlinear far
# start (nl_pole_escape_on()) and the multi-start of a centered slope
# (autoscale_starts()) both run. Counts the calls of each, and compares
# the default fit's log-likelihood with fits from the hole start
# (b = -1.9) under the default and under autoscale = FALSE.
#   Rscript dev/rel088-ms4-nlslope.R <lib> [seeds]
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(strsplit(args[1], ";")[[1]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
seeds <- if (length(args) > 1) eval(parse(text = args[2])) else 1:3
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), " frmtmb",
    format(packageVersion("frmtmb")), " brms",
    format(packageVersion("brms")), " mice", format(packageVersion("mice")),
    "\n")
ns <- asNamespace("frmtmb")
cnt <- new.env()
for (fn in c("autoscale_starts", "nl_pole_escape_on", "nl_sign_probe",
             "autoscale_starts_plans")) {
  cnt[[fn]] <- 0L
  if (!exists(fn, envir = ns, inherits = FALSE)) {
    cnt[[fn]] <- NA_integer_
    next
  }
  local({
    f0 <- get(fn, envir = ns)
    nm <- fn
    w <- function(...) {
      cnt[[nm]] <- cnt[[nm]] + 1L
      f0(...)
    }
    environment(w) <- environment()
    utils::assignInNamespace(nm, w, "frmtmb")
  })
}
reset <- function() {
  for (k in ls(cnt)) if (!is.na(cnt[[k]])) cnt[[k]] <- 0L
}
show <- function() paste(sprintf("%s=%d", ls(cnt), unlist(mget(ls(cnt), cnt))),
                         collapse = " ")
dat <- function(seed) {
  set.seed(seed)
  x <- runif(400, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  n <- length(x)
  g <- factor(sample(1:20, n, TRUE))
  z <- stats::rnorm(n)
  ua <- stats::rnorm(20, 0, 0.3)[g]
  us <- stats::rnorm(20, 0, 0.1)[g]
  data.frame(x = x, g = g, t = 2000 + 3 * z,
             y = (1 + ua + us * z) / (x - 2) + rnorm(n, 0, 0.2))
}
body <- bf(y ~ a / (x + b), a ~ 1 + (1 + t | g), b ~ 1, nl = TRUE)
run <- function(expr) {
  cls <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(expr,
    warning = function(c) {
      cls <<- c(cls, paste0("W:", class(c)[1]))
      invokeRestart("muffleWarning")
    },
    message = function(c) {
      cls <<- c(cls, paste0("M:", class(c)[1]))
      invokeRestart("muffleMessage")
    })
  list(f = f, cls = unique(cls), t = proc.time()[[3]] - t0)
}
for (seed in seeds) {
  d <- dat(seed)
  for (arm in c("default", "hole_start", "autoscale_off")) {
    reset()
    r <- tryCatch(run(switch(arm,
      default = frm(body, data = d),
      hole_start = frm(body, data = d, start = list(beta = c(1, -1.9))),
      autoscale_off = frm(body, data = d,
                          control = frmtmb_control(autoscale = FALSE)))),
      error = function(e) list(err = conditionMessage(e)))
    if (!is.null(r$err)) {
      cat(sprintf("seed %d %-13s ERROR %s\n", seed, arm, r$err))
      next
    }
    f <- r$f
    cat(sprintf("seed %d %-13s logLik %.6f b %.4f code %s t %.1f | %s\n",
                seed, arm, as.numeric(logLik(f)), f$estimates$beta[[2L]],
                f$opt$convergence, r$t, show()))
    cat("   conds:", paste(r$cls, collapse = " "), "\n")
  }
}
cat("MS4 DONE\n")
