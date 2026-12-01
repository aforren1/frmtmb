# Re-review of lane cumse, fix round 2: cost of the axis rule where it asks
# a row that reads flat (an sd at 0, Laplace objective). Poisson GLMM
# y ~ x + (1 | g) with no group variation and n rows in ng groups; times
# frm() and sdr_of() and, on the lane, counts se_obj_curv() calls made by
# se_axis_remeasure() and the objective evaluations inside them.
#   Rscript cumse-rr-cost.R <base|lane> <n> <ng> <REML 0|1> [poisson|gaussian] [seed]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]; n <- as.integer(a[2]); ng <- as.integer(a[3])
reml <- a[4] == "1"
fam <- if (length(a) > 4) a[5] else "poisson"
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "n", n, "ng", ng,
    "REML", reml, "\n")
ns <- asNamespace("frmtmb")
cnt <- new.env(); cnt$asked <- 0L; cnt$fn <- 0L; cnt$tcurv <- 0
if (arm == "lane") {
  oc <- get("se_obj_curv", ns)
  hook <- function(fit, p, d) {
    fn0 <- fit$obj$fn
    k <- 0L
    fit$obj$fn <- function(x) { k <<- k + 1L; fn0(x) }
    t <- system.time(r <- oc(fit, p, d))[["elapsed"]]
    cnt$asked <- cnt$asked + 1L; cnt$fn <- cnt$fn + k
    cnt$tcurv <- cnt$tcurv + t
    r
  }
  unlockBinding("se_obj_curv", ns)
  assign("se_obj_curv", hook, envir = ns)
}
set.seed(if (length(a) > 5) as.integer(a[6]) else 7)
d <- data.frame(x = stats::rnorm(n), g = factor(sample(seq_len(ng), n, TRUE)))
d$y <- if (fam == "poisson") stats::rpois(n, exp(0.3 + 0.4 * d$x)) else
  0.3 + 0.4 * d$x + stats::rnorm(n)
# negative within-group correlation puts the sd at 0
if (fam == "gauss0") d$y <- d$y - 0.5 * stats::ave(d$y - 0.4 * d$x, d$g)
t1 <- system.time(fit <- suppressWarnings(suppressMessages(
  frm(y ~ x + (1 | g), data = d, family = if (fam == "poisson") poisson() else gaussian(), REML = reml))))
t2 <- system.time(s <- suppressWarnings(frmtmb:::sdr_of(fit)))
cat(sprintf(paste("RESULT %s n %d ng %d: lost [%s] theta %.4g | frm %.2f s,",
                  "sdr_of %.2f s | se_obj_curv calls %d, objective evals %d,",
                  "%.2f s in them\n"),
            arm, n, ng, paste(names(s$se_lost), s$se_lost, collapse = ","),
            fit$estimates$theta[1], t1[["elapsed"]], t2[["elapsed"]],
            cnt$asked, cnt$fn, cnt$tcurv))
