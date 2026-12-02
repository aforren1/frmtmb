# Review of lane ordmix (round of 2026-11-30), backlog 5653: survey-style
# weights (mean in the thousands, as probability weights of population
# surveys are) on models with random effects, base against lane. Per
# seed: logLik, code, the warning classes, whether a restart ran, the
# largest absolute gradient at the end, and the Newton headroom the
# convergence check reads (grad_verdict()).
#   Rscript dev/reviews/ordmix-rv-survey.R <arm> <seeds> <out.tsv>
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
seeds <- eval(parse(text = args[2]))
out <- args[3]
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "\n")
ns <- asNamespace("frmtmb")
mkd <- function(seed, n = 1500, G = 50) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), g = factor(rep_len(seq_len(G), n)))
  u <- rnorm(G, 0, 0.6)[d$g]
  d$yg <- 1 + 0.5 * d$x + u + rnorm(n)
  d$yp <- rpois(n, exp(0.3 + 0.4 * d$x + u))
  d$yb <- rbinom(n, 1, plogis(-0.2 + 0.8 * d$x + u))
  d$yo <- cut(0.9 * d$x + u + rlogis(n), c(-Inf, -1, 0.3, 1.5, Inf),
              labels = FALSE)
  # probability weights: inverse inclusion probabilities, mean about 3000
  d$w <- 1 / runif(n, 1 / 6000, 1 / 500)
  d
}
cases <- list(
  lmm = list(bf(yg | weights(w) ~ x + (1 | g)), gaussian()),
  pois = list(bf(yp | weights(w) ~ x + (1 | g)), poisson()),
  bin = list(bf(yb | weights(w) ~ x + (1 | g)), bernoulli()),
  cum = list(bf(yo | weights(w) ~ x + (1 | g)), cumulative())
)
first <- !file.exists(out)
for (seed in seeds) {
  d <- mkd(seed)
  for (nm in names(cases)) {
    w <- character()
    f <- withCallingHandlers(
      frm(cases[[nm]][[1]], family = cases[[nm]][[2]], data = d),
      warning = function(c) {
        w <<- c(w, class(c)[1])
        invokeRestart("muffleWarning")
      }, message = function(c) invokeRestart("muffleMessage"))
    gv <- tryCatch(ns$grad_verdict(f), error = function(e) NULL)
    row <- data.frame(arm = arm, case = nm, seed = seed,
                      meanw = mean(d$w), ll = as.numeric(logLik(f)),
                      code = f$opt$convergence,
                      warn = if (length(w)) paste(w, collapse = ",") else "-",
                      restart = !is.null(f$opt$restart),
                      evals = f$opt$evals,
                      gmax = max(abs(f$obj$gr(f$opt$par))),
                      headroom = if (is.null(gv)) NA else gv$headroom)
    utils::write.table(row, out, sep = "\t", quote = FALSE,
                       row.names = FALSE, col.names = first, append = !first)
    first <- FALSE
    cat(sprintf("%s %s seed %d ll %.6f code %d warn %s restart %s gmax %.3g head %.3g\n",
                arm, nm, seed, row$ll, row$code, row$warn, row$restart,
                row$gmax, row$headroom))
  }
}
cat("ORDMIX-RV survey", arm, "done", format(Sys.time()), "\n")
