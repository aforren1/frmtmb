# Lane seremeas: cumulative REML fits of x..x^5 with (1 | g) whose group
# sd or every outer parameter is lost, read through every reader.
#   case "readers": the data of dev/cumse-readers.R (c5198119), seed 2
#     (group log sd run to about -355, lost "nonfinite"; items 5601, 5712)
#   case "routes": the data of dev/reviews/cumse-review-routes.R c5
#     (c5198119), seeds 1 and 4 (every outer parameter lost; item 5651)
#   Rscript dev/seremeas-cum5.R <base|lane> <readers|routes> <seeds>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
case <- a[2]
seeds <- eval(parse(text = a[3]))
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "arm", arm, "case", case, "\n")
say <- function(tag, expr) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 200), "\n", sep = "")
    invokeRestart("muffleWarning")
  }, message = function(m) {
    cat("  ", tag, " M: ", substr(conditionMessage(m), 1, 200), "\n", sep = "")
    invokeRestart("muffleMessage")
  })
}
data_of <- function(seed) {
  set.seed(seed)
  if (case == "readers") {
    d <- data.frame(x = stats::runif(300, 1, 2),
                    g = factor(rep(1:30, length.out = 300)),
                    f = factor(rep(c("a", "b"), length.out = 300)))
    for (k in 1:5) d[[paste0("x", k)]] <- d$x^k
    eta <- sin(3 * d$x) + stats::rnorm(30, 0, 0.5)[d$g] + 0.3 * (d$f == "b")
    invisible(stats::rnorm(300, 0, 0.3))
    d$yc <- factor(cut(0.8 * eta + stats::rlogis(300), c(-Inf, 0, 0.8, Inf),
                       labels = c("lo", "mid", "hi")), ordered = TRUE)
  } else {
    d <- data.frame(x = stats::runif(300, 1, 2),
                    g = factor(rep(seq_len(30), length.out = 300)))
    for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
    z <- stats::rlogis(300)
    d$yc <- factor(cut(0.8 * sin(3 * d$x) + z, c(-Inf, 0, 0.8, Inf),
                       labels = c("lo", "mid", "hi")), ordered = TRUE)
  }
  d
}
for (seed in seeds) {
  d <- data_of(seed)
  cat("== seed", seed, "\n")
  fit <- say("frm", frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d,
                        family = cumulative(), REML = TRUE))
  sdr <- frmtmb:::sdr_of(fit)
  jc <- frmtmb:::get_joint_cov(fit)
  held <- frmtmb:::joint_cov_held(fit)
  cat(sprintf(paste("  code %s theta %.4g lost [%s] cov_fixed_prop %s",
                    "repaired %s held %s pdHess %s\n"),
              format(fit$opt$convergence), fit$estimates$theta[1],
              paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              !is.null(sdr$cov_fixed_prop), format(jc$repaired),
              !is.null(held), format(sdr$pdHess)))
  sm <- say("summary", summary(fit))
  cat("  summary fixed Est.Error NaN:", sum(is.na(sm$fixed[, "Est.Error"])),
      "of", nrow(sm$fixed), "\n")
  vb <- say("vcov", vcov(fit))
  cat("  vcov diag NaN:", sum(is.na(diag(vb))), "of", nrow(vb),
      " finite range:", format(range(sqrt(diag(vb)), na.rm = TRUE),
                                digits = 4), "\n")
  fi <- say("fitted", fitted(fit))
  se <- if (length(dim(fi)) == 3L) fi[, "Est.Error", ] else fi[, "Est.Error"]
  cat("  fitted Est.Error NaN:", sum(is.na(se)), "of", length(se), "\n")
  nd <- d[c(1:6, 151:156), ]
  set.seed(9)
  pr <- say("predict", predict(fit, newdata = nd, ndraws = 400))
  cat("  predict dims", dim(pr), "\n")
  dg <- say("diagnose", utils::capture.output(diagnose(fit)))
  cat(paste0("  | ", grep("positive definite|standard error|lost|boundary",
                          dg, value = TRUE, ignore.case = TRUE)),
      sep = "\n")
}
