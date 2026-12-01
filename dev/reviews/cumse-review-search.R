# Review of lane cumse: search for REML fits whose standard-error check set
# cov_fixed_prop with nothing lost (a re-measured span), and print what the
# lane's joint_cov_whole() and the inverse give there.
#   Rscript cumse-review-search.R <base|lane> <design> <seeds>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
design <- a[2]
seeds <- eval(parse(text = a[3]))
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "design", design, "\n")
for (seed in seeds) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  deg <- as.integer(sub("^[a-z]+", "", design))
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  xs <- paste(paste0("x", 1:deg), collapse = " + ")
  u <- stats::rnorm(ng, 0, 0.5)[d$g]
  us <- stats::rnorm(ng, 0, 0.5)[d$g]
  kind <- sub("[0-9]+$", "", design)
  if (kind == "cum") {
    d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n),
                       c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
                   ordered = TRUE)
    fo <- stats::as.formula(paste("yc ~", xs, "+ (1 | g)"))
    fam <- cumulative()
  } else if (kind == "slope") {
    d$y <- sin(3 * d$x) + u + us * (d$x - 1.5) + stats::rnorm(n, 0, 0.3)
    fo <- stats::as.formula(paste("y ~", xs, "+ (1 + x1 | g)"))
    fam <- gaussian()
  } else if (kind == "pois") {
    d$y <- stats::rpois(n, exp(0.5 + sin(3 * d$x) + u))
    fo <- stats::as.formula(paste("y ~", xs, "+ (1 | g)"))
    fam <- poisson()
  }
  ws <- character(0)
  fit <- withCallingHandlers(frm(fo, data = d, family = fam, REML = TRUE),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  sdr <- frmtmb:::sdr_of(fit)
  Q <- sdr$jointPrecision
  inv <- frmtmb:::joint_cov_inverse_of(fit, Q)
  rn <- rownames(Q)
  jb <- which(rn == "beta")
  vi <- sqrt(diag(as.matrix(inv$V[jb, jb, drop = FALSE])))
  vc <- withCallingHandlers(sqrt(diag(vcov(fit))),
                            warning = function(w) invokeRestart("muffleWarning"))
  cat(sprintf(paste("seed %d code %d lost [%s] cfp %s whiten %s root %s",
                    "warn %d | vcov/inverse SE ratio range %.6g %.6g\n"),
              seed, fit$opt$convergence,
              paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              !is.null(sdr$cov_fixed_prop), !is.null(fit$beta_whiten),
              !is.null(sdr$joint_root), length(ws),
              min(vc / vi), max(vc / vi)))
}
