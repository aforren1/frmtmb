# Lane gp, 4991: dev/gpselimit-exact.R's exact gp() fits (an iid effect per
# position, sd 1, plus noise, sd 0.3; 40 positions with `rep` rows each),
# in two process states. state "probe": the objective is evaluated at the
# length scale moved -2, -12 and +2 (rest held) before the standard errors
# are read (gpselimit-exact.R's order); state "fresh": the standard errors
# are read first, the moves after (gpselimit-exact2.R's order).
# Per fit: the length scale over the smallest gap, the SEs and lost reasons,
# the boundary kinds, the conditions of the fit and of summary().
# Args: arm (base|lane) state (probe|fresh) [reps (R expr)] [seeds (R expr)]
# [jitter k: y * (1 + 2e-15 k)]
args <- commandArgs(TRUE)
arm <- args[1]; state <- args[2]
reps <- if (length(args) > 2) eval(parse(text = args[3])) else c(1, 3)
seeds <- if (length(args) > 3) eval(parse(text = args[4])) else 1:4
jit <- if (length(args) > 4) eval(parse(text = args[5])) else 0
libs <- c("C:/Users/adf44/source/r/rellib-r24",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/rellib-r25", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")),
    "arm", arm, "state", state, "\n")
ns <- asNamespace("frmtmb")
grab <- function(expr) {
  wc <- character(0); mc <- character(0)
  v <- tryCatch(withCallingHandlers(expr, warning = function(e) {
    wc <<- c(wc, class(e)[1]); invokeRestart("muffleWarning")
  }, message = function(e) {
    mc <<- c(mc, class(e)[1]); invokeRestart("muffleMessage")
  }), error = function(e) e)
  list(v = v, w = wc, m = mc)
}
for (rep in reps) for (seed in seeds) for (k in jit) {
  set.seed(7700 + 10 * rep + seed)
  np <- 40
  xs <- sort(runif(np, 0, 10))
  u <- rnorm(np)
  x <- rep(xs, each = rep)
  y <- rep(u, each = rep) + 0.3 * rnorm(np * rep)
  y <- y * (1 + 2e-15 * k)
  q <- grab(frm(bf(y ~ gp(x)), data = data.frame(x = x, y = y),
                family = gaussian()))
  fit <- q$v
  if (inherits(fit, "error")) {
    cat("EXACT rep", rep, "seed", seed, "ERROR", conditionMessage(fit), "\n")
    next
  }
  bk <- Filter(function(b) b$covstruct == "gp", fit$frame$re_blocks)[[1]]
  th <- fit$estimates$theta[bk$theta_idx]
  om <- ns$outer_par_map(fit)
  tl <- which(om$comp == "theta")[bk$theta_idx[2]]
  p <- fit$opt$par
  moves <- function() {
    f0 <- fit$obj$fn(p)
    mv <- vapply(c(-2, -12, 2), function(t) {
      pp <- p; pp[tl] <- pp[tl] + t; fit$obj$fn(pp) - f0
    }, 0)
    fit$obj$fn(p)
    mv
  }
  if (state == "probe") mv <- moves()
  s <- grab(summary(fit))
  se <- tryCatch(sqrt(diag(vcov(fit, full = TRUE))), error = function(e) NA)
  tsel <- grep("^theta", names(se))
  lost <- fit$cache$sdr$se_lost %||% fit$cache$se_fit_an$lost
  if (state == "fresh") mv <- moves()
  gap <- min(diff(sort(unique(x))))
  cat(sprintf(paste0("EXACT %s %s rep %d seed %d jit %d | ll %.6f conv %d | ",
                     "ls/mingap %.3g sd %.4g sigma %.4g | f(ls t)-f0 ",
                     "t=-2 %.3g t=-12 %.3g t=2 %.3g | se theta %s | lost [%s] | ",
                     "kind [%s] | fit warn [%s] msg [%s] | summary warn [%s] msg [%s]\n"),
              arm, state, rep, seed, k, as.numeric(logLik(fit)), fit$opt$convergence,
              exp(th[2]) / gap, exp(th[1]),
              exp(fit$estimates$betad[1]), mv[1], mv[2], mv[3],
              paste(format(se[tsel], digits = 3), collapse = ","),
              paste(paste0(names(lost), "=", lost), collapse = ","),
              paste(paste0(names(fit$cache$se_boundary_kind), "=",
                           fit$cache$se_boundary_kind), collapse = ","),
              paste(unique(q$w), collapse = ";"), paste(unique(q$m), collapse = ";"),
              paste(unique(s$w), collapse = ";"), paste(unique(s$m), collapse = ";")))
  flush.console()
}
cat("DONE\n")
