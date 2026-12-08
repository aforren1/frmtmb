# Lane gpdraw: predict()'s draw of an exact gp() field beside another random
# effect, under ML, REML = TRUE and profile = TRUE, against a reference.
#
# Reference: the same parameter law predict() draws from
# (predict_par_drawer(), set.seed(2)), and for each draw the EXACT law of
# every random effect b given the drawn parameters. The fixtures are gaussian
# with the identity link, so the joint log density is quadratic in b: the
# tape's Hessian in b (spHess over the random set, b rows) is the
# conditional precision and one Newton step from any b is the conditional
# mean. Each reference replicate draws b from that law, reads mu at the rows
# (eval_dpars()) and adds N(0, sigma) noise.
#
# predict(): newdata = the fit's rows `rows` (their own x and g) plus x = 60,
# ndraws 4000 after set.seed(1). "cov" = the share of the reference's draws
# inside predict()'s central 95 percent interval.
#
# Args: arm (base|lane) design (d1|d2|d3) [ndraws]
args <- commandArgs(TRUE)
arm <- args[1]
design <- args[2]
nd_draws <- if (length(args) > 2) as.integer(args[3]) else 4000L
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gpdraw-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "brms",
    as.character(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")

gpdraw_design <- function(design) {
  if (design == "d0") {
    # the field alone (the route the single-block Newton plan already takes)
    set.seed(9200)
    n <- 30
    d <- data.frame(x = sort(stats::runif(n, 0, 10)))
    d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
    return(list(d = d, form = bf(y ~ gp(x)), rows = c(5L, 15L)))
  }
  if (design == "d1") {
    # the backlog item's fixture
    set.seed(9200)
    n <- 30
    d <- data.frame(x = sort(stats::runif(n, 0, 10)))
    d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
    d$g <- factor(rep(1:5, length.out = n))
    u <- stats::rnorm(5, 0, 0.5)
    d$y <- d$y + u[d$g]
    return(list(d = d, form = bf(y ~ gp(x) + (1 | g)), rows = c(5L, 15L)))
  }
  if (design == "d2") {
    # (1 | g) at 10 levels, 60 rows, a noisier field
    set.seed(5478)
    n <- 60
    d <- data.frame(x = sort(stats::runif(n, 0, 8)))
    d$y <- 1.5 * cos(d$x) + stats::rnorm(n, 0, 0.3)
    d$g <- factor(sample(rep(1:10, length.out = n)))
    u <- stats::rnorm(10, 0, 0.7)
    d$y <- d$y + u[d$g]
    return(list(d = d, form = bf(y ~ gp(x) + (1 | g)), rows = c(5L, 30L)))
  }
  if (design == "d3") {
    # a random slope with its intercept, 6 levels, 60 rows
    set.seed(5479)
    n <- 60
    d <- data.frame(x = sort(stats::runif(n, 0, 8)),
                    z = stats::rnorm(n))
    d$g <- factor(sample(rep(1:6, length.out = n)))
    u0 <- stats::rnorm(6, 0, 0.6)
    u1 <- stats::rnorm(6, 0, 0.4)
    d$y <- 2 * sin(d$x) + 0.5 * d$z + u0[d$g] + u1[d$g] * d$z +
      stats::rnorm(n, 0, 0.25)
    return(list(d = d, form = bf(y ~ z + gp(x) + (1 + z | g)),
                rows = c(5L, 30L)))
  }
  if (design == "d5") {
    # two exact fields, where gp_field_newton() does not apply
    set.seed(5483)
    n <- 40
    d <- data.frame(x = stats::runif(n, 0, 10), w = stats::runif(n, 0, 5))
    d$y <- 2 * sin(d$x) + cos(d$w) + stats::rnorm(n, 0, 0.25)
    return(list(d = d, form = bf(y ~ gp(x) + gp(w)), rows = c(5L, 20L)))
  }
  stop("unknown design")
}

quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1])
    invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage"))
  attr(v, "w") <- w
  v
}

full_par <- function(fit, est) {
  full <- fit$obj$env$last.par
  pn <- names(full)
  for (cp in unique(pn)) {
    v <- est[[cp]]
    if (cp == "betad" && length(fit$frame[["betad_fixed_idx"]])) {
      v <- v[-fit$frame[["betad_fixed_idx"]]]
    }
    stopifnot(length(v) == sum(pn == cp))
    full[pn == cp] <- v
  }
  full
}

# exact b given the parameters of fs: list(mean, chol of precision)
b_given <- function(fit, fs) {
  env <- fit$obj$env
  full <- full_par(fit, fs$estimates)
  pn <- names(full)
  rnd <- env$random
  bpos <- which(pn == "b")
  bin <- match(bpos, rnd)
  H <- env$spHess(full, random = TRUE)
  P <- as.matrix(H[bin, bin, drop = FALSE])
  g <- as.numeric(env$f(full, order = 1))[bpos]
  R <- chol(P)
  m <- full[bpos] - backsolve(R, backsolve(R, g, transpose = TRUE))
  list(m = as.numeric(m), R = R)
}

ds <- gpdraw_design(design)
d <- ds$d
rows <- ds$rows
nd <- d[c(rows, rows[1]), , drop = FALSE]
nd$x[3] <- 60
routes <- list(ml = list(), reml = list(REML = TRUE),
               profile = list(control = frmtmb_control(profile = TRUE)))
for (rt in names(routes)) {
  a <- c(list(ds$form, data = d, family = gaussian()), routes[[rt]])
  fit <- tryCatch(quiet(do.call(frm, a)), error = function(e) e)
  if (inherits(fit, "error")) {
    cat("FIT", design, rt, "ERROR", conditionMessage(fit), "\n")
    next
  }
  cat(sprintf("FIT %s %s ll %.6f theta %s sigma %.4f w [%s]\n", design, rt,
              as.numeric(logLik(fit)),
              paste(sprintf("%.4f", fit$estimates$theta), collapse = ","),
              exp(fit$estimates$betad[1]),
              paste(attr(fit, "w"), collapse = ",")))
  Q <- ns$joint_precision(fit)
  map <- ns$fit_draw_space(fit)$map
  cat("QROWS", design, rt, paste(names(table(rownames(Q))), table(rownames(Q)),
                                 sep = "=", collapse = " "),
      "| draw comps", paste(unique(map$comp), collapse = ","), "\n")
  plan <- ns$gp_field_draw_plan(fit, ns$gp_drawn_b(fit))
  cat("PLAN", design, rt, "NULL", is.null(plan), "newton NULL",
      is.null(plan$newton), "dev", !is.null(plan$dev), "\n")
  # sanity of the reference: at the estimates the exact conditional mean is
  # the fit's b and the precision is the joint precision's b rows
  bg0 <- b_given(fit, fit)
  rb <- which(rownames(Q) == "b")
  Pq <- as.matrix(Q[rb, rb])
  cat(sprintf("REFCHK %s %s max|m - b| %.3e max|P - Qbb|/max|Qbb| %.3e\n",
              design, rt, max(abs(bg0$m - fit$estimates$b)),
              max(abs(crossprod(bg0$R) - Pq)) / max(abs(Pq))))
  set.seed(1)
  t0 <- proc.time()[[3]]
  p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = nd_draws))
  tp <- proc.time()[[3]] - t0
  # the reference
  set.seed(2)
  draw <- ns$predict_par_drawer(fit, TRUE, nd_draws)
  yr <- matrix(NA_real_, nd_draws, length(rows))
  for (s in seq_len(nd_draws)) {
    fs <- draw(s)
    bg <- b_given(fit, fs)
    b <- bg$m + backsolve(bg$R, stats::rnorm(length(bg$m)))
    dp <- ns$eval_dpars(fs, b = b)[[1]]
    mu <- as.numeric(dp$mu)[rows]
    sg <- rep_len(as.numeric(dp$sigma), nrow(d))[rows]
    yr[s, ] <- mu + stats::rnorm(length(rows), 0, sg)
  }
  sdp <- apply(p, 2, stats::sd)
  sdr <- apply(yr, 2, stats::sd)
  cov <- vapply(seq_along(rows), function(j) {
    q <- stats::quantile(p[, j], c(0.025, 0.975))
    mean(yr[, j] >= q[1] & yr[, j] <= q[2])
  }, 0)
  cat(sprintf(paste0("DRAW %s %s %s | sd %s far %.3f | ref %s | ratio %s | ",
                     "cov %s | mean %s ref %s | %.1fs w [%s]\n"),
              arm, design, rt,
              paste(sprintf("%.3f", sdp[seq_along(rows)]), collapse = " "),
              sdp[3],
              paste(sprintf("%.3f", sdr), collapse = " "),
              paste(sprintf("%.3f", sdp[seq_along(rows)] / sdr),
                    collapse = " "),
              paste(sprintf("%.3f", cov), collapse = " "),
              paste(sprintf("%.3f", colMeans(p)[seq_along(rows)]),
                    collapse = " "),
              paste(sprintf("%.3f", colMeans(yr)), collapse = " "),
              tp, paste(unique(attr(p, "w")), collapse = ",")))
}
cat("DONE\n")
