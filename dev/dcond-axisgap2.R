# Lane dcond (design round d089), punch round 1: the cumulative REML case
# of dev/dcond-axisgap-probe.R, reproduced and taken apart, to refile it
# (dev/reviews/2026-12-09-dcond.md, MAJOR 3).
#
# Model and data as dev/dcond-axisgap-probe.R: yc ~ x1..x7 + (1 + v | g),
# cumulative(), REML, x on [1, 2], v = 2000 + 3 z, 300 rows, 30 groups,
# seed 7; draw k moves x by k ulps, k = 0..39.
#
# Per draw:
#   default   the fit as frm() returns it: objective, code, whether it
#             warns, whether the warning is the "a step along it raises
#             the log-likelihood" one, how many SEs are lost
#   1-D       the objective along tau_raw_1 alone (the other outer
#             parameters held, the inner problem solved again at each
#             point), minimized over [tau, tau + 3e4] by optimize()
#   max       a refit started at that 1-D optimum with autoscale = FALSE;
#             its objective is the maximum the comparison uses (checked:
#             its max |gradient| and a step of +-100 along tau_raw_1)
#   shortfall default objective minus the refit's
#   SE at max the refit's tau_raw_1 SE (the package's route, with the
#             Hessian in outer_re_basis()'s centered coordinates), the
#             number of SEs lost, and the warning; then the same refit
#             with outer_re_basis() replaced by NULL in this process, so
#             the Hessian is taken in par_units and se_axis_remeasure()
#             runs ("nocenter")
#   cond sd   1 / sqrt(c), c the second difference of the objective along
#             tau_raw_1 at the maximum at a step of 3000 (and 1500 as a
#             check): the conditional sd of tau_raw_1 with the others
#             held. A marginal SE below it is impossible (for a positive
#             definite H, (H^-1)_ii >= 1 / H_ii).
#
# Run: Rscript dev/dcond-axisgap2.R > dev/dcond-out/axisgap2.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 220)
ns <- asNamespace("frmtmb")
orb <- get("outer_re_basis", envir = ns)

gap_data <- function(k) {
  set.seed(7)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(seq_len(30), length.out = 300)),
                  z = stats::rnorm(300))
  u <- stats::rnorm(30, 0, 0.5)[d$g]
  s <- stats::rnorm(30, 0, 0.1)[d$g]
  d$v <- 2000 + 3 * d$z
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u + s * d$z) + stats::rlogis(300),
                     c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
                 ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:7) d[[paste0("x", j)]] <- d$x^j
  d
}
fml <- yc ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 + v | g)

run <- function(expr) {
  w <- character(0)
  wm <- character(0)
  f <- withCallingHandlers(expr, warning = function(cnd) {
    w <<- c(w, class(cnd)[1L])
    wm <<- c(wm, conditionMessage(cnd))
    invokeRestart("muffleWarning")
  }, message = function(cnd) invokeRestart("muffleMessage"))
  se <- suppressWarnings(sqrt(diag(vcov(f))))
  j <- which(names(f$opt$par) == "tau_raw")[1L]
  list(fit = f, se = se, j = j, warned = length(w) > 0L,
       ascent = any(grepl("raises the log-likelihood", wm, fixed = TRUE)),
       lost = sum(!is.finite(se)))
}
tau_se <- function(r) {
  # the first threshold's row of vcov(): its position among the outer
  # parameters is its position in the covariance's own order
  nm <- names(r$se)
  i <- grep("Intercept\\[1\\]|tau", nm)[1L]
  unname(r$se[i])
}

rows <- list()
for (k in 0:39) {
  d <- gap_data(k)
  a <- run(frm(fml, family = cumulative(), data = d, REML = TRUE))
  f <- a$fit
  if (k == 0L) {
    cat("vcov names:", paste(names(a$se), collapse = " "), "\n")
  }
  p0 <- f$opt$par
  j <- a$j
  fn1 <- function(t) {
    p <- p0
    p[j] <- t
    as.numeric(f$obj$fn(p))
  }
  o1 <- stats::optimize(fn1, p0[j] + c(-1, 3e4), tol = 1e-6)
  st <- par_template(f)
  st$tau_raw[1L] <- o1$minimum
  b <- tryCatch(run(frm(fml, family = cumulative(), data = d, REML = TRUE,
                        start = st,
                        control = frmtmb_control(autoscale = FALSE))),
                error = function(e) NULL)
  if (is.null(b)) {
    rows[[k + 1L]] <- data.frame(k = k, error = "refit failed")
    next
  }
  fb <- b$fit
  pb <- fb$opt$par
  gb <- max(abs(as.numeric(fb$obj$gr(pb))))
  fb0 <- as.numeric(fb$obj$fn(pb))
  stepj <- function(t) {
    p <- pb
    p[b$j] <- p[b$j] + t
    as.numeric(fb$obj$fn(p))
  }
  rise100 <- min(stepj(100), stepj(-100)) - fb0
  c3 <- (stepj(3000) + stepj(-3000) - 2 * fb0) / 3000^2
  c15 <- (stepj(1500) + stepj(-1500) - 2 * fb0) / 1500^2
  fb$obj$fn(pb)
  assignInNamespace("outer_re_basis", function(fit) NULL, "frmtmb")
  nc <- tryCatch(run(frm(fml, family = cumulative(), data = d, REML = TRUE,
                         start = st,
                         control = frmtmb_control(autoscale = FALSE))),
                 error = function(e) NULL)
  assignInNamespace("outer_re_basis", orb, "frmtmb")
  rows[[k + 1L]] <- data.frame(
    k = k, def_obj = f$opt$objective, def_code = f$opt$convergence,
    def_warned = a$warned, def_ascent = a$ascent, def_lost = a$lost,
    tau_def = signif(p0[j], 6), tau_1d = signif(o1$minimum, 6),
    gain_1d = f$opt$objective - o1$objective,
    max_obj = fb$opt$objective, max_code = fb$opt$convergence,
    max_grad = signif(gb, 3), max_rise100 = signif(rise100, 3),
    shortfall = f$opt$objective - fb$opt$objective,
    tau_max = signif(pb[b$j], 6),
    max_centered = !is.null(fb$obj$env$.frmtmb_outer_h$h$J),
    max_warned = b$warned, max_lost = b$lost, max_se_tau = signif(tau_se(b), 5),
    nc_lost = if (is.null(nc)) NA else nc$lost,
    nc_warned = if (is.null(nc)) NA else nc$warned,
    nc_se_tau = if (is.null(nc)) NA else signif(tau_se(nc), 5),
    cond_sd = signif(1 / sqrt(c3), 5), cond_sd_1500 = signif(1 / sqrt(c15), 5),
    error = NA)
  print(rows[[k + 1L]][, 1:24], row.names = FALSE)
}
all <- do.call(rbind, lapply(rows, function(x) {
  for (nm in setdiff(names(rows[[1L]]), names(x))) x[[nm]] <- NA
  x[, names(rows[[1L]])]
}))
utils::write.table(all, "dev/dcond-out/axisgap2.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE)
ok <- all[is.na(all$error), ]
cat("BEGIN axisgap2\n")
cat(sprintf("draws %d, refits that failed %d\n", nrow(all),
            sum(!is.na(all$error))))
cat(sprintf(paste("default fit: code 0 on %d; shortfall against the refit",
                  "at the maximum: min %.4f max %.4f nats; warned %d (the",
                  "ascent warning %d), silent %d; SE lost on %d\n"),
            sum(ok$def_code == 0), min(ok$shortfall), max(ok$shortfall),
            sum(ok$def_warned), sum(ok$def_ascent), sum(!ok$def_warned),
            sum(ok$def_lost > 0)))
cat(sprintf(paste("1-D optimum along tau_raw_1 alone: gain min %.4f max",
                  "%.4f; tau_raw_1 from %.4g to %.4g\n"),
            min(ok$gain_1d), max(ok$gain_1d), stats::median(ok$tau_def),
            stats::median(ok$tau_1d)))
cat(sprintf(paste("the maximum (refit, autoscale = FALSE): code 0 on %d;",
                  "objective min %.6f max %.6f; max |grad| at most %.2e;",
                  "a step of +-100 along tau_raw_1 rises at least %.3e\n"),
            sum(ok$max_code == 0), min(ok$max_obj), max(ok$max_obj),
            max(ok$max_grad), min(ok$max_rise100)))
cat(sprintf(paste("at the maximum, package route: Hessian centered on %d;",
                  "SE lost on %d (warned %d); silent with every SE %d,",
                  "their tau_raw_1 SE from %.5g to %.5g\n"),
            sum(ok$max_centered), sum(ok$max_lost > 0), sum(ok$max_warned),
            sum(!ok$max_warned & ok$max_lost == 0),
            min(ok$max_se_tau[!ok$max_warned & ok$max_lost == 0]),
            max(ok$max_se_tau[!ok$max_warned & ok$max_lost == 0])))
cat(sprintf(paste("conditional sd of tau_raw_1 at the maximum (step 3000):",
                  "%.5g to %.5g (step 1500: %.5g to %.5g); silent draws",
                  "with a tau_raw_1 SE below it: %d of %d\n"),
            min(ok$cond_sd), max(ok$cond_sd), min(ok$cond_sd_1500),
            max(ok$cond_sd_1500),
            sum(!ok$max_warned & ok$max_lost == 0 & ok$max_se_tau < ok$cond_sd),
            sum(!ok$max_warned & ok$max_lost == 0)))
cat(sprintf(paste("nocenter (outer_re_basis() NULL) at the maximum: SE lost",
                  "on %d, warned %d; tau_raw_1 SE %.5g to %.5g\n"),
            sum(ok$nc_lost > 0, na.rm = TRUE), sum(ok$nc_warned, na.rm = TRUE),
            min(ok$nc_se_tau, na.rm = TRUE), max(ok$nc_se_tau, na.rm = TRUE)))
cat("END axisgap2\n")
