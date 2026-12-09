# Lane dcond (design round d089), phase 1a, item 2: runs behind the
# coordinates map. For fits built to switch on one piece each, it reads
# at the reported optimum the gradient each stage judges convergence by:
#   check  max |g_natural * par_units|            (check_convergence)
#   loop   max |M' g_natural * units_q| / fs      (optimize_obj's
#          restart loop, in opt_coords()'s coordinates)
# and records the verdict each gives against grad_tol, the optimizer's
# code, and the classes of the warnings the fit raised. 20 draws per
# case: the covariate moved by k ulps (x * (1 + 2e-15 k)), k = 0..19.
#
# Cases:
#   basis   poisson y ~ x + (1 | g), x = 1e6 + z: opt_basis (C09) on
#   wlow    the same model, case weights 1e-3: C09 and C11 (fs = 1e-3)
#   optim   gaussian y ~ x + (1 | g), x = 1e-4 z (autoscale units, C04),
#           optimizer = "optim": L-BFGS-B is handed no units
#   nloptim the same with nlminb, the control for `optim`
#   routeb  gaussian y ~ x + (1 + x | g), x = 2000 + 3 z: route (b)
#
# Run: Rscript dev/dcond-coords-probe.R > dev/dcond-out/coords-probe.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 200)
ns <- asNamespace("frmtmb")
f_ <- function(n) get(n, envir = ns)

make_data <- function(case, k) {
  set.seed(101)
  n <- 400
  g <- factor(rep(1:40, each = 10))
  z <- rnorm(n)
  b <- rnorm(40, 0, 0.5)[g]
  d <- data.frame(g = g, z = z)
  if (case %in% c("basis", "wlow")) {
    d$y <- rpois(n, exp(0.5 + 0.3 * z + b))
    d$x <- (1e6 + z) * (1 + 2e-15 * k)
    d$w <- 1e-3
  } else if (case %in% c("optim", "nloptim")) {
    d$y <- 1 + 0.5 * z + b + rnorm(n)
    d$x <- (1e-4 * z) * (1 + 2e-15 * k)
  } else {
    s <- rnorm(40, 0, 0.3)[g]
    d$y <- 1 + (0.5 + s) * z + b + rnorm(n)
    d$x <- (2000 + 3 * z) * (1 + 2e-15 * k)
  }
  d
}

fit_case <- function(case, d) {
  w <- character(0)
  fit <- withCallingHandlers(
    switch(case,
      basis = frm(y ~ x + (1 | g), family = poisson(), data = d),
      wlow = frm(y | weights(w) ~ x + (1 | g), family = poisson(), data = d),
      optim = frm(y ~ x + (1 | g), family = gaussian(), data = d,
                  control = frmtmb_control(optimizer = "optim")),
      nloptim = frm(y ~ x + (1 | g), family = gaussian(), data = d),
      routeb = frm(y ~ x + (1 + x | g), family = gaussian(), data = d)),
    warning = function(cnd) {
      w <<- c(w, class(cnd)[1L])
      invokeRestart("muffleWarning")
    },
    message = function(cnd) invokeRestart("muffleMessage"))
  list(fit = fit, warn = w)
}

probe <- function(fit) {
  obj <- fit$obj
  p <- fit$opt$par
  tol <- fit$control$grad_tol %||% 1e-3
  u <- rep_len(fit$par_units %||% 1, length(p))
  g_check <- f_("fit_outer_gr")(fit, p)
  g_nat <- as.numeric(obj$gr(p))
  optimizer <- fit$control$optimizer %||% "nlminb"
  bounds <- fit$cache$bounds %||% list(lower = -Inf, upper = Inf)
  cs <- f_("opt_coords")(obj, optimizer, bounds, fit$par_units)
  fs <- f_("opt_fn_scale")(obj, optimizer)
  g_loop <- cs$grad(g_nat) * rep_len(cs$units %||% 1, length(p)) / fs
  c(check = max(abs(g_check * u)), loop = max(abs(g_loop)),
    natural = max(abs(g_nat)), fs = fs, basis = !is.null(cs$basis),
    units = any(u != 1), routeb = !is.null(fit$opt$prefit_point),
    conv = fit$opt$convergence, obj = fit$opt$objective, tol = tol)
}

cases <- c("basis", "wlow", "optim", "nloptim", "routeb")
res <- list()
for (case in cases) {
  for (k in 0:19) {
    d <- make_data(case, k)
    r <- tryCatch(fit_case(case, d), error = function(e) e)
    if (inherits(r, "error")) {
      res[[length(res) + 1L]] <- data.frame(case = case, k = k,
                                            error = conditionMessage(r))
      next
    }
    pr <- probe(r$fit)
    res[[length(res) + 1L]] <- data.frame(
      case = case, k = k, t(pr),
      warn = paste(unique(r$warn), collapse = ","), error = NA)
  }
}
all <- do.call(rbind, lapply(res, function(x) {
  for (nm in c("check", "loop", "natural", "fs", "basis", "units", "routeb",
               "conv", "obj", "tol", "warn")) {
    if (is.null(x[[nm]])) x[[nm]] <- NA
  }
  x[, c("case", "k", "check", "loop", "natural", "fs", "basis", "units",
        "routeb", "conv", "obj", "tol", "warn", "error")]
}))
utils::write.table(all, "dev/dcond-out/coords-probe.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE)
cat("BEGIN coords probe\n")
for (case in cases) {
  x <- all[all$case == case & is.na(all$error), ]
  cat(sprintf(paste("%-8s draws %2d errors %d | check: min %.2e max %.2e",
                    "| loop: min %.2e max %.2e | check>tol %d loop>tol %d",
                    "disagree %d | code!=0 %d | warned %d (%s) | basis %d",
                    "units %d routeb %d fs %s\n"),
              case, nrow(x), sum(all$case == case & !is.na(all$error)),
              min(x$check), max(x$check), min(x$loop), max(x$loop),
              sum(x$check > x$tol), sum(x$loop > x$tol),
              sum((x$check > x$tol) != (x$loop > x$tol)),
              sum(x$conv != 0), sum(nzchar(x$warn)),
              paste(unique(unlist(strsplit(x$warn[nzchar(x$warn)], ","))),
                    collapse = ","),
              sum(x$basis == 1), sum(x$units == 1), sum(x$routeb == 1),
              paste(unique(signif(x$fs, 2)), collapse = ",")))
}
o1 <- all[all$case == "optim" & is.na(all$error), ]
o2 <- all[all$case == "nloptim" & is.na(all$error), ]
if (nrow(o1) && nrow(o2)) {
  dd <- o1$obj - o2$obj[match(o1$k, o2$k)]
  cat(sprintf(paste("optim minus nlminb objective over %d draws: min %.3e",
                    "median %.3e max %.3e; above 1e-3: %d\n"),
              length(dd), min(dd), stats::median(dd), max(dd),
              sum(dd > 1e-3)))
}
cat("END coords probe\n")
