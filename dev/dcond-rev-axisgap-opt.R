# Reviewer (d089 dcond): the MEDIUM case refitted AT ITS MAXIMUM. The
# default fit stops 0.066 nats short along tau_raw_1
# (dev/dcond-rev-axisgap-check.R). Here each draw (k = 0..39) is refitted
# from the 1-D optimum along tau_raw_1 with autoscale = FALSE, twice:
#   opt       as the package does it (Hessian in the centered coordinates
#             when outer_re_basis() engages)
#   opt_nc    outer_re_basis() replaced by NULL in this process, so the
#             Hessian is taken in par_units and se_axis_remeasure() runs
# If the SE loss persists at the maximum under `opt` and goes under
# `opt_nc`, the lane's mechanism is a cause in its own right.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 200)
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
arm <- function(d, st) {
  w <- character(0)
  f <- withCallingHandlers(
    frm(fml, family = cumulative(), data = d, REML = TRUE, start = st,
        control = frmtmb_control(autoscale = FALSE)),
    warning = function(c) { w <<- c(w, class(c)[1L]); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  se <- suppressWarnings(sqrt(diag(vcov(f))))
  list(obj = f$opt$objective, lost = sum(!is.finite(se)),
       cent = !is.null(f$obj$env$.frmtmb_outer_h$h$J),
       tau = f$opt$par[which(names(f$opt$par) == "tau_raw")[1L]],
       se_tau = unname(se[grepl("Intercept\\[1\\]|tau", names(se))][1L]),
       warn = paste(unique(w), collapse = ","))
}
rows <- list()
for (k in 0:39) {
  d <- gap_data(k)
  fit <- suppressWarnings(suppressMessages(frm(fml, family = cumulative(), data = d, REML = TRUE)))
  p0 <- fit$opt$par; j <- which(names(p0) == "tau_raw")[1L]
  o1 <- stats::optimize(function(t) { p <- p0; p[j] <- t; as.numeric(fit$obj$fn(p)) },
                        p0[j] + c(-1, 3e4), tol = 1e-6)
  st <- par_template(fit); st$tau_raw[1] <- o1$minimum
  a <- tryCatch(arm(d, st), error = function(e) NULL)
  assignInNamespace("outer_re_basis", function(fit) NULL, "frmtmb")
  b <- tryCatch(arm(d, st), error = function(e) NULL)
  assignInNamespace("outer_re_basis", orb, "frmtmb")
  rows[[k + 1L]] <- data.frame(
    k = k, def_obj = fit$opt$objective,
    opt_gain = if (is.null(a)) NA else fit$opt$objective - a$obj,
    opt_lost = if (is.null(a)) NA else a$lost, opt_cent = if (is.null(a)) NA else a$cent,
    opt_tau = if (is.null(a)) NA else round(a$tau, 1), opt_warn = if (is.null(a)) NA else a$warn,
    opt_se_tau = if (is.null(a)) NA else signif(a$se_tau, 4),
    nc_gain = if (is.null(b)) NA else fit$opt$objective - b$obj,
    nc_lost = if (is.null(b)) NA else b$lost, nc_cent = if (is.null(b)) NA else b$cent,
    nc_warn = if (is.null(b)) NA else b$warn,
    nc_se_tau = if (is.null(b)) NA else signif(b$se_tau, 4))
  print(rows[[k + 1L]], row.names = FALSE)
}
all <- do.call(rbind, rows)
utils::write.table(all, "dev/dcond-rev-axisgap-opt.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("BEGIN at max\n")
cat(sprintf(paste("draws %d | refit at max: errors %d, gain over default min %.4e max %.4e,",
                  "centered %d, SE lost %d, warned %d | nocenter at max: errors %d, SE lost %d, warned %d, centered %d\n"),
            nrow(all), sum(is.na(all$opt_gain)), min(all$opt_gain, na.rm = TRUE),
            max(all$opt_gain, na.rm = TRUE), sum(all$opt_cent, na.rm = TRUE),
            sum(all$opt_lost > 0, na.rm = TRUE), sum(nzchar(all$opt_warn) & !is.na(all$opt_warn)),
            sum(is.na(all$nc_gain)), sum(all$nc_lost > 0, na.rm = TRUE),
            sum(nzchar(all$nc_warn) & !is.na(all$nc_warn)), sum(all$nc_cent, na.rm = TRUE)))
cat("tau SE at max (opt arm, finite):"); print(summary(all$opt_se_tau[is.finite(all$opt_se_tau)]))
cat("tau SE at max (nocenter arm, finite):"); print(summary(all$nc_se_tau[is.finite(all$nc_se_tau)]))
cat("END at max\n")
