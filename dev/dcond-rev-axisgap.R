# Reviewer (d089 dcond): rerun the MEDIUM (dev/dcond-axisgap-probe.R)
# on the lane's draws k = 0..19 and on NEW draws k = 20..39, and try to
# show its cause is not the one the lane names.
#
# Per draw, three arms:
#   default   the lane's fit, as dev/dcond-axisgap-probe.R makes it
#   polished  the default fit's point polished (1-D along tau_raw_1, then
#             nlminb in the diagonal scale of a FD Hessian); the gain in
#             the objective is recorded; then frm() refit with
#             start = that point (par_template() edited). If the loss of
#             SEs follows the point, the cause is where the fit stops.
#   nocenter  outer_re_basis() replaced, in this process only, by a
#             function returning NULL, so the SE Hessian is differenced in
#             par_units and se_axis_remeasure() runs (the lane's named
#             cause removed). If the loss persists, the cause is not the
#             skipped re-measure.
# Run: Rscript dev/dcond-rev-axisgap.R > dev/dcond-rev-axisgap.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 220)
ns <- asNamespace("frmtmb")
orig_orb <- get("outer_re_basis", envir = ns)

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
run_fit <- function(d, start = NULL) {
  w <- character(0)
  fit <- withCallingHandlers(
    frm(fml, family = cumulative(), data = d, REML = TRUE, start = start),
    warning = function(cnd) {
      w <<- c(w, class(cnd)[1L]); invokeRestart("muffleWarning")
    },
    message = function(cnd) invokeRestart("muffleMessage"))
  se <- suppressWarnings(sqrt(diag(vcov(fit))))
  kept <- fit$obj$env$.frmtmb_outer_h$h
  list(fit = fit, warn = paste(unique(w), collapse = ","),
       lost = sum(!is.finite(se)), nse = length(se),
       lostx = sum(!is.finite(se[grepl("^x", names(se))])),
       centered = !is.null(kept$J), obj = fit$opt$objective,
       tau1 = fit$opt$par[which(names(fit$opt$par) == "tau_raw")[1L]])
}
polish <- function(fit) {
  obj <- fit$obj
  p0 <- fit$opt$par
  f0 <- obj$fn(p0)
  j <- which(names(p0) == "tau_raw")[1L]
  f1d <- function(t) { p <- p0; p[j] <- t; obj$fn(p) }
  o1 <- stats::optimize(f1d, p0[j] + c(-3000, 3000), tol = 1e-8)
  p1 <- p0; p1[j] <- o1$minimum
  if (o1$objective > f0) p1 <- p0
  gr <- function(p) as.numeric(obj$gr(p))
  np <- length(p1)
  Hd <- vapply(seq_len(np), function(i) {
    e <- numeric(np); e[i] <- 1e-4
    (gr(p1 + e)[i] - gr(p1 - e)[i]) / 2e-4
  }, 0)
  sc <- sqrt(pmax(abs(Hd), 1e-12))
  o2 <- stats::nlminb(p1, function(p) obj$fn(p), gr, scale = sc,
                      control = list(rel.tol = 1e-15, x.tol = 0,
                                     eval.max = 3000, iter.max = 2000))
  p2 <- if (o2$objective < obj$fn(p1)) o2$par else p1
  f2 <- obj$fn(p2)
  obj$fn(p0)
  list(p = stats::setNames(p2, names(p0)), gain1 = f0 - f1d(p1[j]),
       gain = f0 - f2, dtau = p2[j] - p0[j], gmax = max(abs(gr(p2))))
}

rows <- list()
for (k in 0:39) {
  d <- gap_data(k)
  a <- run_fit(d)
  pz <- tryCatch(polish(a$fit), error = function(e) NULL)
  b <- NULL
  if (!is.null(pz)) {
    st <- par_template(a$fit)
    pn <- names(pz$p)
    st$theta[] <- pz$p[pn == "theta"]
    st$tau_raw[] <- pz$p[pn == "tau_raw"]
    b <- tryCatch(run_fit(d, start = st), error = function(e) {
      cat("k", k, "start refit error:", conditionMessage(e), "\n"); NULL })
  }
  assignInNamespace("outer_re_basis", function(fit) NULL, "frmtmb")
  cc <- tryCatch(run_fit(d), error = function(e) {
    cat("k", k, "nocenter error:", conditionMessage(e), "\n"); NULL })
  assignInNamespace("outer_re_basis", orig_orb, "frmtmb")
  rows[[k + 1L]] <- data.frame(
    k = k, new = k >= 20,
    def_lost = a$lost, def_lostx = a$lostx, def_cent = a$centered,
    def_warn = a$warn, def_obj = sprintf("%.10f", a$obj),
    def_tau1 = sprintf("%.9f", a$tau1),
    gain_1d = if (is.null(pz)) NA else signif(pz$gain1, 4),
    gain = if (is.null(pz)) NA else signif(pz$gain, 4),
    dtau = if (is.null(pz)) NA else signif(pz$dtau, 4),
    pol_gmax = if (is.null(pz)) NA else signif(pz$gmax, 3),
    st_lost = if (is.null(b)) NA else b$lost,
    st_lostx = if (is.null(b)) NA else b$lostx,
    st_warn = if (is.null(b)) NA else b$warn,
    st_obj_minus_def = if (is.null(b)) NA else signif(b$obj - a$obj, 4),
    st_tau1 = if (is.null(b)) NA else sprintf("%.6f", b$tau1),
    nc_lost = if (is.null(cc)) NA else cc$lost,
    nc_lostx = if (is.null(cc)) NA else cc$lostx,
    nc_cent = if (is.null(cc)) NA else cc$centered,
    nc_warn = if (is.null(cc)) NA else cc$warn)
  cat(sprintf("k %2d def lost %d warn [%s] | gain %.3e dtau %.3g | start: lost %s | nocenter: lost %s cent %s\n",
              k, a$lost, a$warn, pz$gain %||% NA, pz$dtau %||% NA,
              if (is.null(b)) NA else b$lost, if (is.null(cc)) NA else cc$lost,
              if (is.null(cc)) NA else cc$centered))
}
all <- do.call(rbind, rows)
utils::write.table(all, "dev/dcond-rev-axisgap.tsv", sep = "\t", quote = FALSE,
                   row.names = FALSE)
cat("BEGIN rev axisgap\n")
print(all, row.names = FALSE)
for (nw in c(FALSE, TRUE)) {
  x <- all[all$new == nw, ]
  cat(sprintf(paste("%s draws %d | default: any SE lost %d, x SEs lost %d, warned %d, centered %d",
                    "| polished gain min %.3e max %.3e | start-at-polished: lost %d warned %d",
                    "| nocenter: lost %d warned %d centered %d\n"),
              if (nw) "NEW k=20..39" else "LANE k=0..19", nrow(x),
              sum(x$def_lost > 0), sum(x$def_lostx > 0), sum(nzchar(x$def_warn)),
              sum(x$def_cent), min(x$gain, na.rm = TRUE), max(x$gain, na.rm = TRUE),
              sum(x$st_lost > 0, na.rm = TRUE), sum(nzchar(x$st_warn), na.rm = TRUE),
              sum(x$nc_lost > 0, na.rm = TRUE), sum(nzchar(x$nc_warn), na.rm = TRUE),
              sum(x$nc_cent, na.rm = TRUE)))
}
cat("distinct default objectives:", length(unique(all$def_obj)),
    " distinct default tau1:", length(unique(all$def_tau1)), "\n")
cat("END rev axisgap\n")
