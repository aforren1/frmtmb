# Lane dcond (design round d089), phase 1a, item 2: the place where the
# SE re-measure (se_axis_remeasure()) and the centered Hessian
# (fit_outer_hessian() along outer_re_basis()) read different
# coordinates. se_axis_remeasure() returns NULL for a Hessian taken in
# the centered coordinates, by design; R/se-check.R says such a fit's
# unresolved threshold row is lost "flat" on 11 of 20 draws. This runs
# the case: the cumulative REML design of test-se-axis.R (x..x^7 on
# [1, 2], 300 rows, 30 groups, K = 3) with a random slope on
# v = 2000 + 3 z, 20 draws moving x by k ulps (k = 0..19), and records
# whether each threshold has a finite SE, whether the Hessian the SE
# path read was centered, and the warning classes.
#
# Run: Rscript dev/dcond-axisgap-probe.R > dev/dcond-out/axisgap-probe.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 200)
ns <- asNamespace("frmtmb")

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

rows <- list()
for (k in 0:19) {
  d <- gap_data(k)
  w <- character(0)
  wm <- character(0)
  fit <- withCallingHandlers(
    frm(yc ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 + v | g),
        family = cumulative(), data = d, REML = TRUE),
    warning = function(cnd) {
      w <<- c(w, class(cnd)[1L])
      wm <<- c(wm, substr(conditionMessage(cnd), 1L, 400L))
      invokeRestart("muffleWarning")
    },
    message = function(cnd) invokeRestart("muffleMessage"))
  se <- suppressWarnings(sqrt(diag(vcov(fit))))
  pn <- names(fit$opt$par)
  U <- get("outer_re_basis", envir = ns)(fit)
  kept <- fit$obj$env$.frmtmb_outer_h$h
  rows[[k + 1L]] <- data.frame(
    k = k, np = length(pn), centered = !is.null(U),
    hess_centered = !is.null(kept$J),
    routeb = !is.null(fit$opt$prefit_point),
    conv = fit$opt$convergence,
    se_finite = sum(is.finite(se)), se_n = length(se),
    se_names_lost = paste(names(se)[!is.finite(se)], collapse = ","),
    warn = paste(unique(w), collapse = ","))
  if (length(wm)) cat("k =", k, "warning:", wm[1L], "\n")
  # the warning's claim, that a step along tau_raw_1 raises the
  # log-likelihood: the largest fall of the objective over steps of
  # 1e-4 to 10 either way, the other parameters held
  if (k %in% c(0L, 1L, 2L, 4L)) {
    p0 <- fit$opt$par
    f0 <- fit$obj$fn(p0)
    j <- which(names(p0) == "tau_raw")[1L]
    if (is.na(j)) j <- 1L
    fall <- max(vapply(c(-1, 1) %x% 10^(-4:1), function(h) {
      p <- p0
      p[j] <- p[j] + h
      f0 - fit$obj$fn(p)
    }, 0))
    cat(sprintf("k = %d %s at %.6g: largest fall of the objective %.3e\n",
                k, names(p0)[j], p0[j], fall))
    fit$obj$fn(p0)
  }
}
all <- do.call(rbind, rows)
utils::write.table(all, "dev/dcond-out/axisgap-probe.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE)
cat("BEGIN axis gap probe\n")
print(all, row.names = FALSE)
cat(sprintf(paste("draws %d | centered basis %d | Hessian read centered %d",
                  "| route b %d | any SE lost %d | warned %d\n"),
            nrow(all), sum(all$centered), sum(all$hess_centered),
            sum(all$routeb), sum(all$se_finite < all$se_n),
            sum(nzchar(all$warn))))
cat("END axis gap probe\n")
