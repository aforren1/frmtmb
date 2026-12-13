# the collision construction (two ys gp() fields that trade exactly beside
# y2's white gp(x, k = 6)) over 20 ulp draws of ys, check at fit and
# waiting: level, se_first, the reading with only the records' holds
`%||%` <- function(x, y) if (is.null(x)) y else x
.libPaths(c(Sys.getenv("PROBE_LIB"), "C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
real <- get("se_check_at_fit", ns)
set.seed(5)
d <- data.frame(x = round(stats::runif(60, 0, 6), 1),
                f = factor(rep(c("a", "b", "c"), length.out = 60)))
set.seed(31)
d$y2 <- 1 + cos(d$x) * (d$f == "a") + stats::rnorm(60, 0, 0.4)
set.seed(41)
d$ys <- 1 + 0.5 * d$x + stats::rnorm(60, 0, 0.2)
fo <- mvbf(bf(ys ~ gp(x, k = 6, c = 5/4) + gp(x, k = 6, c = 1.25)),
           bf(y2 ~ gp(x, k = 6))) + set_rescor(FALSE)
for (w in c(FALSE, TRUE)) {
  assignInNamespace("se_check_at_fit", if (w) function(fit) FALSE else real, ns)
  for (k in 0:19) {
    dk <- d
    dk$ys <- d$ys * (1 + 2e-15 * k)
    t0 <- proc.time()[[3]]
    fit <- suppressWarnings(suppressMessages(frm(fo, data = dk)))
    el <- proc.time()[[3]] - t0
    on <- ns$outer_par_names(fit)
    y2b <- Filter(function(b) identical(fit$frame$linpreds[[ns$gp_block_lp(b, fit$frame)]]$resp, "y2"), fit$frame$re_blocks)
    y2n <- unlist(lapply(y2b, function(b) ns$gp_block_outer(fit, b)))
    H <- ns$cert_flat_hessian(fit$obj, fit$opt$par)$H
    free0 <- which(!on %in% y2n)
    r0 <- ns$cert_flat_read(H[free0, free0, drop = FALSE])
    fl <- fit$cert$evidence$flat
    if (k == 0) cat("y2 block:", y2n, "| free:", ns$cert_flat_names(fit)[free0], "\n")
    cat(sprintf("%s k=%2d level %-12s se %-8s se_first %-5s flat %-5s ratio %9.3g | r0 %10.3g flat %-5s | named %s | lost %s | %.1fs\n",
                if (w) "WAIT" else "FIT ", k, fit$cert$level, fit$cert$evidence$se,
                format(fl$se_first), format(fl$flat), fl$ratio %||% NA, r0$ratio, r0$flat,
                paste(fit$cache$cert_named, collapse = ","),
                paste(names(fit$cert$evidence$se_lost), collapse = ","), el))
  }
}
assignInNamespace("se_check_at_fit", real, ns)
cat("PROBEC DONE\n")
