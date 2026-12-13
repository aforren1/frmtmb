# Lane dcond (design round d089), punch round 1: how often optimize_obj()'s
# restart loop restarts a route (b) fit (dev/reviews/2026-12-09-dcond.md,
# MINOR 4). The loop reads the gradient at its own run's stop on the
# user's tape (R/fit.R:4412, inside optimize_obj()), before route (b)
# picks the pre-fit's point; so the count is taken where the loop runs,
# by tracing, not inferred from the gradient at the reported point.
#
# The case is dev/dcond-coords-probe.R's `routeb`: gaussian
# y ~ x + (1 + x | g), x = 2000 + 3 z, 400 rows, seed 101, x moved by k
# ulps, k = 0..19. Per fit: optimize_obj() calls, restart_result() calls
# (one per restart that returned), and whether the fit took route (b).
#
# Run: Rscript dev/dcond-routeb-restarts.R > dev/dcond-out/routeb-restarts.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
cnt <- new.env()
cnt$oo <- 0L
cnt$rr <- 0L
suppressMessages({
  trace("optimize_obj", tracer = quote(cnt$oo <- cnt$oo + 1L),
        where = asNamespace("frmtmb"), print = FALSE)
  trace("restart_result", tracer = quote(cnt$rr <- cnt$rr + 1L),
        where = asNamespace("frmtmb"), print = FALSE)
})
rows <- list()
for (k in 0:19) {
  set.seed(101)
  n <- 400
  g <- factor(rep(1:40, each = 10))
  z <- rnorm(n)
  b <- rnorm(40, 0, 0.5)[g]
  d <- data.frame(g = g, z = z)
  s <- rnorm(40, 0, 0.3)[g]
  d$y <- 1 + (0.5 + s) * z + b + rnorm(n)
  d$x <- (2000 + 3 * z) * (1 + 2e-15 * k)
  cnt$oo <- 0L
  cnt$rr <- 0L
  fit <- suppressWarnings(suppressMessages(
    frm(y ~ x + (1 + x | g), family = gaussian(), data = d)))
  rows[[k + 1L]] <- data.frame(k = k, optimize_obj = cnt$oo,
                               restart_result = cnt$rr,
                               routeb = !is.null(fit$opt$prefit_point))
}
all <- do.call(rbind, rows)
cat("BEGIN routeb restarts\n")
print(all, row.names = FALSE)
cat(sprintf(paste("fits %d, route (b) %d; restart_result() ran on %d fits,",
                  "%d to %d times; optimize_obj() calls per fit %d to %d\n"),
            nrow(all), sum(all$routeb), sum(all$restart_result > 0),
            min(all$restart_result), max(all$restart_result),
            min(all$optimize_obj), max(all$optimize_obj)))
cat("END routeb restarts\n")
