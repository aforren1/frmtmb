# Lane routeb (dev/slopes2-mscost.R with this lane's libraries; base is
# rellib-r28, 0.88.0): the cost of the default's starts. Per cell:
# gaussian, poisson and gaussian REML; one slope (1 + x | g) or two
# (1 + x + x2 | g); n = 200, 1000, 5000 rows in n / 10 groups; x a
# calendar year (2000 + 3 z, which the ratio rule engages) or a plain
# column (z, which it does not); x2 an age (40 + 10 z2). frm() three times,
# the least elapsed time kept, and gc()'s max used over the three. Run
# both libraries at once, in the same window (dev/routeb-gridrun.sh), and
# pair the cells (dev/routeb-mscostsum.R).
# Usage: Rscript dev/routeb-mscost.R <lib|base> <out.tsv>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
out <- a[2]
mk <- function(n, kind, fam, seed = 1) {
  set.seed(seed)
  G <- n / 10
  g <- factor(rep(seq_len(G), each = 10))
  z <- stats::rnorm(n)
  z2 <- stats::rnorm(n)
  eta <- 0.5 + stats::rnorm(G, 0, 0.5)[g] +
    (0.3 + stats::rnorm(G, 0, 0.5)[g]) * z + stats::rnorm(G, 0, 0.3)[g] * z2
  y <- if (fam == "poisson") stats::rpois(n, exp(eta / 2)) else
    eta + stats::rnorm(n)
  data.frame(g = g, x = if (kind == "year") 2000 + 3 * z else z,
             x2 = 40 + 10 * z2, y = y)
}
hdr <- !file.exists(out)
for (n in c(200, 1000, 5000)) for (fam in c("gaussian", "poisson", "reml"))
  for (ns in 1:2) for (kind in c("year", "plain")) {
    d <- mk(n, kind, fam)
    fo <- if (ns == 1) y ~ x + (1 + x | g) else y ~ x + x2 + (1 + x + x2 | g)
    fm <- if (fam == "poisson") poisson() else gaussian()
    el <- numeric(0)
    invisible(gc(reset = TRUE))
    for (r in 1:3) {
      t0 <- proc.time()[["elapsed"]]
      f <- suppressWarnings(suppressMessages(
        frm(fo, data = d, family = fm, REML = fam == "reml")))
      el <- c(el, proc.time()[["elapsed"]] - t0)
    }
    mem <- sum(gc()[, 6])
    row <- data.frame(arm = a[1], n = n, fam = fam, slopes = ns, kind = kind,
                      t = min(el), mem = mem, ll = as.numeric(logLik(f)))
    utils::write.table(row, out, sep = "\t", quote = FALSE, row.names = FALSE,
                       col.names = hdr, append = !hdr)
    hdr <- FALSE
    cat(n, fam, ns, kind, min(el), "\n")
  }
cat("DONE\n")
