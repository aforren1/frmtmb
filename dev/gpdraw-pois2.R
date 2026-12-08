# Lane gpdraw: predict(output = "probability") on the poisson fields of
# dev/gpdraw-pois.R, P(Y <= q | the replicate's mu) at rows 10 and m / 2,
# whose spread over the replicates is mu's spread without the poisson
# noise; compared with the ISREFP lines of dev/gpdraw-isref.R (same data,
# same q). ndraws N, set.seed(1).
# Args: arm (base|lane) m N
args <- commandArgs(TRUE)
arm <- args[1]
m <- as.integer(args[2])
N <- as.integer(args[3])
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gpdraw-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "brms",
    as.character(packageVersion("brms")), "\n")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(5480)
d <- data.frame(x = sort(stats::runif(m, 0, 10)))
d$g <- factor(sample(rep(1:10, length.out = m)))
u <- stats::rnorm(10, 0, 0.4)
d$y <- stats::rpois(m, exp(1 + sin(d$x) + u[d$g]))
rows <- c(10L, m %/% 2L)
qq <- if (m == 60L) c(17L, 1L) else c(2L, 1L)
nd <- d[rows, c("x", "g")]
routes <- list(ml = list(), reml = list(REML = TRUE),
               profile = list(control = frmtmb_control(profile = TRUE)))
for (rt in names(routes)) {
  a <- c(list(bf(y ~ gp(x) + (1 | g)), data = d, family = poisson()),
         routes[[rt]])
  fit <- quiet(do.call(frm, a))
  set.seed(1)
  p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = N,
                     output = "probability", q = qq))
  cat(sprintf("POISP %s %d %s | P(Y <= %s) sd %s mean %s\n", arm, m, rt,
              paste(qq, collapse = ","),
              paste(sprintf("%.4f", apply(p, 2, stats::sd)), collapse = " "),
              paste(sprintf("%.4f", colMeans(p)), collapse = " ")))
}
cat("DONE\n")
