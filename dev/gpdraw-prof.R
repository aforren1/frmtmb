# Lane gpdraw fix round: where one joint draw's time goes, on the review's
# timing fixture (dev/reviews/gpdraw-rv-time.R: set.seed(5490 + m), m
# positions, 10 groups, y ~ gp(x) + (1 | g), gaussian). Rprof over D draws
# of predict_b_drawer(), ML and REML; the top functions by self and total
# time, and the time per draw.
# Args: m D
args <- commandArgs(TRUE)
m <- as.integer(args[1])
D <- as.integer(args[2])
.libPaths(c("C:/Users/adf44/source/r/wt-gpdraw-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(5490 + m)
d <- data.frame(x = sort(stats::runif(m, 0, 10)))
d$g <- factor(sample(rep(1:10, length.out = m)))
u <- stats::rnorm(10, 0, 0.5)
d$y <- 2 * sin(d$x) + u[d$g] + stats::rnorm(m, 0, 0.3)
for (rt in c("ml", "reml")) {
  fit <- quiet(frm(bf(y ~ gp(x) + (1 | g)), data = d, family = gaussian(),
                   REML = rt == "reml"))
  set.seed(2)
  draw <- ns$predict_par_drawer(fit, TRUE, D)
  bdraw <- ns$predict_b_drawer(fit, NULL, attr(draw, "delta"), D, TRUE)
  f <- tempfile(fileext = ".out")
  utils::Rprof(f, interval = 0.01)
  t0 <- proc.time()[[3]]
  for (s in seq_len(D)) invisible(bdraw(draw(s), s))
  tb <- (proc.time()[[3]] - t0) / D
  utils::Rprof(NULL)
  sp <- utils::summaryRprof(f)
  cat(sprintf("PROF %s m %d | per draw %.4fs\n", rt, m, tb))
  tt <- sp$by.total
  print(utils::head(tt[, c("total.time", "total.pct")], 25))
}
cat("DONE\n")
