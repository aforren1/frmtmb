# Review of lane gpdraw: predict() cost on y ~ gp(x) + (1 | g), gaussian,
# at m positions, ML and REML, ndraws D at 2 rows, set.seed(1), one call
# (best of 2), plus the drawer alone per draw and the large allocations of
# one draw (Rprofmem, threshold 1e5 bytes), and the process's peak working
# set. Args: arm m D
args <- commandArgs(TRUE)
arm <- args[1]
m <- as.integer(args[2])
D <- as.integer(args[3])
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/rellib-r28", libs[-1])
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
peak <- function() {
  mi <- ps::ps_memory_info()
  sprintf("%.0f MB", (mi[["peak_wset"]] %||% NA) / 2^20)
}
`%||%` <- function(a, b) if (is.null(a)) b else a
set.seed(5490 + m)
d <- data.frame(x = sort(stats::runif(m, 0, 10)))
d$g <- factor(sample(rep(1:10, length.out = m)))
u <- stats::rnorm(10, 0, 0.5)
d$y <- 2 * sin(d$x) + u[d$g] + stats::rnorm(m, 0, 0.3)
nd <- d[c(10L, m %/% 2L), c("x", "g")]
for (rt in c("ml", "reml")) {
  t0 <- proc.time()[[3]]
  fit <- quiet(frm(bf(y ~ gp(x) + (1 | g)), data = d, family = gaussian(),
                   REML = rt == "reml"))
  tf <- proc.time()[[3]] - t0
  tp <- Inf
  for (r in 1:2) {
    set.seed(1)
    t0 <- proc.time()[[3]]
    p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = D))
    tp <- min(tp, proc.time()[[3]] - t0)
  }
  set.seed(2)
  draw <- ns$predict_par_drawer(fit, TRUE, D)
  t0 <- proc.time()[[3]]
  bdraw <- ns$predict_b_drawer(fit, NULL, attr(draw, "delta"), D, TRUE)
  tset <- proc.time()[[3]] - t0
  fs1 <- draw(1)
  t0 <- proc.time()[[3]]
  for (s in seq_len(D)) invisible(bdraw(draw(s), s))
  tb <- (proc.time()[[3]] - t0) / D
  f <- tempfile(fileext = ".txt")
  utils::Rprofmem(f, threshold = 1e5)
  invisible(bdraw(fs1, 1L))
  utils::Rprofmem(NULL)
  lines <- readLines(f)
  by <- suppressWarnings(as.numeric(sub(" :.*", "", lines)))
  cat(sprintf(paste0("TIME %s %s m %d | fit %.1fs | predict(ndraws %d) ",
                     "%.2fs | drawer setup %.2fs, per draw %.4fs | one draw: ",
                     "%d allocations >= 1e5 B, %.1f MB | peak %s | sd %s\n"),
              arm, rt, m, tf, D, tp, tset, tb, sum(!is.na(by)),
              sum(by, na.rm = TRUE) / 2^20, peak(),
              paste(sprintf("%.3f", apply(p, 2, stats::sd)), collapse = " ")))
}
cat("DONE\n")
