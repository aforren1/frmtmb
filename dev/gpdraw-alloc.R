# Lane gpdraw: which allocations of 1e5 bytes or more one joint draw
# makes, by the function that makes them, on the review's timing fixture
# (dev/reviews/gpdraw-rv-time.R: set.seed(5490 + m), m positions, 10
# groups, y ~ gp(x) + (1 | g), gaussian), ML and REML. Rprofmem with call
# stacks over one draw (after one warm-up draw); each allocation goes to
# the first frame of its stack, innermost first, that is not an R
# primitive wrapper. Also saves 5 draws' b to dev/gpdraw-out/alloc-<tag>.rds
# and, given a second tag, compares them bitwise.
# Args: tag m [compare-tag]
args <- commandArgs(TRUE)
tag <- args[1]
m <- as.integer(args[2])
cmp <- if (length(args) > 2) args[3] else NA
.libPaths(c("C:/Users/adf44/source/r/wt-gpdraw-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "tag", tag, "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(5490 + m)
d <- data.frame(x = sort(stats::runif(m, 0, 10)))
d$g <- factor(sample(rep(1:10, length.out = m)))
u <- stats::rnorm(10, 0, 0.5)
d$y <- 2 * sin(d$x) + u[d$g] + stats::rnorm(m, 0, 0.3)
keep <- list()
for (rt in c("ml", "reml")) {
  fit <- quiet(frm(bf(y ~ gp(x) + (1 | g)), data = d, family = gaussian(),
                   REML = rt == "reml"))
  set.seed(2)
  draw <- ns$predict_par_drawer(fit, TRUE, 6)
  bdraw <- ns$predict_b_drawer(fit, NULL, attr(draw, "delta"), 6, TRUE)
  keep[[rt]] <- lapply(1:5, function(s) bdraw(draw(s), s)$estimates$b)
  fs6 <- draw(6)
  f <- tempfile(fileext = ".txt")
  utils::Rprofmem(f, threshold = 1e5)
  invisible(bdraw(fs6, 6L))
  utils::Rprofmem(NULL)
  lines <- readLines(f)
  lines <- lines[grepl("^[0-9]+ :", lines)]
  by <- as.numeric(sub(" :.*", "", lines))
  stk <- sub("^[0-9]+ :", "", lines)
  skip <- c("matrix", "array", "vector", "numeric", "c", "t.default", "t",
            "as.vector", "diag", "outer", "%*%", "[", "[<-", "[.data.frame",
            "standardGeneric", ".local", "eval", "doTryCatch", "tryCatch",
            "tryCatchList", "tryCatchOne", "withCallingHandlers", "lapply",
            "FUN", "vapply", "do.call", "rep", "unlist", "rowsum",
            "rowsum.default", "methods::as", "as", "asMethod", "new",
            "initialize", "validObject")
  who <- vapply(strsplit(stk, " "), function(fr) {
    fr <- gsub("\"", "", fr)
    fr <- fr[nzchar(fr)]
    hit <- fr[!fr %in% skip]
    if (length(hit)) hit[1L] else if (length(fr)) fr[1L] else "?"
  }, "")
  tab <- tapply(by, who, sum)
  cnt <- table(who)
  o <- order(-tab)
  cat(sprintf("ALLOC %s %s m %d | %d allocations, %.1f MB\n", tag, rt, m,
              length(by), sum(by) / 2^20))
  for (i in o) {
    cat(sprintf("ALLOC %s %s   %-28s %3d  %7.1f MB\n", tag, rt,
                names(tab)[i], cnt[[names(tab)[i]]], tab[[i]] / 2^20))
  }
}
saveRDS(keep, sprintf("C:/Users/adf44/source/r/frmtmb-wt-gpdraw/dev/gpdraw-out/alloc-%s.rds", tag))
if (!is.na(cmp)) {
  other <- readRDS(sprintf("C:/Users/adf44/source/r/frmtmb-wt-gpdraw/dev/gpdraw-out/alloc-%s.rds", cmp))
  for (rt in names(keep)) {
    same <- vapply(1:5, function(s) identical(keep[[rt]][[s]],
                                              other[[rt]][[s]]), NA)
    cat(sprintf("BITWISE %s vs %s %s: %d of 5 draws identical\n", tag, cmp,
                rt, sum(same)))
  }
}
cat("DONE\n")
