# Lane gpjoint: the grid on the lane build, two arms per row in one
# process, order alternating row by row:
#   off   the start functions of 259949fc (gp_marginal_cov(),
#         gp_marginal_joint(), gp_marginal_joint_max(), from
#         dev/gpjoint-out/gp-start-base.R = git show 259949fc:R/gp-start.R),
#         injected into the lane's namespace: 0.87.1's start
#   lane  the build
# with the reference of dev/gpjoint-grid.R's base run beside each row.
#   Rscript dev/gpjoint-fgrid.R <rows file> [k]
#   k: the response times 1 + 2e-15 k (a rounding of the data)
args <- commandArgs(TRUE)
kk <- if (length(args) > 1) as.integer(args[2]) else 0L
.libPaths(c("C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM fgrid | frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")),
    "| k", kk, "\n")
source("dev/gpjoint-data.R")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
nms <- c("gp_marginal_cov", "gp_marginal_joint", "gp_marginal_joint_max")
lane_f <- mget(nms, envir = ns)
e <- new.env()
sys.source("C:/Users/adf44/source/r/frmtmb-wt-gpjoint/dev/gpjoint-out/gp-start-base.R", envir = e, keep.source = FALSE)
off_f <- lapply(stats::setNames(nms, nms), function(nm) {
  f <- e[[nm]]
  environment(f) <- ns
  f
})
stopifnot(!identical(deparse(off_f$gp_marginal_joint),
                     deparse(lane_f$gp_marginal_joint)))
set_arm <- function(a) {
  fs <- if (a == "off") off_f else lane_f
  for (nm in nms) put(nm, fs[[nm]])
}
refs <- list()
for (f in Sys.glob("C:/Users/adf44/source/r/frmtmb-wt-gpjoint/dev/gpjoint-out/grid-base-*.log")) {
  for (l in grep("^REF ", readLines(f), value = TRUE)) {
    p <- strsplit(l, " +")[[1]]
    refs[[paste(p[2:6], collapse = ":")]] <- as.numeric(p[9])
  }
}
fitq <- function(...) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w), el = proc.time()[[3]] - t0)
}
rows <- readLines(args[1])
row <- 0L
for (key in rows) {
  r <- strsplit(key, ":")[[1]]
  m <- gpj_row(r[1], r[2], r[3], as.integer(r[4]), as.integer(r[5]))
  m$d$y <- m$d$y * (1 + 2e-15 * kk)
  row <- row + 1L
  arms <- if (row %% 2L) c("off", "lane") else c("lane", "off")
  res <- list()
  for (a in arms) {
    set_arm(a)
    res[[a]] <- fitq(m$fo, data = m$d, family = m$fam)
    set_arm("lane")
  }
  txt <- vapply(c("off", "lane"), function(a) {
    x <- res[[a]]
    if (inherits(x$fit, "error")) return(sprintf("%s ERROR", a))
    sprintf("%s %.10f c%d [%s] %.2f", a, as.numeric(logLik(x$fit)),
            x$fit$opt$convergence, paste(x$warn, collapse = ","), x$el)
  }, "")
  cat(sprintf("TRY %s | %s | ref %.6f\n", gsub(":", " ", key),
              paste(txt, collapse = " | "), refs[[key]] %||% NA_real_))
  flush.console()
}
cat("FGRID DONE\n")
