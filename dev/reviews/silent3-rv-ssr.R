# Review of lane silent3: does smooth_sd_start()'s retry change, or the
# check on sd_up_escape()'s kept run, move any fit? Objective and
# parameters printed to 17 digits on both arms.
#   Rscript dev/reviews/silent3-rv-ssr.R <before|after>
arm <- commandArgs(trailingOnly = TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "arm", arm, "\n")
ssr_data <- function(seed) {
  set.seed(seed)
  d <- NULL
  utils::capture.output(d <- suppressMessages(
    mgcv::gamSim(eg = 6, n = 200, verbose = FALSE)))
  d$z <- stats::runif(nrow(d))
  d$g <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
  d$g8 <- factor(sample(letters[1:8], nrow(d), TRUE))
  d$gr <- factor(rep(1:20, length.out = nrow(d)))
  d$y <- d$y + 0.6 * stats::rnorm(20)[d$gr]
  d
}
run <- function(expr) {
  w <- character()
  v <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, substr(conditionMessage(c), 1, 50))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage")),
  error = function(e) structure(conditionMessage(e), class = "err"))
  list(v = v, w = unique(w))
}
p17 <- function(x) formatC(x, digits = 17, format = "g")
models <- list(
  gs2 = function(d) frm(y ~ s(x1) + s(x2), data = d),
  gs4re = function(d) frm(y ~ s(x0) + s(x1) + s(x2) + s(x3) + (1 | gr),
                          data = d),
  fs = function(d) frm(y ~ s(x1) + s(x2, by = g) + g, data = d),
  nlexp = function(d) {
    d$y <- 1000 * exp(1 + 0.15 * (d$y - mean(d$y)) / stats::sd(d$y)) *
      exp(stats::rnorm(nrow(d), 0, 0.05))
    frm(bf(y ~ exp(B), B ~ s(x1) + s(x2), nl = TRUE), data = d)
  },
  big = function(d) {
    d$y <- d$y * 1000
    frm(y ~ s(x1) + s(x2) + s(x3), data = d)
  },
  small = function(d) {
    d$y <- d$y / 1000
    frm(y ~ s(x0) + s(x1) + s(x2), data = d)
  })
for (seed in 1:6) {
  d <- ssr_data(seed)
  for (nm in names(models)) {
    set.seed(100 + seed)
    r <- run(models[[nm]](d))
    if (inherits(r$v, "err")) {
      cat(sprintf("seed %d %-6s ERROR %s\n", seed, nm, substr(r$v, 1, 80)))
      next
    }
    f <- r$v
    cat(sprintf("seed %d %-6s obj %s ssr %s esc %s theta %s W[%s]\n", seed, nm,
                p17(f$opt$objective),
                if (is.null(f$opt$smooth_sd_refit)) "-" else
                  format(f$opt$smooth_sd_refit[["gain"]], digits = 4),
                if (is.null(f$opt$sd_escape)) "-" else
                  format(f$opt$sd_escape[["gain"]], digits = 4),
                paste(format(f$estimates$theta, digits = 6), collapse = " "),
                paste(r$w, collapse = "; ")))
  }
}
cat("DONE\n")
