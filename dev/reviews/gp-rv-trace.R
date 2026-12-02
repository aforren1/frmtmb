# Reviewer of lane gp, 6390: on rows of gp-rv-scope.R where the lane stays
# short inside the gate, which relin step ran? Wraps gp_mean_relin_par() and
# gp_profile_relin() to log whether each returned a start, and the descent
# that followed. Same data as gp-rv-scope.R (seed 74000 + 31 seed + n).
# Rows: "class:curve:n:seed" comma list.
args <- commandArgs(TRUE)
rows <- strsplit(strsplit(args[1], ",")[[1]], ":")
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real_mean <- ns$gp_mean_relin_par
real_prof <- ns$gp_profile_relin
log_ <- character(0)
put("gp_mean_relin_par", function(obj, frame, base) {
  q <- real_mean(obj, frame, base)
  log_ <<- c(log_, paste0("mean:", if (is.null(q)) "NULL" else "start"))
  q
})
put("gp_profile_relin", function(obj, frame, par) {
  f0 <- obj$fn(par)
  q <- real_prof(obj, frame, par)
  log_ <<- c(log_, paste0("prof:", if (is.null(q)) "NULL" else
    sprintf("start(f %.4f vs %.4f)", obj$fn(q), f0)))
  q
})
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x), step = function(x) 2 * (x > 5) - 1)
for (r in rows) {
  cl <- r[1]; cn <- r[2]; n <- as.integer(r[3]); seed <- as.integer(r[4])
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  z <- rnorm(n); e <- 0.02 * rnorm(n); f <- curves[[cn]]
  if (cl == "by") {
    g <- factor(sample(c("a", "b"), n, TRUE))
    d <- data.frame(x = x, z = z, g = g, y = f(x) + e)
    fo <- bf(y ~ g + gp(x, by = g), sigma ~ z)
  } else if (cl == "sz") {
    d <- data.frame(x = x, z = z, y = f(x) + e)
    fo <- bf(y ~ gp(x), sigma ~ s(z, k = 5))
  } else {
    d <- data.frame(x = x, z = z, y = f(x) + e)
    fo <- bf(y ~ gp(x), sigma ~ z)
  }
  log_ <- character(0)
  fit <- suppressWarnings(suppressMessages(frm(fo, data = d, family = gaussian())))
  cat(sprintf("TRACE %s %s %d %d | ll %.6f | gp_second %s | calls %s\n", cl, cn, n, seed,
              as.numeric(logLik(fit)), paste(fit$opt$gp_second, collapse = "/"),
              paste(log_, collapse = " ")))
  flush.console()
}
cat("DONE\n")
