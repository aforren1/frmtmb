# Lane gp, 5679 (= 5014): a separated fit beside the gp() white-limit gate.
# The QSEP rows of dev/reviews/rel084-review-sepgp2.R: bernoulli
# y ~ g + gp(x, k = 5), n 200, a field with length scale 0.7 on [0, 10],
# level "c" of g all 1; seeds 1 to 8. Prints the code and every condition
# the fit raised (W warning, M message; "(bnd)" a frmtmb_boundary_fit).
# Args: arm (base|lane) [seeds] [jitter k list]
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "base"
seeds <- if (length(args) > 1) eval(parse(text = args[2])) else 1:8
jits <- if (length(args) > 2) eval(parse(text = args[3])) else 0
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gp-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
conds_of <- function(expr) {
  said <- character(0)
  v <- tryCatch(withCallingHandlers(expr,
    warning = function(w) {
      said <<- c(said, paste0("W:", class(w)[1]))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      said <<- c(said, paste0("M:", class(m)[1],
                              if (inherits(m, "frmtmb_boundary_fit")) "(bnd)"))
      invokeRestart("muffleMessage")
    }), error = function(e) {
      said <<- c(said, paste0("E:", conditionMessage(e))); NULL
    })
  list(v = v, said = said)
}
field <- function(seed, n) {
  set.seed(seed)
  x <- sort(runif(n, 0, 10))
  K <- exp(-outer(x, x, "-")^2 / (2 * 0.7^2)) + diag(1e-8, n)
  list(x = x, f = as.vector(t(chol(K)) %*% rnorm(n)))
}
for (s in seeds) for (k in jits) {
  fl <- field(9800 + s, 200)
  g <- factor(sample(c("a", "b", "c"), 200, TRUE))
  p <- plogis(1.5 * fl$f)
  y <- rbinom(200, 1, p)
  y[g == "c"] <- 1L
  d <- data.frame(x = fl$x * (1 + 2e-15 * k), g = g, y = y)
  r <- conds_of(frm(y ~ g + gp(x, k = 5), family = bernoulli(), data = d))
  f <- r$v
  wh <- NA
  if (!is.null(f)) for (bk in f$frame$re_blocks) if (identical(bk$covstruct, "hsgp")) {
    wh <- ns$gp_basis_white(bk, f$estimates$theta[bk$theta_idx])
  }
  cat(sprintf("QSEP %s seed %d jit %d | code %s | white %s | conv_classes [%s] | %s\n", arm, s, k,
              if (is.null(f)) NA else f$opt$convergence, wh,
              if (is.null(f)) "" else paste(f$cache$conv_classes, collapse = ","),
              paste(r$said, collapse = " ")))
}
cat("DONE\n")
