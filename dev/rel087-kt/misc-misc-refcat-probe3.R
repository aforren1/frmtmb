# mixture(refcat = NA) beyond two gaussian components: three components,
# ordinal components, and latent classes (groups = ~g); each against
# its reference-category fit's logLik. Usage:
# Rscript misc-refcat-probe3.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else "C:/Users/adf44/source/r/rellib-r26"
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
sink(out)
run <- function(lab, expr) {
  ws <- character()
  r <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, substr(conditionMessage(w), 1, 110))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    cat(lab, "ERROR:", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(r)) {
    cat(lab, ": logLik", format(as.numeric(logLik(r)), digits = 12),
        " warnings", length(ws), "\n")
    for (w in unique(ws)) cat("   ", w, "\n")
  }
  r
}
set.seed(3)
n <- 600
x <- rnorm(n)
eta <- cbind(0, 0.5 + 0.7 * x, -0.2 - 0.5 * x)
P <- exp(eta) / rowSums(exp(eta))
k <- apply(P, 1, function(p) sample.int(3, 1, prob = p))
d <- data.frame(x = x, y = rnorm(n, c(-3, 0, 3)[k], 0.8))
run("K = 3, refcat = NA", frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x, theta3 ~ x),
    family = mixture(gaussian(), gaussian(), gaussian(), refcat = NA),
    data = d))
run("K = 3, reference 1", frm(bf(y ~ 1, theta2 ~ x, theta3 ~ x),
    family = mixture(gaussian(), gaussian(), gaussian()), data = d))
set.seed(5)
do <- data.frame(x = rnorm(300))
cls <- rbinom(300, 1, plogis(0.3 + 0.6 * do$x))
lat <- ifelse(cls == 1, 1.5 * do$x + 1, -do$x - 1) + rlogis(300)
do$y <- findInterval(lat, c(-1.5, 0, 1.5)) + 1
run("ordinal, refcat = NA", frm(bf(y ~ x, theta1 ~ x, theta2 ~ x),
    family = mixture(cumulative(), cumulative(), refcat = NA), data = do))
run("ordinal, reference 1", frm(bf(y ~ x, theta2 ~ x),
    family = mixture(cumulative(), cumulative()), data = do))
set.seed(4)
n_g <- 60
cg <- rbinom(n_g, 1, 0.4) + 1
dg <- data.frame(g = factor(rep(seq_len(n_g), each = 5)),
                 z = rep(rnorm(n_g), each = 5))
dg$y <- rnorm(nrow(dg), c(0, 4)[cg[as.integer(dg$g)]], 1)
run("groups, refcat = NA", frm(bf(y ~ 1, theta1 ~ z, theta2 ~ z),
    family = mixture(gaussian(), gaussian(), groups = ~g, refcat = NA),
    data = dg))
run("groups, reference 1", frm(bf(y ~ 1, theta2 ~ z),
    family = mixture(gaussian(), gaussian(), groups = ~g), data = dg))
sink()
