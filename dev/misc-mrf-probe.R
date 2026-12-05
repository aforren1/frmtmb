# Item 3 (brms #1935): a factor matrix in newdata, as the matrix
# predictor of an mrf smooth (s(node, by = weight, bs = "mrf")). brms
# 2.24.0's test case, fitted, then predicted on new rows.
# Usage: Rscript misc-mrf-probe.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "brms",
    as.character(packageVersion("brms")), "\n")
G <- 4L
nodes <- paste0("n", seq_len(G))
make_data <- function(weights, y = NULL) {
  out <- data.frame(y = if (is.null(y)) {
    as.numeric(weights %*% seq(0.1, 0.4, by = 0.1))
  } else y)
  node <- factor(rep(nodes, each = nrow(weights)), levels = nodes)
  dim(node) <- dim(weights)
  out$node <- node
  out$weight <- weights
  out
}
set.seed(1935)
W <- rbind(diag(G), diag(G), diag(G),
           matrix(stats::rexp(40 * G), 40, G))
W <- W / rowSums(W)
f_true <- c(0.1, 0.5, 0.2, -0.3)
dat <- make_data(W, y = drop(W %*% f_true) + stats::rnorm(nrow(W), 0, 0.1))
P <- crossprod(diff(diag(G)))
form <- y ~ 0 + s(node, by = weight, bs = "mrf", k = 4,
                  xt = list(penalty = P))
run <- function(lab, expr) {
  r <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    cat("  WARN", lab, ":", conditionMessage(w), "\n")
    invokeRestart("muffleWarning")
  }), error = function(e) {
    cat("  ERROR", lab, ":", conditionMessage(e), "\n")
    NULL
  })
  r
}
fit <- run("fit", frm(bf(form), data = dat))
if (!is.null(fit)) {
  cat("logLik", format(as.numeric(logLik(fit)), digits = 10), "\n")
  e_in <- run("fitted", fitted(fit)[, "Estimate"])
  e_nd <- run("fitted newdata = dat",
              fitted(fit, newdata = dat)[, "Estimate"])
  if (!is.null(e_in) && !is.null(e_nd)) {
    cat("fitted vs newdata = dat, max rel:",
        format(max(abs(e_nd - e_in)) / max(abs(e_in)), digits = 3), "\n")
  }
  unit <- make_data(diag(G))
  f_unit <- run("unit rows", fitted(fit, newdata = unit)[, "Estimate"])
  new_w <- rbind(c(0.5, 0.5, 0, 0), c(0, 0, 1, 0), rep(0.25, G))
  nd <- make_data(new_w)
  e_new <- run("new rows", fitted(fit, newdata = nd)[, "Estimate"])
  if (!is.null(f_unit) && !is.null(e_new)) {
    cat("new rows vs weighted unit rows, max abs:",
        format(max(abs(e_new - drop(new_w %*% f_unit))), digits = 3),
        " scale", format(max(abs(f_unit)), digits = 3), "\n")
    print(rbind(frmtmb = e_new, weighted = drop(new_w %*% f_unit)))
  }
  e_sub <- run("subset", fitted(fit, newdata = dat[1:3, ])[, "Estimate"])
  if (!is.null(e_sub)) {
    cat("subset vs fitted rows 1:3, max abs:",
        format(max(abs(e_sub - e_in[1:3])), digits = 3), "\n")
  }
  e_one <- run("one row", fitted(fit, newdata = make_data(rbind(c(1, 0, 0,
                                                                  0))))[, "Estimate"])
  if (!is.null(e_one)) cat("one row:", e_one, " unit 1:", f_unit[1], "\n")
  chard <- nd
  chard$node <- matrix(as.character(chard$node), nrow(new_w), G)
  e_chr <- run("character matrix", fitted(fit, newdata = chard)[, "Estimate"])
  if (!is.null(e_chr) && !is.null(e_new)) {
    cat("character matrix vs factor matrix, max abs:",
        format(max(abs(e_chr - e_new)), digits = 3), "\n")
  }
  pp <- run("predict newdata", predict(fit, newdata = nd))
  if (!is.null(pp)) print(pp)
  # mgcv on the same model as the reference for the fitted function
  g <- mgcv::gam(form, data = dat, method = "ML")
  cat("mgcv gam new rows:", predict(g, newdata = nd), "\n")
}
# a plain (vector) mrf over the same levels, predicted on newdata
dv <- data.frame(node = factor(sample(nodes, 80, TRUE), levels = nodes))
dv$y <- f_true[as.integer(dv$node)] + stats::rnorm(80, 0, 0.1)
fv <- run("vector fit", frm(bf(y ~ s(node, bs = "mrf",
                                     xt = list(penalty = P))), data = dv))
if (!is.null(fv)) {
  ev <- run("vector newdata", fitted(fv, newdata = data.frame(
    node = factor(nodes, levels = nodes)))[, "Estimate"])
  cat("vector mrf newdata:", ev, "\n")
  # a newdata factor with an unused extra level (brms 2.24.0 checks only
  # levels in use)
  ndx <- data.frame(node = factor(nodes[1:2], levels = c(nodes, "n9")))
  ex <- run("unused extra level", fitted(fv, newdata = ndx)[, "Estimate"])
  if (!is.null(ex)) cat("unused extra level:", ex, "\n")
}
sink()
