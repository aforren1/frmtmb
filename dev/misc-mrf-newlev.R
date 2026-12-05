# mrf smooths and newdata levels: a new level used in a vector mrf, in a
# factor-matrix mrf (weight 0 and weight > 0), an unused extra level,
# and a character matrix. Usage: Rscript misc-mrf-newlev.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "\n")
G <- 4L
nodes <- paste0("n", seq_len(G))
fmat <- function(lab, levels = nodes, nr = 1) {
  f <- factor(lab, levels = levels)
  dim(f) <- c(nr, length(lab) / nr)
  f
}
make_data <- function(weights, y = 0) {
  out <- data.frame(y = rep_len(y, nrow(weights)))
  out$node <- fmat(rep(nodes, each = nrow(weights)), nr = nrow(weights))
  out$weight <- weights
  out
}
set.seed(1935)
W <- rbind(diag(G), diag(G), diag(G), matrix(stats::rexp(40 * G), 40, G))
W <- W / rowSums(W)
dat <- make_data(W, drop(W %*% c(0.1, 0.5, 0.2, -0.3)) +
                   stats::rnorm(nrow(W), 0, 0.1))
P <- crossprod(diff(diag(G)))
show <- function(lab, expr) {
  r <- tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(lab, ":", if (is.numeric(r)) format(r, digits = 7) else r, "\n")
}
fit <- frm(bf(y ~ 0 + s(node, by = weight, bs = "mrf", k = 4,
                        xt = list(penalty = P))), data = dat)
unit <- fitted(fit, newdata = make_data(diag(G)))[, "Estimate"]
cat("unit rows:", format(unit, digits = 7), "\n")
w <- rbind(c(0.5, 0.5, 0, 0))
nd <- make_data(w)
show("factor matrix", fitted(fit, newdata = nd)[, "Estimate"])
ndc <- nd
ndc$node <- matrix(as.character(nd$node), 1, G)
show("character matrix", fitted(fit, newdata = ndc)[, "Estimate"])
nd0 <- nd
nd0$node <- fmat(c("n1", "n2", "n3", "n9"), c(nodes, "n9"))
show("new level n9 at weight 0", fitted(fit, newdata = nd0)[, "Estimate"])
nd1 <- make_data(rbind(c(0.5, 0, 0, 0.5)))
nd1$node <- fmat(c("n1", "n2", "n3", "n9"), c(nodes, "n9"))
show("new level n9 at weight 0.5", fitted(fit, newdata = nd1)[, "Estimate"])
ndu <- nd
ndu$node <- fmat(nodes, c(nodes, "n9"))
show("unused extra level", fitted(fit, newdata = ndu)[, "Estimate"])
ndr <- nd
ndr$node <- fmat(nodes, rev(nodes))
show("levels in another order", fitted(fit, newdata = ndr)[, "Estimate"])
dv <- data.frame(node = factor(sample(nodes, 80, TRUE), levels = nodes))
dv$y <- c(0.1, 0.5, 0.2, -0.3)[as.integer(dv$node)] + stats::rnorm(80, 0, 0.1)
fv <- frm(bf(y ~ s(node, bs = "mrf", xt = list(penalty = P))), data = dv)
show("vector mrf", fitted(fv, newdata = data.frame(node = nodes))[, "Estimate"])
show("vector mrf new level", fitted(fv, newdata = data.frame(
  node = c("n1", "n9")))[, "Estimate"])
show("vector mrf new level, factor", fitted(fv, newdata = data.frame(
  node = factor(c("n1", "n9"))))[, "Estimate"])
sink()
