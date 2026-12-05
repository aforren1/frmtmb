# What brms does with mrf newdata: brm(empty = TRUE) and standata(newdata
# = ), on the cases of misc-mrf-newlev.R. Usage:
# Rscript misc-mrf-brms.R <arm> <out>; arm "224" (uplib-r87) or "223".
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
out <- a[2]
.libPaths(c(if (arm == "224") "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(brms))
sink(out)
cat("brms", as.character(packageVersion("brms")), "\n")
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
show <- function(lab, expr) {
  r <- tryCatch(expr, error = function(e) {
    paste("ERROR:", gsub("\n", " ", conditionMessage(e)))
  })
  cat(lab, ":", if (is.numeric(r)) format(r, digits = 7) else r, "\n")
}
fit <- brm(y ~ 0 + s(node, by = weight, bs = "mrf", k = 4,
                     xt = list(penalty = crossprod(diff(diag(4))))),
           data = dat, empty = TRUE)
zs <- function(nd) standata(fit, newdata = nd)$Zs_1_1
Zu <- zs(make_data(diag(G)))
w <- rbind(c(0.5, 0.5, 0, 0))
nd <- make_data(w)
show("factor matrix: Zs vs w %*% unit Zs, max abs",
     max(abs(zs(nd) - w %*% Zu)))
ndc <- nd
ndc$node <- matrix(as.character(nd$node), 1, G)
show("character matrix: max abs", max(abs(zs(ndc) - w %*% Zu)))
nd0 <- nd
nd0$node <- fmat(c("n1", "n2", "n3", "n9"), c(nodes, "n9"))
show("new level n9 at weight 0", zs(nd0))
nd1 <- make_data(rbind(c(0.5, 0, 0, 0.5)))
nd1$node <- fmat(c("n1", "n2", "n3", "n9"), c(nodes, "n9"))
show("new level n9 at weight 0.5", zs(nd1))
ndu <- nd
ndu$node <- fmat(nodes, c(nodes, "n9"))
show("unused extra level: max abs", max(abs(zs(ndu) - w %*% Zu)))
ndr <- nd
ndr$node <- fmat(nodes, rev(nodes))
show("levels in another order: max abs", max(abs(zs(ndr) - w %*% Zu)))
dv <- data.frame(node = factor(sample(nodes, 80, TRUE), levels = nodes))
dv$y <- c(0.1, 0.5, 0.2, -0.3)[as.integer(dv$node)] + stats::rnorm(80, 0, 0.1)
fv <- brm(y ~ s(node, bs = "mrf", xt = list(penalty = crossprod(diff(diag(4))))),
          data = dv, empty = TRUE)
zv <- function(nd) standata(fv, newdata = nd)$Zs_1_1
show("vector mrf, character", zv(data.frame(y = 0, node = nodes)))
show("vector mrf, factor", zv(data.frame(y = 0, node = factor(nodes))))
show("vector mrf new level", zv(data.frame(y = 0, node = c("n1", "n9"))))
show("vector mrf new level, factor", zv(data.frame(y = 0, node = factor(c("n1", "n9")))))
show("vector mrf unused level", zv(data.frame(y = 0, node = factor(c("n1", "n2"),
                                                            levels = c(nodes, "n9")))))
sink()
