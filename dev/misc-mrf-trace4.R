# Call stack of predict() with a character-matrix node in newdata.
# Usage: Rscript misc-mrf-trace4.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
G <- 4L
nodes <- paste0("n", seq_len(G))
make_data <- function(weights, y = 0) {
  out <- data.frame(y = rep_len(y, nrow(weights)))
  node <- factor(rep(nodes, each = nrow(weights)), levels = nodes)
  dim(node) <- dim(weights)
  out$node <- node
  out$weight <- weights
  out
}
set.seed(1935)
W <- rbind(diag(G), diag(G), diag(G), matrix(stats::rexp(40 * G), 40, G))
W <- W / rowSums(W)
dat <- make_data(W, drop(W %*% c(0.1, 0.5, 0.2, -0.3)) +
                   stats::rnorm(nrow(W), 0, 0.1))
P <- crossprod(diff(diag(G)))
fit <- frm(bf(y ~ 0 + s(node, by = weight, bs = "mrf", k = 4,
                        xt = list(penalty = P))), data = dat)
nd <- make_data(rbind(c(0.5, 0.5, 0, 0), c(0, 0, 1, 0)))
nd$node <- matrix(as.character(nd$node), 2, G)
tryCatch(withCallingHandlers(print(fitted(fit, newdata = nd)),
  error = function(e) {
    calls <- sys.calls()
    cat(paste(utils::tail(vapply(calls, function(cl)
      paste(deparse(cl, nlines = 1L), collapse = ""), ""), 30),
      collapse = "\n"), "\n")
  }), error = function(e) cat("ERROR:", conditionMessage(e), "\n"))
# a factor matrix with a level the fit never saw, in a cell of weight 0
nd2 <- make_data(rbind(c(0.5, 0.5, 0, 0)))
nd2$node <- factor(c("n1", "n2", "n3", "n9"), levels = c(nodes, "n9"))
dim(nd2$node) <- c(1, 4)
tryCatch(print(fitted(fit, newdata = nd2)),
         error = function(e) cat("new level ERROR:", conditionMessage(e), "\n"))
# mgcv on the same character matrix
g <- mgcv::gam(y ~ 0 + s(node, by = weight, bs = "mrf", k = 4,
                         xt = list(penalty = P)), data = dat, method = "ML")
tryCatch(cat("mgcv character matrix:", predict(g, newdata = nd), "\n"),
         error = function(e) cat("mgcv ERROR:", conditionMessage(e), "\n"))
sink()
