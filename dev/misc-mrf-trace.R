# Where does the factor-matrix mrf fit stop, and does a numeric matrix
# predictor (mgcv's summation convention) fit?
# Usage: Rscript misc-mrf-trace.R <out> [lib]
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
set.seed(1935)
W <- rbind(diag(G), diag(G), diag(G), matrix(stats::rexp(40 * G), 40, G))
W <- W / rowSums(W)
dat <- data.frame(y = drop(W %*% c(0.1, 0.5, 0.2, -0.3)) +
                    stats::rnorm(nrow(W), 0, 0.1))
node <- factor(rep(nodes, each = nrow(W)), levels = nodes)
dim(node) <- dim(W)
dat$node <- node
dat$weight <- W
P <- crossprod(diff(diag(G)))
tr <- function(lab, expr) {
  cat("\n##", lab, "\n")
  withCallingHandlers(
    tryCatch(expr, error = function(e) cat("ERROR:", conditionMessage(e), "\n")),
    error = function(e) {
      calls <- sys.calls()
      cat(paste(utils::tail(vapply(calls, function(cl)
        paste(deparse(cl, nlines = 1L), collapse = ""), ""), 25),
        collapse = "\n"), "\n")
    })
}
tr("factor matrix, mrf", frm(bf(y ~ 0 + s(node, by = weight, bs = "mrf",
                                          k = 4, xt = list(penalty = P))),
                             data = dat, dry_run = "frame"))
dat$X <- matrix(stats::runif(nrow(W) * 3), nrow(W), 3)
dat$L <- matrix(1 / 3, nrow(W), 3)
tr("numeric matrix, tp", frm(bf(y ~ s(X, by = L, k = 5)), data = dat,
                             dry_run = "frame"))
tr("brms make_standata, factor matrix", {
  sd <- brms::make_standata(y ~ 0 + s(node, by = weight, bs = "mrf", k = 4,
                                      xt = list(penalty = P)), data = dat)
  cat("brms Zs_1_1 dim:", dim(sd$Zs_1_1), "\n")
})
sink()
