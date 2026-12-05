# Call stack of the factor-matrix mrf fit error (frm(), not the frame).
# Usage: Rscript misc-mrf-trace3.R <out> [lib]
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
for (f in list(y ~ 0 + s(node, by = weight, bs = "mrf", k = 4, xt = list(penalty = P)),
               y ~ 1 + s(node, by = weight, bs = "mrf", k = 4, xt = list(penalty = P)))) {
  cat("\n##", deparse(f), "\n")
  tryCatch(withCallingHandlers(print(logLik(frm(bf(f), data = dat))),
    error = function(e) {
      calls <- sys.calls()
      cat(paste(utils::tail(vapply(calls, function(cl)
        paste(deparse(cl, nlines = 1L), collapse = ""), ""), 30),
        collapse = "\n"), "\n")
    }), error = function(e) cat("ERROR:", conditionMessage(e), "\n"))
}
sink()
