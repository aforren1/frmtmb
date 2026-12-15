# Review fix M2: why thres_probit's empty categories read a held SE far
# above their probability. Draw 0 on the lane build.
.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")), "\n")
source("dev/runoff-fixtures.R")
ns <- asNamespace("frmtmb")
f <- suppressWarnings(runoff_fixtures$thres_probit(0))
s <- ns$sdr_of(f)
p <- f$opt$par
print(round(p, 4))
print(s$se_lost)
V <- s$cov_fixed_prop
cat("diag cov_fixed_prop:\n"); print(signif(diag(V), 4))
cat("diag cov.fixed:\n"); print(signif(diag(s$cov.fixed), 4))
N <- f$cache$se_runoff_null; print(N); print(attributes(s$se_null)[c("limit","runoff")]); print(s$se_null)
ft <- suppressWarnings(fitted(f))
mv0 <- ns$se_runoff_move
assignInNamespace("se_runoff_move", Inf, "frmtmb")
f$cache <- new.env(); fh <- suppressWarnings(fitted(f))
assignInNamespace("se_runoff_move", mv0, "frmtmb")
# delta method by hand: finite differences of P along each parameter
P0 <- ft[, "Estimate", ]
fit_at <- function(q) {
  f2 <- f; f2$opt$par <- q; f2$estimates <- ns$nl_par_est(f, q); f2$cache <- new.env()
  suppressWarnings(suppressMessages(fitted(f2)))[, "Estimate", ]
}
G <- sapply(seq_along(p), function(i) {
  h <- 1e-5 * max(1, abs(p[i])); q1 <- p; q1[i] <- q1[i] + h; q2 <- p; q2[i] <- q2[i] - h
  as.vector((fit_at(q1) - fit_at(q2)) / (2 * h))
})
Vk <- V; Vk[!is.finite(Vk)] <- 0
seD <- matrix(sqrt(pmax(rowSums((G %*% Vk) * G), 0)), nrow(P0))
for (r in c(1, 2, 50)) {
  cat("row", r, "\n")
  print(signif(rbind(P = P0[r, ], seA = ft[r, "Est.Error", ], seH = fh[r, "Est.Error", ], seD = seD[r, ]), 4))
}
cat("gradient of P(Y=4) row 1:\n"); print(signif(matrix(G, nrow = length(P0))[1 + 3 * nrow(P0), ], 4))
