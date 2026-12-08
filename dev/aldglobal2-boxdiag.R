# Lane aldglobal2: where the prototype's boxes go (design E seed 1):
# the width and position of each processed box, and the bound gaps.
lib_arg <- "lane"
source("dev/aldglobal2-common.R")
source("dev/aldglobal2-qsearch.R")
s <- as.integer(commandArgs(TRUE)[1])
d <- make_E(s)
f <- frm(bf(y ~ x, quantile ~ z), family = asym_laplace(), data = d)
q <- as.numeric(ns$eval_dpars(f, b = NULL)$y$quantile)
eta <- qlogis(q)
lam <- (d$z - min(d$z)) / diff(range(d$z))
st <- qs_state(cbind(1, d$x), d$y, rep(1, 200), lam, unname(f$opt$par[1:2]))
a0 <- eta[which.min(d$z)]; b0 <- eta[which.max(d$z)]
# record processed boxes by wrapping qs_box_ub
rec <- list()
orig <- qs_box_ub
qs_box_ub <- function(st, V, cut = -Inf) {
  u <- orig(st, V, cut)
  u1 <- orig(st, V, full = TRUE)[1]
  rec[[length(rec) + 1L]] <<- c(a = mean(range(V[, 1])), b = mean(range(V[, 2])),
                                wa = diff(range(V[, 1])),
                                wb = diff(range(V[, 2])), ub = u, u1 = u1,
                                cut = cut)
  u
}
sr <- qs_search(st, a0, b0, A = 3)
R <- as.data.frame(do.call(rbind, rec))
best <- sr$best$value
cat("best", best, "proved", sr$proved, "boxes", nrow(R), "\n")
R$closed <- R$ub <= R$cut
R$sand <- R$ub < R$u1
cat("closed", sum(R$closed), "by sandwich", sum(R$closed & R$sand), "\n")
R$w <- pmax(R$wa, R$wb)
R$dist <- sqrt((R$a - sr$best$a)^2 + (R$b - sr$best$b)^2)
print(table(cut(R$w, c(0, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1, 3, 100)), cut(R$dist, c(0, 0.01, 0.1, 0.5, 1, 2, 5, 1e9))))
print(table(cut(R$w, c(0, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1, 3, 100))))
print(table(cut(R$w, c(0, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1, 3, 100)), R$closed))
cat("centres of boxes of width < 0.1:\n")
sm <- R[R$w < 0.1, ]
print(summary(sm[, c("a", "b")]))
# the profile on a line through the best point
for (t in c(-1, -0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5, 1)) {
  pa <- qs_prof(st, sr$best$a + t, sr$best$b + t)
  pb <- qs_prof(st, sr$best$a + t, sr$best$b - t)
  cat(sprintf("t %5.2f  diag %.4f  anti %.4f\n", t, pa$value - best,
              pb$value - best))
}
