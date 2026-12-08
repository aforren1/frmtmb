# Re-review of the seremeas guards: guard 2 (a row is not replaced where a
# cross term's step-to-half-step change, in the unit-diagonal metric, is
# above se_axis_agree * (1 - |r|)). Mock objectives handed straight to the
# lane's se_axis_remeasure(), as the lane's own cos() mock is.
#   Rscript seremeas-guards-g2.R
.libPaths(c("C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")), "\n")
src <- "C:/Users/adf44/source/r/frmtmb-wt-seremeas/dev/reviews/seremeas-guards-patch.R"
source(src)
patch_remeasure("log")
rem <- get("se_axis_remeasure", asNamespace("frmtmb"))

mock_fit <- function(fn, gr, np) {
  list(obj = list(fn = fn, gr = gr, env = new.env()),
       opt = list(par = stats::setNames(numeric(np), paste0("p", seq_len(np)))),
       control = list(grad_tol = 1e-3), par_units = NULL, estimates = list())
}
se_of <- function(H) {
  V <- tryCatch(solve(H), error = function(e) NULL)
  if (is.null(V)) return(rep(NA_real_, NROW(H)))
  suppressWarnings(sqrt(diag(V)))
}
show <- function(tag, Htrue, Hin, ax) {
  Hout <- if (is.null(ax)) Hin else ax$H
  cat(sprintf("%s: replaced rows [%s]\n", tag,
              paste(attr(ax$H, "remeasured"), collapse = ",")))
  cat("  SE true   ", sprintf("%.6g", se_of(Htrue)), "\n")
  cat("  SE handed ", sprintf("%.6g", se_of(Hin)), "\n")
  cat("  SE after  ", sprintf("%.6g", se_of(Hout)), "\n")
  cat("  min eigen after", format(min(eigen(Hout, TRUE, TRUE)$values), digits = 4), "\n")
}

# A. Pairwise-small, jointly collinear. Row 1 weak (curvature 1e-8), unit
# correlations r12 = r13 = 0.7, r23 = -0.01, so the multiple correlation
# of 1 on (2, 3) is 0.98990 and its variance inflation 99. A term
# c x1^3 (x2 + x3) adds c s^2 to each secant cross term at step s (zero
# at the estimate): truncation the half step measures.
for (cc in c(0, 1e-13, 2.5e-13)) {
  h11 <- 1e-8
  R <- matrix(c(1, 0.7, 0.7, 0.7, 1, -0.01, 0.7, -0.01, 1), 3)
  D <- diag(c(sqrt(h11), 1, 1))
  A <- D %*% R %*% D
  fn <- function(x) 0.5 * sum(x * (A %*% x)) + cc * x[1]^3 * (x[2] + x[3])
  gr <- function(x) {
    g <- drop(A %*% x)
    g[1] <- g[1] + 3 * cc * x[1]^2 * (x[2] + x[3])
    g[2:3] <- g[2:3] + cc * x[1]^3
    g
  }
  fit <- mock_fit(fn, gr, 3L)
  Hin <- A
  Hin[1, 1] <- 3e-8
  E <- matrix(1e-9, 3, 3)
  diag(E) <- 0
  ax <- rem(fit, Hin, E)
  show(sprintf("A c=%g", cc), A, Hin, ax)
}

# B. Two weak rows that see each other. Rows 1 and 2 curvature 1e-8,
# r12 = 0.3, row 3 strong and uncorrelated; the objective is exactly
# quadratic, so every secant is exact (noise 0). The handed FD diagonal of
# each weak row is noise.
h <- 1e-8
R <- matrix(c(1, 0.3, 0, 0.3, 1, 0, 0, 0, 1), 3)
D <- diag(c(sqrt(h), sqrt(h), 1))
A <- D %*% R %*% D
fn <- function(x) 0.5 * sum(x * (A %*% x))
gr <- function(x) drop(A %*% x)
for (dd in list(c(2e-8, 1e-11), c(1e-11, 1e-11), c(-5e-10, 2e-8))) {
  fit <- mock_fit(fn, gr, 3L)
  Hin <- A
  Hin[1, 1] <- dd[1]
  Hin[2, 2] <- dd[2]
  E <- matrix(1e-9, 3, 3)
  diag(E) <- 0
  ax <- rem(fit, Hin, E)
  show(sprintf("B d=(%g, %g)", dd[1], dd[2]), A, Hin, ax)
}
cat("DONE\n")
