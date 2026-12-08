# Review of lane gpdraw: why predict(re_formula = NA) reads narrow on
# y ~ gp(x) + (1 | g). Per parameter draw s (one stream, set.seed(2)):
#   lane: the real drawer predict_b_drawer(re_formula = NA); mu_NA = b0 + f
#   tape: b ~ the exact gaussian law given the parameters, from the tape's
#         Hessian in b (the lane's own reference), mu_NA = b0 + f
#   closed: f from the closed form with u integrated out (built here)
# Prints var of mu_NA at two rows for each, and the decomposition
# E[v_s] + Var(m_s) of the closed form, and how lane's field tracks m_s.
# Args: arm design(d1|d2) N
args <- commandArgs(TRUE)
arm <- args[1]
design <- args[2]
N <- as.integer(args[3])
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gpdraw-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
if (design == "d1") {
  set.seed(9200)
  n <- 30
  d <- data.frame(x = sort(stats::runif(n, 0, 10)))
  d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
  d$g <- factor(rep(1:5, length.out = n))
  u <- stats::rnorm(5, 0, 0.5)
  d$y <- d$y + u[d$g]
  rows <- c(5L, 15L)
} else {
  set.seed(5478)
  n <- 60
  d <- data.frame(x = sort(stats::runif(n, 0, 8)))
  d$y <- 1.5 * cos(d$x) + stats::rnorm(n, 0, 0.3)
  d$g <- factor(sample(rep(1:10, length.out = n)))
  u <- stats::rnorm(10, 0, 0.7)
  d$y <- d$y + u[d$g]
  rows <- c(5L, 30L)
}
Zg <- stats::model.matrix(~ 0 + g, d)
d2raw <- outer(d$x, d$x, "-")^2
full_par <- function(fit, est) {
  full <- fit$obj$env$last.par
  pn <- names(full)
  for (cp in unique(pn)) {
    v <- est[[cp]]
    if (cp == "betad" && length(fit$frame[["betad_fixed_idx"]])) {
      v <- v[-fit$frame[["betad_fixed_idx"]]]
    }
    full[pn == cp] <- v
  }
  full
}
routes <- list(ml = list(), reml = list(REML = TRUE))
for (rt in names(routes)) {
  fit <- quiet(do.call(frm, c(list(bf(y ~ gp(x) + (1 | g)), data = d,
                                   family = gaussian()), routes[[rt]])))
  env <- fit$obj$env
  pn <- names(env$last.par)
  bpos <- which(pn == "b")
  bin <- match(bpos, env$random)
  bks <- fit$frame$re_blocks
  kf <- which(vapply(bks, function(b) identical(b$covstruct, "gp"), NA))
  bkf <- bks[[kf]]
  bkg <- bks[[setdiff(seq_along(bks), kf)]]
  set.seed(2)
  draw <- ns$predict_par_drawer(fit, TRUE, N)
  bdraw <- ns$predict_b_drawer(fit, NA, attr(draw, "delta"), N, TRUE)
  L <- T <- M <- Vv <- matrix(NA_real_, N, length(rows))
  Ub <- matrix(NA_real_, N, 2)
  for (s in seq_len(N)) {
    fs <- draw(s)
    est <- fs$estimates
    b0 <- est$beta[1]
    fb <- bdraw(fs, s)
    fl <- ns$gp_field(fb$estimates$b[bkf$b_idx], est$theta[bkf$theta_idx],
                      fb$frame$re_blocks[[kf]])
    L[s, ] <- b0 + fl[rows]
    full <- full_par(fit, est)
    H <- as.matrix(env$spHess(full, random = TRUE)[bin, bin])
    gr <- as.numeric(env$f(full, order = 1))[bpos]
    R <- chol(H)
    m <- full[bpos] - backsolve(R, backsolve(R, gr, transpose = TRUE))
    b <- m + backsolve(R, stats::rnorm(length(m)))
    ft <- ns$gp_field(b[bkf$b_idx], est$theta[bkf$theta_idx], bkf)
    T[s, ] <- b0 + ft[rows]
    thf <- est$theta[bkf$theta_idx]
    sdf <- exp(thf[1])
    rho <- exp(thf[2])
    sdg <- exp(est$theta[bkg$theta_idx][1])
    sig <- exp(est$betad[1])
    Kf <- sdf^2 * (exp(-d2raw / (2 * rho^2)) + diag(1e-12, n))
    S <- Kf + sdg^2 * tcrossprod(Zg) + diag(sig^2, n)
    A <- Kf[rows, , drop = FALSE] %*% solve(S)
    M[s, ] <- b0 + as.vector(A %*% (d$y - b0))
    Vv[s, ] <- diag(Kf[rows, rows] - A %*% Kf[, rows])
    # the lane's u for level 1, and the exact u mean given theta for level 1
    Ub[s, ] <- c(fb$estimates$b[bkg$b_idx][1], m[bkg$b_idx][1])
  }
  for (j in seq_along(rows)) {
    cat(sprintf(paste0("DECOMP %s %s %s row %d | var lane %.4f tape %.4f ",
                       "closed E[v]+Var(m) %.4f (E[v] %.4f Var(m) %.4f) | ",
                       "lane - m: mean %.4f var %.4f | cor(lane - m, m) %.3f\n"),
                arm, design, rt, rows[j], stats::var(L[, j]),
                stats::var(T[, j]), mean(Vv[, j]) + stats::var(M[, j]),
                mean(Vv[, j]), stats::var(M[, j]), mean(L[, j] - M[, j]),
                stats::var(L[, j] - M[, j]),
                stats::cor(L[, j] - M[, j], M[, j])))
  }
  cat(sprintf(paste0("U1 %s %s %s | lane u1 mean %.4f sd %.4f | exact ",
                     "E[u1|theta] mean %.4f sd over draws %.4f | ",
                     "cor(lane u1, exact mean) %.3f\n"),
              arm, design, rt, mean(Ub[, 1]), stats::sd(Ub[, 1]),
              mean(Ub[, 2]), stats::sd(Ub[, 2]), stats::cor(Ub[, 1], Ub[, 2])))
}
cat("DONE\n")
