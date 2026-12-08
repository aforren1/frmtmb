# Review of lane silent3: softmax_dpar_se() and extra_var_grad().
#   Rscript dev/reviews/silent3-rv-softmax.R <before|after>
# Prints 17 digits so the arms can be compared bitwise.
arm <- commandArgs(trailingOnly = TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "arm", arm, "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
p17 <- function(x) paste(formatC(as.numeric(x), digits = 17, format = "g"),
                         collapse = " ")
mix_data <- function(seed, rho) {
  set.seed(seed)
  J <- 40
  n <- 1200
  g <- factor(sample(J, n, TRUE))
  h <- factor(sample(J, n, TRUE))
  u <- matrix(stats::rnorm(2 * J), J) %*%
    chol(matrix(c(1, rho, rho, 1), 2) * 0.64)
  eta <- cbind(0.4 + u[g, 1], 0.2 + u[g, 2], 0)
  P <- exp(eta) / rowSums(exp(eta))
  k <- apply(P, 1, function(p) sample.int(3, 1L, prob = p))
  data.frame(g = g, h = h, y = stats::rnorm(n, c(-3, 0, 3)[k], 0.8))
}
nd <- data.frame(g = "new", h = "new")
fam3 <- mixture(gaussian(), gaussian(), gaussian())
cases <- list(
  uncorr_two_blocks = bf(y ~ 1, theta1 ~ 1 + (1 | g), theta2 ~ 1 + (1 | g)),
  uncorr_two_factors = bf(y ~ 1, theta1 ~ 1 + (1 | g), theta2 ~ 1 + (1 | h)),
  one_theta = bf(y ~ 1, theta1 ~ 1 + (1 | g)),
  corr_p = bf(y ~ 1, theta1 ~ 1 + (1 | p | g), theta2 ~ 1 + (1 | p | g)))
for (nm in names(cases)) {
  d <- mix_data(3, if (nm == "corr_p") 0.8 else 0)
  fam <- if (nm == "one_theta") {
    mixture(gaussian(), gaussian(), gaussian())
  } else fam3
  if (nm == "one_theta") {
    cases[[nm]] <- bf(y ~ 1, theta1 ~ 1 + (1 | g), theta2 ~ 1)
  }
  fit <- q(frm(cases[[nm]], family = fam, data = d))
  for (dp in c("theta1", "theta2", "theta3")) {
    se <- tryCatch(q(frm_linpred(fit, newdata = nd, dpar = dp,
                                 type = "response", se.fit = TRUE,
                                 allow_new_levels = TRUE))$se.fit,
                   error = function(e) NA)
    f <- tryCatch(q(fitted(fit, newdata = nd, dpar = dp,
                           allow_new_levels = TRUE))[1, 1:2],
                  error = function(e) c(NA, NA))
    cat(sprintf("%s %s: linpred se %s | fitted %s\n", nm, dp, p17(se),
                p17(f)))
  }
  if (nm == "corr_p") {
    # an independent reference: numeric Jacobian of the softmax at the
    # population estimates, against the new level's share of the variance
    vc <- VarCorr(fit)$g
    sds <- vc$sd[, "Estimate"]
    rho <- vc$cor[1, "Estimate", 2]
    S <- diag(sds) %*% matrix(c(1, rho, rho, 1), 2) %*% diag(sds)
    e0 <- vapply(1:2, function(j) {
      as.numeric(q(frm_linpred(fit, newdata = nd, dpar = paste0("theta", j),
                               re_formula = NA)))
    }, 0)
    sm <- function(e) exp(c(e, 0)) / sum(exp(c(e, 0)))
    for (k in 1:2) {
      h <- 1e-6
      gk <- vapply(1:2, function(j) {
        ep <- e0
        em <- e0
        ep[j] <- ep[j] + h
        em[j] <- em[j] - h
        (sm(ep)[k] - sm(em)[k]) / (2 * h)
      }, 0)
      dp <- paste0("theta", k)
      sn <- q(frm_linpred(fit, newdata = nd, dpar = dp, type = "response",
                          se.fit = TRUE, allow_new_levels = TRUE))$se.fit
      sp <- q(frm_linpred(fit, newdata = nd, dpar = dp, type = "response",
                          se.fit = TRUE, re_formula = NA))$se.fit
      set.seed(5)
      z <- matrix(stats::rnorm(2e6), ncol = 2) %*% chol(S)
      W <- exp(cbind(e0[1] + z[, 1], e0[2] + z[, 2], 0))
      w <- W[, k] / rowSums(W)
      cat(sprintf(paste("corr_p %s: new-level var %.6g, numeric-Jacobian",
                        "g'Sg %.6g, ratio %.9f; MC var of weight %.6g\n"),
                  dp, sn^2 - sp^2, drop(t(gk) %*% S %*% gk),
                  (sn^2 - sp^2) / drop(t(gk) %*% S %*% gk), stats::var(w)))
    }
  }
}
# predict_mean_se() through extra_var_grad(): a two-dpar mean at a new level
set.seed(11)
J <- 30
n <- 900
g <- factor(sample(J, n, TRUE))
u <- matrix(stats::rnorm(2 * J), J) %*% chol(matrix(c(1, 0.6, 0.6, 1), 2) * 0.25)
lam <- exp(1 + u[g, 1])
hu <- stats::plogis(-0.5 + u[g, 2])
y <- ifelse(stats::runif(n) < hu, 0, {
  v <- stats::rpois(n, lam)
  while (any(v == 0)) v[v == 0] <- stats::rpois(sum(v == 0), lam[v == 0])
  v
})
dh <- data.frame(y = y, g = g)
fh <- q(frm(bf(y ~ 1 + (1 | p | g), hu ~ 1 + (1 | p | g)),
            family = hurdle_poisson(), data = dh))
ndh <- data.frame(g = c("new", "3"))
se <- q(frm_linpred(fh, newdata = ndh, type = "response", se.fit = TRUE,
                    allow_new_levels = TRUE))$se.fit
f <- q(fitted(fh, newdata = ndh, allow_new_levels = TRUE))
cat("hurdle_poisson linpred se", p17(se), "| fitted", p17(f[, 1:2]), "\n")
cat("DONE\n")
