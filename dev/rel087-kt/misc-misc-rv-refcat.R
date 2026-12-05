# Review of lane misc: mixture(refcat = NA) edge cases on the lane build.
# Usage: Rscript misc-rv-refcat.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else "C:/Users/adf44/source/r/rellib-r26"
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "brms", as.character(packageVersion("brms")), "\n")
show <- function(lab, expr) {
  ws <- character()
  r <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) paste("ERROR:", substr(conditionMessage(e), 1, 300)))
  cat(lab, ":", if (is.numeric(r)) format(r, digits = 7) else
    if (is.character(r)) r else paste0("<", class(r)[1], ">"), "\n")
  for (m in ws) cat("    WARN:", substr(m, 1, 300), "\n")
  invisible(r)
}
set.seed(1450)
n <- 400
x <- rnorm(n)
z <- rnorm(n)
cls <- rbinom(n, 1, plogis(-0.3 + 0.8 * x))
d <- data.frame(x = x, z = z, y = ifelse(cls == 1, rnorm(n, 4, 1), rnorm(n, 0, 1)))
mixna <- mixture(gaussian(), gaussian(), refcat = NA)

cat("\n== A. refcat spellings\n")
show("NA_real_", class(mixture(gaussian(), gaussian(), refcat = NA_real_)))
show("NA_character_", class(mixture(gaussian(), gaussian(), refcat = NA_character_)))
show("TRUE", class(mixture(gaussian(), gaussian(), refcat = TRUE)))
show("partial (theta1 only)", frm(bf(y ~ 1, theta1 ~ x), family = mixna, data = d))
show("fixed thetas theta1 = 0.3, theta2 = 0.7", logLik(frm(bf(y ~ 1, theta1 = 0.3, theta2 = 0.7), family = mixna, data = d)))
show("fixed theta1 = 0.3, theta2 ~ x", frm(bf(y ~ 1, theta1 = 0.3, theta2 ~ x), family = mixna, data = d))

cat("\n== B. differing theta predictors: theta1 ~ x, theta2 ~ z (only the intercepts are flat)\n")
fxz <- show("fit", frm(bf(y ~ 1, theta1 ~ x, theta2 ~ z), family = mixna, data = d))
if (inherits(fxz, "frmtmb_fit")) print(fixef(fxz))
fxz0 <- frm(bf(y ~ 1, theta2 ~ x + z), family = mixture(gaussian(), gaussian()), data = d)
cat("logLik na:", format(as.numeric(logLik(fxz)), digits = 12),
    " (reference fit theta2 ~ x + z is a bigger model, not equal)\n")

cat("\n== C. identified: theta1 ~ 0 + x, theta2 ~ 1 (no shared direction)\n")
fid <- show("fit", frm(bf(y ~ 1, theta1 ~ 0 + x, theta2 ~ 1), family = mixna, data = d))
if (inherits(fid, "frmtmb_fit")) print(fixef(fid))
fid0 <- frm(bf(y ~ 1, theta1 ~ 0 + x), family = mixture(gaussian(), gaussian()), data = d)
cat("C ref model theta1 ~ 0 + x with theta2 = 0 logLik", format(as.numeric(logLik(fid0)), digits = 12),
    "na", if (inherits(fid, "frmtmb_fit")) format(as.numeric(logLik(fid)), digits = 12), "\n")

cat("\n== D. three components, theta1 ~ x, theta2 ~ x, theta3 ~ 1 (flat: intercepts only)\n")
set.seed(3)
n3 <- 600
x3 <- rnorm(n3)
c3 <- sample(1:3, n3, TRUE)
d3 <- data.frame(x = x3, y = c(-4, 0, 4)[c3] + rnorm(n3))
f3 <- show("fit", frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x, theta3 ~ 1),
                      family = mixture(gaussian(), gaussian(), gaussian(), refcat = NA), data = d3))
if (inherits(f3, "frmtmb_fit")) print(fixef(f3))

cat("\n== E. different families: gaussian + student\n")
fgs <- show("fit", frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x),
                       family = mixture(gaussian(), student(), refcat = NA), data = d))
if (inherits(fgs, "frmtmb_fit")) print(fixef(fgs))

cat("\n== F. predictions on the flat fit\n")
f <- show("flat fit", frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x), family = mixna, data = d))
nd <- data.frame(x = c(-1, 0, 1), z = 0)
show("fitted(newdata)", fitted(f, newdata = nd)[, "Estimate"])
show("fitted(newdata) Est.Error", fitted(f, newdata = nd)[, "Est.Error"])
show("fitted(dpar=theta1, newdata)", fitted(f, dpar = "theta1", newdata = nd)[, "Estimate"])
show("fitted(dpar=theta1) Est.Error", fitted(f, dpar = "theta1", newdata = nd)[, "Est.Error"])
set.seed(9)
show("predict(newdata) Estimate", predict(f, newdata = nd)[, "Estimate"])
show("simulate() mean", mean(simulate(f, nsim = 2, seed = 1)[[1]]))
show("log_lik(newdata) row sums", rowSums(as.matrix(log_lik(f, newdata = cbind(nd, y = c(0, 2, 4))))))
show("mixture_probs(newdata)", mixture_probs(f, newdata = cbind(nd, y = c(0, 2, 4)))[, 1])
show("pp_mixture", dim(pp_mixture(f)))
show("summary print", capture.output(print(summary(f)))[1:3])
show("AIC", AIC(f))

cat("\n== G. weak prior: the SE of a predicted weight against the full delta method\n")
pr <- c(set_prior("normal(0, 5)", class = "Intercept", dpar = "theta1"),
        set_prior("normal(0, 5)", class = "Intercept", dpar = "theta2"),
        set_prior("normal(0, 5)", class = "b", dpar = "theta1"),
        set_prior("normal(0, 5)", class = "b", dpar = "theta2"))
fp <- show("fit normal(0, 5) on every theta coefficient",
           frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x), family = mixna, data = d, prior = pr))
fe <- fixef(fp)
print(fe)
V <- vcov(fp)
cat("vcov names:", rownames(V), "\n")
fx <- fitted(fp, dpar = "theta1", newdata = nd)
nm <- c("theta1_Intercept", "theta1_x", "theta2_Intercept", "theta2_x")
vn <- rownames(V)
pick <- function(k) {
  cand <- c(k, sub("_Intercept", "_(Intercept)", k))
  i <- match(cand, vn); i <- i[!is.na(i)][1]
  if (is.na(i)) stop("no vcov row for ", k)
  i
}
ii <- vapply(nm, pick, 1L)
b <- fe[nm, "Estimate"]
e1 <- b[1] + b[2] * nd$x
e2 <- b[3] + b[4] * nd$x
p1 <- 1 / (1 + exp(e2 - e1))
G <- cbind(p1 * (1 - p1), p1 * (1 - p1) * nd$x, -p1 * (1 - p1), -p1 * (1 - p1) * nd$x)
se_full <- sqrt(rowSums((G %*% V[ii, ii]) * G))
cat("p1 frmtmb:", format(fx[, "Estimate"], digits = 7), " p1 by hand:", format(p1, digits = 7), "\n")
cat("SE frmtmb:", format(fx[, "Est.Error"], digits = 5), "\n")
cat("SE full delta:", format(se_full, digits = 5), "\n")
cat("ratio frmtmb/full:", format(fx[, "Est.Error"] / se_full, digits = 4), "\n")
f0 <- frm(bf(y ~ 1, theta2 ~ x), family = mixture(gaussian(), gaussian()), data = d)
fx0 <- fitted(f0, dpar = "theta2", newdata = nd)
cat("reference fit SE of weight 2 (= SE of weight 1):", format(fx0[, "Est.Error"], digits = 5), "\n")
cat("mixture fitted() SE under prior:", format(fitted(fp, newdata = nd)[, "Est.Error"], digits = 5),
    " reference:", format(fitted(f0, newdata = nd)[, "Est.Error"], digits = 5), "\n")

cat("\n== H. the same one-predictor rule with a reference, K = 3\n")
f3r <- frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x), family = mixture(gaussian(), gaussian(), gaussian()), data = d3)
fe3 <- fixef(f3r)
V3 <- vcov(f3r)
vn <- rownames(V3)
nm3 <- c("theta1_Intercept", "theta1_x", "theta2_Intercept", "theta2_x")
ii3 <- vapply(nm3, function(k) { cand <- c(k, sub("_Intercept", "_(Intercept)", k)); i <- match(cand, vn); i[!is.na(i)][1] }, 1L)
b3 <- fe3[nm3, "Estimate"]
nd3 <- data.frame(x = c(-1, 0, 1))
E1 <- b3[1] + b3[2] * nd3$x; E2 <- b3[3] + b3[4] * nd3$x
den <- 1 + exp(E1) + exp(E2)
q1 <- exp(E1) / den; q2 <- exp(E2) / den
G3 <- cbind(q1 * (1 - q1), q1 * (1 - q1) * nd3$x, -q1 * q2, -q1 * q2 * nd3$x)
se3 <- sqrt(rowSums((G3 %*% V3[ii3, ii3]) * G3))
fx3 <- fitted(f3r, dpar = "theta1", newdata = nd3)
cat("K=3 ref: weight1 frmtmb", format(fx3[, "Estimate"], digits = 6), "by hand", format(q1, digits = 6), "\n")
cat("K=3 ref: SE frmtmb", format(fx3[, "Est.Error"], digits = 5), " full delta", format(se3, digits = 5),
    " ratio", format(fx3[, "Est.Error"] / se3, digits = 4), "\n")
cat("DONE\n")
sink()
