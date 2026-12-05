# Short check of lane misc fix round 1: the softmax SE against a numeric
# Jacobian delta method, optim's control refusal, and whether the lane
# library matches the worktree source.
# Usage: Rscript misc-rv2-check.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else "C:/Users/adf44/source/r/rellib-r26"
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "brms", as.character(packageVersion("brms")), "\n")
show <- function(lab, expr) {
  ws <- character()
  r <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) paste("ERROR:", substr(conditionMessage(e), 1, 260)))
  cat(lab, ":", if (is.numeric(r)) format(r, digits = 7) else
    if (is.character(r)) r else paste0("<", class(r)[1], ">"), "\n")
  for (m in ws) cat("    WARN:", substr(m, 1, 200), "\n")
  invisible(r)
}

cat("\n== 0. installed library against the worktree source\n")
ns <- asNamespace("frmtmb")
for (f in c("R/predict.R", "R/fit.R", "R/families.R", "R/mixture-starts.R")) {
  e <- new.env()
  ex <- parse(file.path("C:/Users/adf44/source/r/frmtmb-wt-rel087", f), keep.source = FALSE)
  for (x1 in ex) {
    if (is.call(x1) && identical(x1[[1]], as.name("<-")) && is.name(x1[[2]]) &&
          is.call(x1[[3]]) && identical(x1[[3]][[1]], as.name("function"))) {
      assign(as.character(x1[[2]]), eval(x1[[3]], e), envir = e)
    }
  }
  nms <- ls(e)
  fun <- nms[vapply(nms, function(n) is.function(e[[n]]), NA)]
  diffs <- fun[!vapply(fun, function(n) {
    exists(n, envir = ns, inherits = FALSE) &&
      identical(deparse(body(e[[n]])), deparse(body(get(n, envir = ns)))) &&
      identical(deparse(formals(e[[n]])), deparse(formals(get(n, envir = ns))))
  }, NA)]
  cat(f, ": functions", length(fun), " differing from installed:", if (length(diffs)) diffs else "none", "\n")
}

# numeric Jacobian of the softmax weights in the coefficients
num_delta <- function(fn, b, V, h = 1e-6) {
  J <- sapply(seq_along(b), function(j) {
    bp <- b; bm <- b
    bp[j] <- b[j] + h; bm[j] <- b[j] - h
    (fn(bp) - fn(bm)) / (2 * h)
  })
  J <- matrix(J, ncol = length(b))
  sqrt(rowSums((J %*% V) * J))
}
vpos <- function(V, nm) {
  vapply(nm, function(k) {
    i <- match(c(k, sub("_Intercept$", "_(Intercept)", k)), rownames(V))
    i[!is.na(i)][1L]
  }, 1L)
}
softmax_w <- function(E) exp(E) / rowSums(exp(E))

cat("\n== 1. K = 3, reference component 3, theta1 ~ x, theta2 ~ x + z\n")
set.seed(31)
n <- 600
x <- rnorm(n); z <- rnorm(n)
eta <- cbind(0.3 + 0.8 * x, -0.2 - 0.6 * x + 0.5 * z, 0)
cl <- apply(softmax_w(eta), 1, function(p) sample.int(3, 1L, prob = p))
d <- data.frame(x = x, z = z, y = c(-4, 0, 4)[cl] + rnorm(n))
f3 <- show("fit", frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x + z),
                      family = mixture(gaussian(), gaussian(), gaussian()), data = d))
nd <- data.frame(x = c(-1, 0, 1.5), z = c(0.5, -1, 0))
fe <- fixef(f3)[, "Estimate"]
V <- vcov(f3)
nm <- c("theta1_Intercept", "theta1_x", "theta2_Intercept", "theta2_x", "theta2_z")
ii <- vpos(V, nm)
for (k in 1:2) {
  fn <- function(b) {
    E <- cbind(b[1] + b[2] * nd$x, b[3] + b[4] * nd$x + b[5] * nd$z, 0)
    softmax_w(E)[, k]
  }
  se_num <- num_delta(fn, fe[nm], V[ii, ii])
  got <- fitted(f3, dpar = paste0("theta", k), newdata = nd)
  cat("theta", k, " p frmtmb", format(got[, "Estimate"], digits = 7), " p hand", format(fn(fe[nm]), digits = 7), "\n")
  cat("theta", k, " SE frmtmb", format(got[, "Est.Error"], digits = 7), " SE numeric", format(se_num, digits = 7),
      " max rel", format(max(abs(got[, "Est.Error"] / se_num - 1)), digits = 3), "\n")
  gotf <- fitted(f3, dpar = paste0("theta", k))
  Ef <- cbind(fe[nm[1]] + fe[nm[2]] * d$x, fe[nm[3]] + fe[nm[4]] * d$x + fe[nm[5]] * d$z, 0)
  fnf <- function(b) softmax_w(cbind(b[1] + b[2] * d$x, b[3] + b[4] * d$x + b[5] * d$z, 0))[, k]
  sef <- num_delta(fnf, fe[nm], V[ii, ii])
  cat("theta", k, " fitted rows: max rel SE", format(max(abs(gotf[, "Est.Error"] / sef - 1)), digits = 3), "\n")
}
lr <- show("frm_linpred(theta1, response, se.fit)", {
  r <- frm_linpred(f3, newdata = nd, dpar = "theta1", type = "response", se.fit = TRUE); r$se.fit })

cat("\n== 2. K = 3, refcat = NA, theta1 ~ x, theta2 ~ x + z, theta3 ~ 1, normal(0, 5) priors\n")
pr <- c(set_prior("normal(0, 5)", class = "Intercept", dpar = "theta1"),
        set_prior("normal(0, 5)", class = "Intercept", dpar = "theta2"),
        set_prior("normal(0, 5)", class = "Intercept", dpar = "theta3"),
        set_prior("normal(0, 5)", class = "b", dpar = "theta1"),
        set_prior("normal(0, 5)", class = "b", dpar = "theta2"))
fna <- show("fit", frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x + z, theta3 ~ 1),
                       family = mixture(gaussian(), gaussian(), gaussian(), refcat = NA),
                       data = d, prior = pr))
fe <- fixef(fna)[, "Estimate"]
V <- vcov(fna)
nm2 <- c(nm, "theta3_Intercept")
ii <- vpos(V, nm2)
for (k in 1:3) {
  fn <- function(b) {
    E <- cbind(b[1] + b[2] * nd$x, b[3] + b[4] * nd$x + b[5] * nd$z, b[6] + 0 * nd$x)
    softmax_w(E)[, k]
  }
  se_num <- num_delta(fn, fe[nm2], V[ii, ii])
  got <- show(paste0("fitted theta", k), fitted(fna, dpar = paste0("theta", k), newdata = nd))
  if (is.matrix(got)) cat("theta", k, " SE frmtmb", format(got[, "Est.Error"], digits = 7), " SE numeric",
      format(se_num, digits = 7), " max rel", format(max(abs(got[, "Est.Error"] / se_num - 1)), digits = 3), "\n")
}
cat("reference-category fit of the same model, its SEs:\n")
for (k in 1:2) cat("  ref theta", k, format(fitted(f3, dpar = paste0("theta", k), newdata = nd)[, "Est.Error"], digits = 7), "\n")

cat("\n== 3. refcat = NA, K = 2, no prior (flat direction)\n")
set.seed(1450)
n2 <- 400
x2 <- rnorm(n2)
c2 <- rbinom(n2, 1, plogis(-0.3 + 0.8 * x2))
d2 <- data.frame(x = x2, y = ifelse(c2 == 1, rnorm(n2, 4, 1), rnorm(n2, 0, 1)))
fflat <- show("fit", frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x),
                         family = mixture(gaussian(), gaussian(), refcat = NA), data = d2))
f0 <- frm(bf(y ~ 1, theta2 ~ x), family = mixture(gaussian(), gaussian()), data = d2)
nd2 <- data.frame(x = c(-1, 0, 1))
g1 <- show("flat: fitted theta1 SE", fitted(fflat, dpar = "theta1", newdata = nd2)[, "Est.Error"])
g0 <- fitted(f0, dpar = "theta2", newdata = nd2)[, "Est.Error"]
cat("reference fit SE:", format(g0, digits = 7), " ratio", if (is.numeric(g1)) format(g1 / g0, digits = 6), "\n")

cat("\n== 4. K = 2 reference with a group term on theta2: new path against p(1-p) se_eta (exact for K = 2)\n")
set.seed(8)
ng <- 30
gg <- factor(rep(seq_len(ng), each = 15))
x4 <- rnorm(length(gg))
u <- rnorm(ng, 0, 0.7)[as.integer(gg)]
c4 <- rbinom(length(gg), 1, plogis(0.2 + 0.6 * x4 + u))
d4 <- data.frame(g = gg, x = x4, y = ifelse(c4 == 1, rnorm(length(gg), 4, 1), rnorm(length(gg), 0, 1)))
f4 <- show("fit", frm(bf(y ~ 1, theta2 ~ x + (1 | g)), family = mixture(gaussian(), gaussian()), data = d4))
nd4 <- data.frame(x = c(-1, 0, 1), g = factor(c("1", "2", "new")))
for (anl in c(FALSE, TRUE)) {
  ndx <- if (anl) nd4 else nd4[1:2, ]
  r1 <- frm_linpred(f4, newdata = ndx, dpar = "theta2", type = "response", se.fit = TRUE, allow_new_levels = anl)
  r0 <- frm_linpred(f4, newdata = ndx, dpar = "theta2", type = "link", se.fit = TRUE, allow_new_levels = anl)
  p <- plogis(r0$fit)
  cat("allow_new_levels", anl, " new SE", format(r1$se.fit, digits = 8), " p(1-p) se_eta", format(p * (1 - p) * r0$se.fit, digits = 8),
      " max rel", format(max(abs(r1$se.fit / (p * (1 - p) * r0$se.fit) - 1)), digits = 3), "\n")
}

cat("\n== 5. optimizer = 'optim' controls\n")
set.seed(9)
dp <- data.frame(x = rnorm(200))
dp$y <- rpois(200, exp(0.3 + 0.4 * dp$x))
g <- glm(y ~ x, family = poisson, data = dp, control = glm.control(epsilon = 1e-14, maxit = 100))
err <- function(f) max(abs(f$estimates$beta - coef(g)) / abs(coef(g)))
show("control: method = BFGS", frmtmb_control(optimizer = "optim", optCtrl = list(method = "BFGS")))
show("control: reltol", frmtmb_control(optimizer = "optim", optCtrl = list(reltol = 1e-14)))
show("control: abstol", frmtmb_control(optimizer = "optim", optCtrl = list(abstol = 1e-14)))
show("control: rel.tol (nlminb name)", frmtmb_control(optimizer = "optim", optCtrl = list(rel.tol = 1e-14)))
show("fit: default optCtrl", err(frm(bf(y ~ x) + poisson(), data = dp, control = frmtmb_control(optimizer = "optim"))))
show("fit: list()", err(frm(bf(y ~ x) + poisson(), data = dp, control = frmtmb_control(optimizer = "optim", optCtrl = list()))))
show("fit: factr = 1", err(frm(bf(y ~ x) + poisson(), data = dp, control = frmtmb_control(optimizer = "optim", optCtrl = list(factr = 1)))))
show("fit: pgtol = 1e-12", err(frm(bf(y ~ x) + poisson(), data = dp, control = frmtmb_control(optimizer = "optim", optCtrl = list(pgtol = 1e-12)))))
show("fit: factr = 10, pgtol = 0, maxit = 500", err(frm(bf(y ~ x) + poisson(), data = dp, control = frmtmb_control(optimizer = "optim", optCtrl = list(factr = 10, pgtol = 0, maxit = 500)))))
show("fit: fnscale = -1", err(frm(bf(y ~ x) + poisson(), data = dp, control = frmtmb_control(optimizer = "optim", optCtrl = list(fnscale = -1)))))
show("fit: parscale wrong length", err(frm(bf(y ~ x) + poisson(), data = dp, control = frmtmb_control(optimizer = "optim", optCtrl = list(parscale = c(1, 1, 1))))))
ctl <- frmtmb_control(optimizer = "nlminb", optCtrl = list(reltol = 1e-14))
ctl$optimizer <- "optim"
show("fit: control list edited after the constructor (reltol)", err(frm(bf(y ~ x) + poisson(), data = dp, control = ctl)))
show("nlminb with reltol still warns", err(frm(bf(y ~ x) + poisson(), data = dp, control = frmtmb_control(optCtrl = list(reltol = 1e-14)))))
cat("DONE\n")
sink()
