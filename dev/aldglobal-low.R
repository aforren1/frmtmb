# Lane aldglobal, LOW items 5167, 5159 and 5173: what an asym_laplace()
# fit says where the refusal by name does not reach.
#   5167: sigma ~ (1 | g), the location's lost standard errors' words
#   (the data of dev/reviews/alapse-review-readers.R)
#   5159: confint(method = "profile") on fits it still reaches
#   5173: one exact row above every censoring point (alapse review cens)
#   Rscript dev/aldglobal-low.R <base|lane>
lib_arg <- commandArgs(TRUE)[1]
source("dev/aldglobal-common.R")
say <- function(lab, r) {
  if (inherits(r$v, "error")) {
    cat("  ", lab, " ERROR [", class(r$v)[1], "]: ",
        substr(conditionMessage(r$v), 1, 300), "\n", sep = "")
  }
  for (i in seq_along(r$w)) {
    cat("  ", lab, " WARN [", r$wc[i], "]: ", substr(r$w[i], 1, 600), "\n",
        sep = "")
  }
}
set.seed(5)
d <- data.frame(x = rnorm(100), z = rnorm(100),
                g3 = factor(sample(letters[1:3], 100, TRUE)))
d$y <- 1 + 0.5 * d$x + rnorm(100)
d$g <- factor(rep(1:10, 10))
cat("== 5167: sigma ~ (1 | g)\n")
r <- cap(frm(bf(y ~ x, sigma ~ (1 | g)), family = asym_laplace(), data = d))
say("frm", r)
f <- r$v
lost <- ns$sdr_of(f)$se_lost
cat("  se_lost:", paste(names(lost), lost, sep = "=", collapse = " "), "\n")
s <- cap(summary(f))
cat("  summary se_lost text:", substr(paste(s$v$se_lost, collapse = " | "),
                                      1, 600), "\n")
cat("== 5159: confint(method = 'profile')\n")
for (pm in c("x", "sd_g__sigma_Intercept")) {
  ci <- cap(confint(f, parm = pm, method = "profile"))
  say(paste("sigma ~ (1 | g), parm", pm), ci)
  if (!inherits(ci$v, "error")) print(ci$v)
}
set.seed(9)
dz <- data.frame(x = rnorm(200))
dz$y <- ifelse(runif(200) < plogis(-1.5 + dz$x), 0,
               brms::rasym_laplace(200, 1 + 0.5 * dz$x, 1, 0.5))
fz <- suppressWarnings(frm(bf(y ~ x, zi ~ x),
                           family = zero_inflated_asym_laplace(), data = dz))
ci <- cap(confint(fz, parm = "zi_x", method = "profile"))
say("zi fit, parm zi_x", ci)
if (!inherits(ci$v, "error")) print(ci$v)
d$cy <- ifelse(d$y > 2, "right", "none")
d$yc <- pmin(d$y, 2)
fc <- suppressWarnings(frm(yc | cens(cy) ~ x, family = asym_laplace(),
                           data = d))
ci <- cap(confint(fc, parm = "x", method = "profile"))
say("censored fit, parm x", ci)
if (!inherits(ci$v, "error")) print(ci$v)
cat("== 5173: one exact row above every censoring point\n")
set.seed(20261021)
n <- 80
d0 <- data.frame(x = rnorm(n))
d0$ya <- 1 + 0.5 * d0$x + rnorm(n)
d0$ca <- "right"
d0$yac <- rep(min(d0$ya), n)
d1 <- d0
d1$ca[1] <- "none"
d1$yac[1] <- min(d0$ya) + 1
r <- cap(frm(yac | cens(ca) ~ x, family = asym_laplace(), data = d1))
say("one-exact-above", r)
if (!inherits(r$v, "error")) {
  cat(sprintf("  code %d logLik %.6g par %s\n", r$v$opt$convergence,
              as.numeric(logLik(r$v)),
              paste(round(r$v$opt$par, 3), collapse = " ")))
}
d2 <- d0
d2$ca[1] <- "none"
d2$yac[1] <- min(d0$ya) - 1
r <- cap(frm(yac | cens(ca) ~ x, family = asym_laplace(), data = d2))
say("one-exact-below (a maximum exists)", r)
if (!inherits(r$v, "error")) {
  cat(sprintf("  code %d logLik %.6g par %s\n", r$v$opt$convergence,
              as.numeric(logLik(r$v)),
              paste(round(r$v$opt$par, 3), collapse = " ")))
}
cat("DONE\n")
