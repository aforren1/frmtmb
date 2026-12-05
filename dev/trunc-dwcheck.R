# Lane trunc: why dev/trunc-1903.R's hand reference for discrete_weibull
# disagrees with frmtmb, Stan and brms alike: print the family's links
# and the fitted dpars.
source("C:/Users/adf44/source/r/frmtmb-wt-trunc/dev/trunc-common.R")
set.seed(1)
n <- 200
y <- ceiling((log(1 - runif(n)) / log(0.7))^(1 / 1.3)) - 1
y <- y[y >= 2][1:60]
d <- data.frame(y = y)
fit <- frm(y | trunc(lb = 2) ~ 1, family = discrete_weibull(), data = d)
fam <- frmtmb:::as_frmtmb_family(discrete_weibull())
str(lapply(fam$links, function(l) l$name))
fe <- frmtmb:::fixef_by_dpar(fit)
print(fe)
mu <- fam$links$mu$linkinv(fe$mu[[1]])
k <- fam$links$shape$linkinv(fe$shape[[1]])
cat("mu", mu, "shape", k, "\n")
dw <- function(y) mu^(y^k) - mu^((y + 1)^k)
hand <- sum(log(dw(y))) - length(y) * log(mu^(2^k))
cat("hand", hand, "logLik", as.numeric(logLik(fit)), "\n")
# the probe's own construction, with a regressor
set.seed(5)
x <- runif(120, -1, 1)
mm <- plogis(1.2 + 0.3 * x)
yy <- ceiling((log(1 - runif(120)) / log(mm))^(1 / 1.3)) - 1
keep <- yy >= 2
d2 <- data.frame(x = x[keep], y = yy[keep])
fit2 <- frm(y | trunc(lb = 2) ~ x, family = discrete_weibull(), data = d2)
fe2 <- frmtmb:::fixef_by_dpar(fit2)
print(fe2)
mu2 <- plogis(fe2$mu[[1]] + fe2$mu[[2]] * d2$x)
k2 <- exp(fe2$shape[[1]])
h2 <- sum(log(mu2^(d2$y^k2) - mu2^((d2$y + 1)^k2))) - sum(log(mu2^(2^k2)))
cat("hand", h2, "logLik", as.numeric(logLik(fit2)), "\n")
