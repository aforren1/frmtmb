# Lane certlow item 8: the link a cumulative family's tier reads (debug).
source("dev/certlow-head.R")
fam <- cumulative()
str(fam$links$mu, max.level = 1)
cat("primary_dpars:", fam$primary_dpars, "\n")
set.seed(1)
d <- data.frame(x = stats::rnorm(50)); d$y <- stats::rpois(50, 2)
cat("poisson tier", ns$cert_tier(frm(y ~ x, data = d, family = poisson())), "\n")
