# Lane aldglobal: the full warnings of the 5167 fit (sigma ~ (1 | gg)).
lib_arg <- "lane"
source("dev/aldglobal-common.R")
set.seed(5)
d <- data.frame(x = rnorm(100), z = rnorm(100),
                g3 = factor(sample(letters[1:3], 100, TRUE)))
d$y <- 1 + 0.5 * d$x + rnorm(100)
d$gg <- factor(rep(1:10, 10))
r <- cap(frm(bf(y ~ x, sigma ~ (1 | gg)), family = asym_laplace(), data = d))
for (i in seq_along(r$w)) cat(r$wc[i], ":", r$w[i], "\n\n")
