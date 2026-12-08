# Lane gpjoint: the rows of the 660-row grid, exactly as lane gpby's
# dev/gpby-r87-mgrid.R drew them (c5198119). gpj_row(set, cl, cn, n, seed)
# returns list(d, fo, fam).
gpj_curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
                   wig = function(x) sin(7 * x) + 0.2 * x,
                   two = function(x) sin(x) + 0.4 * sin(10 * x),
                   smooth = function(x) sin(x),
                   step = function(x) 2 * (x > 5) - 1)
gpj_mk_lane <- function(cl, x, f, n) {
  z <- rnorm(n)
  e <- 0.02 * rnorm(n)
  switch(cl,
    byc = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g, y = f(x) + e),
           fo = bf(y ~ g + gp(x, by = g)), fam = gaussian())
    },
    by = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g, y = f(x) + e),
           fo = bf(y ~ g + gp(x, by = g), sigma ~ z), fam = gaussian())
    },
    twoc = {
      x2 <- round(runif(n, 0, 10), 4)
      list(d = data.frame(x = x, x2 = x2, z = z,
                          y = f(x) + 0.5 * cos(x2) + e),
           fo = bf(y ~ gp(x) + gp(x2)), fam = gaussian())
    },
    two = {
      x2 <- round(runif(n, 0, 10), 4)
      list(d = data.frame(x = x, x2 = x2, z = z,
                          y = f(x) + 0.5 * cos(x2) + e),
           fo = bf(y ~ gp(x) + gp(x2), sigma ~ z), fam = gaussian())
    },
    byp = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g,
                          y = rpois(n, exp(f(x) / 2 + 1))),
           fo = bf(y ~ g + gp(x, by = g)), fam = poisson())
    })
}
gpj_mk_rv <- function(cl, x, f, n) {
  z <- rnorm(n)
  x2 <- round(runif(n, 0, 10), 4)
  g2 <- factor(sample(c("a", "b"), n, TRUE))
  g3 <- factor(sample(c("a", "b", "c"), n, TRUE))
  g3u <- factor(sample(c("a", "b", "c"), n, TRUE, prob = c(0.47, 0.47, 0.06)))
  if (nlevels(droplevels(g3u)) < 3L) g3u[1:2] <- "c"
  switch(cl,
    by3 = list(d = data.frame(x = x, g = g3,
                              y = f(x) * c(1, -1, 0.5)[g3] + 0.02 * rnorm(n)),
               fo = bf(y ~ g + gp(x, by = g)), fam = gaussian()),
    by3u = list(d = data.frame(x = x, g = g3u,
                               y = f(x) + 0.05 * rnorm(n)),
                fo = bf(y ~ g + gp(x, by = g)), fam = gaussian()),
    byhn = list(d = data.frame(x = x, g = g2, y = f(x) + 0.3 * rnorm(n)),
                fo = bf(y ~ g + gp(x, by = g)), fam = gaussian()),
    bymix = list(d = data.frame(x = x, x2 = x2, g = g2,
                                y = f(x) + 0.5 * cos(x2) + 0.05 * rnorm(n)),
                 fo = bf(y ~ g + gp(x, by = g) + gp(x2, k = 10)),
                 fam = gaussian()),
    byiso = list(d = data.frame(x = x, x2 = x2, g = g2,
                                y = f(x) + 0.3 * cos(x2) + 0.05 * rnorm(n)),
                 fo = bf(y ~ g + gp(x, x2, by = g, iso = FALSE)),
                 fam = gaussian()),
    # lane gpjoint's control classes, which the change reaches: one
    # iso = FALSE block, and an exact gp() beside an approximate one
    aniso1 = list(d = data.frame(x = x, x2 = x2,
                                 y = f(x) + 0.3 * cos(x2) + 0.05 * rnorm(n)),
                  fo = bf(y ~ gp(x, x2, iso = FALSE)), fam = gaussian()),
    hsmix = list(d = data.frame(x = x, x2 = x2,
                                y = f(x) + 0.5 * cos(x2) + 0.05 * rnorm(n)),
                 fo = bf(y ~ gp(x) + gp(x2, k = 10)), fam = gaussian()),
    zby = list(d = data.frame(x = x, x2 = x2, g = g2,
                              y = f(x) + 0.5 * cos(x2) + 0.05 * rnorm(n)),
               fo = bf(y ~ gp(x2) + gp(x, by = g)), fam = gaussian()),
    pois2 = list(d = data.frame(x = x, x2 = x2,
                                y = rpois(n, exp(f(x) / 2 + 0.5 * cos(x2) + 1))),
                 fo = bf(y ~ gp(x) + gp(x2)), fam = poisson()),
    binby = list(d = data.frame(x = x, g = g2,
                                y = rbinom(n, 10, plogis(f(x) / 1.5))),
                 fo = bf(y | trials(10) ~ g + gp(x, by = g)),
                 fam = binomial()),
    bernby = list(d = data.frame(x = x, g = g2,
                                 y = rbinom(n, 1, plogis(1.5 * f(x)))),
                  fo = bf(y ~ g + gp(x, by = g)), fam = bernoulli()),
    pby3 = list(d = data.frame(x = x, g = g3,
                               y = rpois(n, exp(f(x) * c(1, -1, 0.5)[g3] / 2 + 1))),
                fo = bf(y ~ g + gp(x, by = g)), fam = poisson()),
    gamby = list(d = data.frame(x = x, z = z, g = g2,
                                y = rgamma(n, shape = 5,
                                           rate = 5 / exp(f(x) / 2 + 1))),
                 fo = bf(y ~ g + gp(x, by = g), shape ~ z),
                 fam = Gamma(link = "log")))
}
gpj_row <- function(set, cl, cn, n, seed) {
  if (set == "lane") {
    set.seed(74000 + seed * 31 + n)
    x <- sort(round(runif(n, 0, 10), 4))
    gpj_mk_lane(cl, x, gpj_curves[[cn]], n)
  } else {
    set.seed(91000 + seed * 37 + n)
    x <- sort(round(runif(n, 0, 10), 4))
    gpj_mk_rv(cl, x, gpj_curves[[cn]], n)
  }
}
