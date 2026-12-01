# Review of lane parity3: data for the brms and frmtmb arms of the
# ranef()/coef() shape comparison on models the lane did not run. Base R
# only. Seed 20261124.
p3r_data <- function() {
  set.seed(20261124)
  n <- 240
  g <- factor(rep(sprintf("g%02d", 1:12), each = n / 12))
  # a factor whose level order is NOT alphabetical, to see the order
  h2 <- factor(sample(c("zz", "bb", "mm", "aa", "qq", "cc"), n, TRUE),
               levels = c("zz", "bb", "mm", "aa", "qq", "cc"))
  # by-variable constant within g
  f <- factor(ifelse(as.integer(g) %% 2 == 0, "even", "odd"))
  a <- factor(rep(sprintf("a%d", 1:4), each = n / 4))
  b <- factor(rep(rep(sprintf("b%d", 1:3), each = n / 12), 4))
  x <- rnorm(n)
  z <- rnorm(n)
  ug <- rnorm(12, 0, 0.7)[g]
  sg <- rnorm(12, 0, 0.3)[g]
  uh <- rnorm(6, 0, 0.5)[h2]
  uab <- rnorm(12, 0, 0.4)[interaction(a, b)]
  y <- 1 + (0.5 + sg) * x + 0.3 * z + ug + uh + uab + rnorm(n)
  y1 <- 1 + 0.5 * x + ug + rnorm(n)
  y2 <- -1 + 0.2 * x + 0.8 * ug + rnorm(n, 0, 0.7)
  # categorical with three categories
  e1 <- 0.5 + 0.8 * x + ug
  e2 <- -0.2 - 0.5 * x + 0.5 * ug
  pr <- cbind(1, exp(e1), exp(e2))
  pr <- pr / rowSums(pr)
  ycat <- factor(apply(pr, 1, function(p) sample(c("A", "B", "C"), 1,
                                                  prob = p)))
  # nonlinear
  xn <- runif(n, 0, 3)
  Ag <- rnorm(12, 0, 0.3)[g]
  kh <- rnorm(6, 0, 0.1)[h2]
  ynl <- (2 + Ag) * exp(-(0.6 + kh) * xn) + rnorm(n, 0, 0.1)
  # multi-membership
  g1 <- factor(sample(sprintf("m%d", 1:8), n, TRUE))
  g2 <- factor(sample(sprintf("m%d", c(1:6, 9, 10)), n, TRUE))
  um <- rnorm(10, 0, 0.6)
  names(um) <- sprintf("m%d", 1:10)
  ymm <- 1 + 0.5 * x + 0.5 * (um[as.character(g1)] +
                                um[as.character(g2)]) + rnorm(n)
  # ordinal for cs()
  lat <- 0.8 * x + ug + rlogis(n)
  ord <- factor(cut(lat, c(-Inf, -1, 0.5, 2, Inf), labels = FALSE),
                ordered = TRUE)
  data.frame(y, y1, y2, ycat, ynl, xn, ymm, ord, x, z, g, h2, f, a, b,
             g1, g2)
}

p3r_models <- function(bf, gaussian, categorical, acat, mvbind = NULL,
                       gr, mm, cs, set_rescor) {
  list(
    multi = list(f = bf(y ~ x + z + (1 + x | g) + (0 + z | g) + (1 | h2)),
                 fam = gaussian()),
    dbar = list(f = bf(y ~ x + (1 + x || g)), fam = gaussian()),
    grby = list(f = bf(y ~ x + (1 | gr(g, by = f))), fam = gaussian()),
    nest = list(f = bf(y ~ x + (1 | a / b)), fam = gaussian()),
    mv = list(f = bf(y1 ~ x + (1 | p | g)) + bf(y2 ~ x + (1 | p | g)) +
                set_rescor(FALSE), fam = NULL),
    cat = list(f = bf(ycat ~ x + (1 | g)), fam = categorical()),
    nl = list(f = bf(ynl ~ A * exp(-k * xn), A ~ 1 + (1 | g),
                     k ~ 1 + (1 | h2), nl = TRUE), fam = gaussian()),
    mm = list(f = bf(ymm ~ x + (1 | mm(g1, g2))), fam = gaussian()),
    cs = list(f = bf(ord ~ cs(x) + (1 | g)), fam = acat()),
    dsig = list(f = bf(y ~ x + (1 + x | g), sigma ~ z + (1 | h2)),
                fam = gaussian())
  )
}
