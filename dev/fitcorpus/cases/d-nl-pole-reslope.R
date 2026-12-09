# a / (x + b) with a random slope on a column far from zero in a.
case <- list(
  id = "d-nl-pole-reslope",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release', 'From the",
    "consolidation': MEDIUM. A nonlinear pole body with a centered random",
    "slope on its numerator stops 556 to 623 below the hole start's",
    "maximum. Construction: dev/rel088-ms4-nlslope.R, seed 1 (default",
    "-26.99 against -9.81 from start = list(beta = c(1, -1.9)))."),
  mechanism = "nonlinear poles",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope, correlated, in a nonlinear parameter",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    x <- runif(400, 0, 4)
    x <- x[abs(x - 2) > 0.3]
    n <- length(x)
    g <- factor(sample(1:20, n, TRUE))
    z <- stats::rnorm(n)
    ua <- stats::rnorm(20, 0, 0.3)[g]
    us <- stats::rnorm(20, 0, 0.1)[g]
    data.frame(x = x, g = g, t = 2000 + 3 * z,
               y = (1 + ua + us * z) / (x - 2) + rnorm(n, 0, 0.2))
  },
  fit = function(d, ...) frm(bf(y ~ a / (x + b), a ~ 1 + (1 + t | g), b ~ 1,
                                nl = TRUE), data = d, ...),
  ref = list(
    # The exact marginal: the random effects enter the numerator linearly,
    # so y ~ N(a / (x + b), Z G Z' + s^2 I) with Z_i = (1, t_i) / (x_i + b)
    # in its group (the review's dev/dcorpus-rev-polecheck.R, which shows
    # it equals the tape at the reference, 9.811533). Maximized here from
    # its own starts (b across the poles, every other parameter at a
    # generic value), with the correlation written tanh(r): the maximum
    # over (-1, 1) does not depend on the transform. No constant.
    indep = function(d) {
      gi <- as.integer(d$g)
      grp <- split(seq_len(nrow(d)), gi)
      nll <- function(p) {
        a0 <- p[1]; b <- p[2]; s <- exp(p[3]); sd0 <- exp(p[4])
        sd1 <- exp(p[5]); rho <- tanh(p[6])
        G <- matrix(c(sd0^2, rho * sd0 * sd1, rho * sd0 * sd1, sd1^2), 2)
        den <- d$x + b
        if (any(abs(den) < 1e-8)) return(Inf)
        r <- d$y - a0 / den
        tot <- 0
        for (i in grp) {
          Zg <- cbind(1, d$t[i]) / den[i]
          V <- Zg %*% G %*% t(Zg)
          diag(V) <- diag(V) + s^2
          L <- tryCatch(chol(V), error = function(e) NULL)
          if (is.null(L)) return(Inf)
          z <- backsolve(L, r[i], transpose = TRUE)
          tot <- tot + sum(log(diag(L))) + 0.5 * sum(z^2) +
            length(i) / 2 * log(2 * pi)
        }
        tot
      }
      best <- Inf
      for (b in c(seq(-2.3, -1.7, by = 0.05), seq(-4.5, 0.5, by = 0.5))) {
        for (a0 in c(1, -1)) {
          o <- tryCatch(stats::optim(c(a0, b, log(0.2), log(0.3), log(0.03),
                                       0), nll, method = "BFGS",
                                     control = list(maxit = 3000,
                                                    reltol = 1e-14)),
                        error = function(e) NULL)
          if (!is.null(o) && is.finite(o$value)) {
            o2 <- tryCatch(stats::optim(o$par, nll, method = "Nelder-Mead",
                                        control = list(maxit = 4000,
                                                       reltol = 1e-15)),
                           error = function(e) o)
            best <- min(best, o$value, o2$value)
          }
        }
      }
      list(nll = best, how = paste("hand-written exact gaussian marginal,",
                                   "plain R, 40 starts across the poles"))
    },
    # The hole start of the item, as a start of the multi-start: the
    # random starts of the box rarely put b in the hole at -2.
    # The stop's correlation parameter ran to -6180; the box holds it
    # where its transform still moves (5 units).
    starts = function(keys, p_fit) {
      d <- case$data(case$seed)
      f <- suppressWarnings(suppressMessages(frm(bf(y ~ a / (x + b),
        a ~ 1 + (1 + t | g), b ~ 1, nl = TRUE), data = d,
        start = list(beta = c(1, -1.9)))))
      p0 <- as.numeric(f$opt$par)
      # and ten starts jittered around it (sd 0.3 on every coordinate),
      # to see whether its basin is reached from more than one point
      set.seed(45)
      rbind(p0, t(replicate(10, p0 + rnorm(length(p0), 0, 0.3))))
    },
    box = list("beta:b_(Intercept)" = c(-4.5, 0.5),
               "beta:a_(Intercept)" = c(-3, 3),
               "theta:theta_3" = c(-5, 5))
  )
)
