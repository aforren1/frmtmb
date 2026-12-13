# Helper b of lane dcorpus: pick the seeds of the slope items on 0.88.0.
# Per design and seed: the default (or autoscale = FALSE) fit's logLik and
# warnings against the twin on a column the model absorbs (lme4 where it
# fits the same model, else frm on the twin).
#   Rscript dev/dcorpus-b-probe1.R <library> <design> <seeds>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
des <- a[2]
seeds <- eval(parse(text = a[3]))
std <- function(x) (x - mean(x)) / sd(x)
run1 <- function(expr) {
  w <- character(0); m <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(c) {
      w <<- c(w, substr(conditionMessage(c), 1, 70))
      invokeRestart("muffleWarning")
    }, message = function(c) {
      m <<- c(m, substr(conditionMessage(c), 1, 50))
      invokeRestart("muffleMessage")
    })
  list(f = f, w = w, m = m, el = proc.time()[[3]] - t0)
}
ll <- function(r) if (inherits(r$f, "error")) NA else as.numeric(logLik(r$f))
gen <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300); z2 <- rnorm(300)
  b0 <- rnorm(20, 0, 0.5); b1 <- rnorm(20, 0, 0.5); b2 <- rnorm(20, 0, 0.5)
  e <- rnorm(300); ht <- rt(300, df = 1) * 20
  list(g = g, z = z, z2 = z2, b0 = b0, b1 = b1, b2 = b2, e = e, ht = ht,
       i = seq_len(300))
}
for (seed in seeds) {
  if (des == "noint") {
    b <- gen(seed)
    x <- 5 + 0.1 * b$z; x[c(7, 150, 290)] <- 50
    d <- data.frame(g = b$g, x = x,
                    y = 0.5 + (0.3 + b$b1[b$g]) * b$z + b$e)
    r <- run1(frm(y ~ x + (0 + x | g), data = d))
    dt <- d; dt$x <- d$x / sd(d$x)
    l4 <- lme4::lmer(y ~ x + (0 + x | g), data = dt, REML = FALSE)
    lt <- as.numeric(logLik(l4)) - 0
    # (0 + x | g) on x / s: the slope's sd scales by s, same likelihood
    cat(sprintf("noint seed %d D %.6f lme4twin %.6f gap %.4f nw %d [%s] %.1fs\n",
                seed, ll(r), lt, lt - ll(r), length(r$w),
                paste(unique(r$w), collapse = " | "), r$el))
  } else if (des == "grbyz") {
    # dev/reviews/slopes2-rv-bulk.R design grby: a year with 30 percent
    # zeros in each level of gr(g, by = h), the default
    b <- gen(seed)
    d <- data.frame(g = b$g, h = factor(as.integer(b$g) > 10),
                    x = ifelse(b$i %% 10 < 3, 0, 2000 + 3 * b$z), x2 = b$z2,
                    y = 0.5 + b$b0[b$g] + (0.3 + b$b1[b$g]) * b$z + b$e)
    fo <- y ~ 1 + (1 + x | gr(g, by = h))
    r <- run1(frm(fo, data = d))
    dt <- d; dt$x <- std(d$x)
    rt <- run1(frm(fo, data = dt))
    cat(sprintf("grbyz seed %d D %.6f twin %.6f gap %.4f nw %d [%s] %.1fs | twin nw %d\n",
                seed, ll(r), ll(rt), ll(rt) - ll(r), length(r$w),
                paste(unique(r$w), collapse = " | "), r$el, length(rt$w)))
  } else if (des == "grby3") {
    set.seed(8440 + seed)
    G <- 24
    g <- factor(rep(seq_len(G), times = rep(c(8, 12, 20), each = 8)))
    n <- length(g)
    h <- factor(c("a", "b", "c")[(as.integer(g) - 1) %/% 8 + 1])
    z <- rnorm(n)
    d <- data.frame(g = g, h = h, x = 1990 + 2 * z + as.integer(h))
    d$y <- 1 + rnorm(G, 0, 0.6)[g] + (0.4 + rnorm(G, 0, 0.4)[g]) * z +
      rnorm(n)
    fo <- y ~ 1 + (1 + x | gr(g, by = h))
    r <- run1(frm(fo, data = d, control = frmtmb_control(autoscale = FALSE)))
    dt <- d; dt$x <- std(d$x)
    rt <- run1(frm(fo, data = dt))
    cat(sprintf("grby3 seed %d F %.6f twin %.6f gap %.4f nw %d [%s] nm %d %.1fs | twin nw %d\n",
                seed, ll(r), ll(rt), ll(rt) - ll(r), length(r$w),
                paste(unique(r$w), collapse = " | "), length(r$m), r$el,
                length(rt$w)))
  } else if (des == "smooth") {
    s <- if (seed >= 10) 0.1 else 0.03
    set.seed(seed)
    g <- factor(rep(1:20, each = 15)); n <- 300
    z <- rnorm(n)
    eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
    d <- data.frame(g = g, x = 2000 + s * z, y = eta + rnorm(n))
    set.seed(100 + seed)
    d$w <- runif(nrow(d))
    fo <- y ~ s(w) + x + (1 + x | g)
    r <- run1(frm(fo, data = d))
    dt <- d; dt$x <- std(d$x)
    rt <- run1(frm(fo, data = dt))
    cat(sprintf("smooth seed %d D %.7f twin %.7f gap %.3g nw %d [%s] m [%s] %.1fs | twin nw %d\n",
                seed, ll(r), ll(rt), ll(rt) - ll(r), length(r$w),
                paste(unique(r$w), collapse = " | "),
                paste(unique(r$m), collapse = " | "), r$el, length(rt$w)))
  } else if (des == "prior") {
    s <- c(3, 0.3, 0.03)[seed %/% 100]
    set.seed(11)
    g <- factor(rep(1:24, each = 15)); n <- length(g)
    z <- rnorm(n); z2 <- rnorm(n)
    b0 <- rnorm(24, 0, 0.6); b1 <- rnorm(24, 0, 0.4)
    d <- data.frame(g = g, x = 2000 + s * z, x2 = 100 + 2 * z2)
    d$y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + rnorm(n)
    pp <- list(list("b", 100), list("b", 0.1), list("b", 0.01),
               list("sd", 1), list("sd", 0.05), list("sd", 0.005))[[seed %% 100]]
    pr <- function(m) if (pp[[1]] == "b") {
      set_prior(sprintf("normal(0, %.17g)", pp[[2]] * m), class = "b",
                coef = "x")
    } else {
      set_prior(sprintf("student_t(3, 0, %.17g)", pp[[2]] * m), class = "sd",
                group = "g", coef = "x")
    }
    r <- run1(frm(y ~ x + (1 + x | g), data = d, prior = pr(1)))
    r2 <- run1(frm(y ~ x + (1 + x | g), data = d, prior = pr(1),
                   control = frmtmb_control(autoscale = FALSE)))
    fn <- function(r) if (inherits(r$f, "error")) NA else r$f$opt$objective
    cat(sprintf("prior seed %d D obj %.6f F obj %.6f nw %d [%s] %.1fs\n",
                seed, fn(r), fn(r2), length(r$w),
                paste(unique(r$w), collapse = " | "), r$el))
  } else if (des %in% c("osa", "lrb")) {
    set.seed(seed)
    if (des == "osa") {
      d <- data.frame(x = rnorm(200), g = factor(rep(1:20, each = 10)))
      d$t <- rep(1:10, 20)
      z <- rnorm(200)
      d$yr <- 2000 + 3 * z
      d$bin <- rbinom(200, 1, plogis(0.2 + 0.4 * d$x +
        rnorm(20, 0, 0.6)[d$g] + rnorm(20, 0, 0.3)[d$g] * z))
    } else {
      d <- expand.grid(t = 1:5, g = factor(1:30))
      d <- d[order(d$g, d$t), ]
      n <- nrow(d)
      d$x <- rnorm(n)
      z <- rnorm(n)
      d$yr <- 2000 + 3 * z
      e <- as.vector(replicate(30, arima.sim(list(ar = 0.5), 5, sd = 0.5)))
      d$bin <- rbinom(n, 1, plogis(0.4 * d$x + e +
        rnorm(30, 0, 0.3)[d$g] * z))
    }
    fo <- bin ~ x + (1 + yr | g) + ar(t, g, cov = TRUE)
    r <- run1(frm(fo, family = bernoulli(), data = d))
    dt <- d; dt$yr <- std(d$yr)
    rt <- run1(frm(fo, family = bernoulli(), data = dt))
    cat(sprintf("%s seed %d D %.6f twin %.6f gap %.4f nw %d [%s] %.1fs | twin nw %d [%s]\n",
                des, seed, ll(r), ll(rt), ll(rt) - ll(r), length(r$w),
                paste(unique(r$w), collapse = " | "), r$el, length(rt$w),
                paste(unique(rt$w), collapse = " | ")))
  }
}
