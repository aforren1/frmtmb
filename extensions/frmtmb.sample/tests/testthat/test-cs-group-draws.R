# Group-level category-specific effects, (cs(1) | g), in the draws methods.

test_that("the draws methods read a level's effect at each threshold", {
  skip_on_cran()
  skip_sampler()
  set.seed(4)
  G <- 8
  u <- matrix(rnorm(3 * G, 0, 0.8), G)
  d <- data.frame(g = factor(rep(seq_len(G), each = 15)), x = rnorm(15 * G))
  y <- rep(4L, nrow(d))
  for (k in 3:1) {
    y[runif(nrow(d)) < plogis(c(-1, 0, 0.8)[k] - 0.5 * d$x - u[d$g, k])] <- k
  }
  d$y <- factor(y, ordered = TRUE)
  fs <- suppressWarnings(suppressMessages(
    frm_sample(y ~ x + (cs(1) || g), data = d, family = sratio(),
               chains = 1, iter = 200, refresh = 0, seed = 1)))
  nm <- paste0("Intercept[", 1:3, "]")
  expect_true(all(c(paste0("sd_g__", nm), "r_g[2,Intercept[3]]") %in%
                    variables(fs)))
  m <- as.matrix(fs)
  # sratio()'s probabilities at draw i, from the draws by name
  probs <- function(i, nd, re = TRUE) {
    h <- lapply(1:3, function(k) {
      r <- if (re) m[i, paste0("r_g[", nd$g, ",Intercept[", k, "]]")] else 0
      plogis(m[i, paste0("b_Intercept[", k, "]")] - m[i, "b_x"] * nd$x - r)
    })
    h <- do.call(cbind, h)
    cbind(h[, 1], (1 - h[, 1]) * h[, 2], (1 - h[, 1]) * (1 - h[, 2]) * h[, 3],
          (1 - h[, 1]) * (1 - h[, 2]) * (1 - h[, 3]))
  }
  ep <- posterior_epred(fs)
  ll <- log_lik(fs)
  nd <- d[c(1, 40, 100), c("x", "g")]
  en <- posterior_epred(fs, newdata = nd)
  for (i in c(1, 50)) {
    P <- probs(i, d)
    expect_equal(unname(ep[i, , ]), unname(P), tolerance = 1e-10)
    expect_equal(unname(ll[i, ]),
                 log(P[cbind(seq_len(nrow(d)), as.integer(d$y))]),
                 tolerance = 1e-10)
    expect_equal(unname(en[i, , ]), unname(probs(i, nd)), tolerance = 1e-10)
  }
  # simulated at new data, with and without the levels' effects
  big <- nd[rep(1, 400), ]
  for (re in list(NULL, NA)) {
    set.seed(1)
    pp <- posterior_predict(fs, newdata = big, re_formula = re)
    want <- colMeans(do.call(rbind, lapply(seq_len(nrow(m)), function(i) {
      probs(i, nd[1, ], re = is.null(re))
    })))
    got <- vapply(1:4, function(k) mean(pp == k), 0)
    expect_equal(got, want, tolerance = 0.02)
  }
})
