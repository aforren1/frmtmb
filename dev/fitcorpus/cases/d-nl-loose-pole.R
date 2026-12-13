# A pole body on loose data: y ~ a / (x + b), the rows on both sides of the
# pole at x = 1.3.
case <- list(
  id = "d-nl-loose-pole",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.84.0 release', the loose-data",
    "pole item of lane nlpole (closed by a decision to document, not by a",
    "fix). Construction: dev/nlpole-loose.R (c5198119), as the review of",
    "lane dcorpus reran it (dev/dcorpus-rev-loose.R): n 50,",
    "0.2 / (x - 1.3) + N(0, 1.5), seed 930 + 10, the largest silent stop",
    "of 12 seeds (6.86 short, no warning, no message on 0.88.0)."),
  mechanism = "nonlinear poles",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 940L,
  data = function(seed) {
    set.seed(seed)
    x <- stats::runif(400, 0, 3)
    x <- x[abs(x - 1.3) > 0.5][1:50]
    data.frame(x = x, y = 0.2 / (x - 1.3) + stats::rnorm(50, 0, 1.5))
  },
  fit = function(d, ...) frm(bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE),
                             data = d, ...),
  ref = list(
    # route B is an exact profile maximized in every gap between the poles,
    # a global maximum by construction, so one start of route A reaching
    # it is enough (settle.R)
    exhaustive = TRUE,
    # The exact profile: for fixed b the model is linear in a, so a and
    # sigma have closed forms and the gaussian log-likelihood is
    # -n/2 (log(2 pi RSS / n) + 1), the package's; b is optimized in every
    # gap between the rows' poles -x and beyond both ends (the review's
    # glob1()). No constant.
    indep = function(d) {
      x <- d$x
      y <- d$y
      n <- length(y)
      prof <- function(b) {
        z <- 1 / (x + b)
        a <- sum(y * z) / sum(z * z)
        rss <- sum((y - a * z)^2)
        -n / 2 * (log(2 * pi * rss / n) + 1)
      }
      w <- sort(unique(-x))
      r <- diff(range(w))
      iv <- rbind(cbind(w[-length(w)], w[-1L]), c(w[1] - 1e3 * r, w[1]),
                  c(w[length(w)], w[length(w)] + 1e3 * r))
      best <- -Inf
      for (i in seq_len(nrow(iv))) {
        o <- stats::optimize(prof, iv[i, ], maximum = TRUE, tol = 1e-12)
        best <- max(best, o$objective)
      }
      list(nll = -best, how = "exact profile in b over every gap of the poles")
    },
    # the poles -x span (-3, 0): starts across them, and the exact
    # profile's maximizer in every gap (b, the closed-form a and sigma)
    starts = function(keys, p_fit) {
      d <- case$data(case$seed)
      x <- d$x
      y <- d$y
      n <- length(y)
      ja <- grep("^beta:a_", keys)
      jb <- grep("^beta:b_", keys)
      js <- grep("^betad:sigma", keys)
      at <- function(b) {
        z <- 1 / (x + b)
        a <- sum(y * z) / sum(z * z)
        p <- p_fit
        p[ja] <- a
        p[jb] <- b
        p[js] <- log(sqrt(sum((y - a * z)^2) / n))
        p
      }
      prof <- function(b) {
        z <- 1 / (x + b)
        a <- sum(y * z) / sum(z * z)
        -n / 2 * (log(2 * pi * sum((y - a * z)^2) / n) + 1)
      }
      w <- sort(unique(-x))
      out <- NULL
      for (i in seq_len(length(w) - 1)) {
        o <- stats::optimize(prof, c(w[i], w[i + 1]), maximum = TRUE,
                             tol = 1e-12)
        out <- rbind(out, at(o$maximum))
      }
      for (b in seq(-3.2, 0.2, by = 0.1)) out <- rbind(out, at(b))
      out
    }
  )
)
