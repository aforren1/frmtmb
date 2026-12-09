# Poisson g + gp(x, by = g) + gp(x2, k = 10): two exact length scales
# beside an approximate field, a silent short stop.
case <- list(
  id = "d-gp-hbypois",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane gpjoint': LOW 'Poisson `g + gp(x, by = g) + gp(x2, k =",
    "10)` stops silently short on 7 of 20 fits, by up to 1.621'.",
    "Construction: dev/reviews/gpjoint-rv-hs.R class hbypois, curve",
    "smooth, n 80, seed 1 (seed 62000 + 43 seed + n): 1.621 below the best",
    "of 10 theta starts, code 0, no warning, on rellib-r29",
    "(dev/dcorpus-b-hs.R hbypois 1:2 c(40, 80))."),
  mechanism = "gp length scales",
  family_group = "count",
  extension = "core",
  re = "gp exact by 2 levels + gp approximate",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    n <- 80
    set.seed(62000 + 43 * seed + n)
    x <- sort(round(runif(n, 0, 10), 4))
    x2 <- round(runif(n, 0, 10), 4)
    x3 <- round(runif(n, 0, 10), 4)
    z <- rnorm(n)
    g <- factor(sample(c("a", "b"), n, TRUE))
    f <- sin(x)
    e <- rnorm(n)
    h <- 0.5 * cos(x2)
    y <- rpois(n, exp(f / 2 + h + 1))
    data.frame(x = x, x2 = x2, z = z, g = g, y = y)
  },
  fit = function(d, ...) frm(bf(y ~ g + gp(x, by = g) + gp(x2, k = 10)),
                             family = poisson(), data = d, ...),
  # A count response, so the draw moves the gp input x, on every other
  # row: gp() scales x by its spread, so x times (1 + 2e-15 k) on every
  # row cancels and left draw 1 bitwise equal to draw 0 (gap
  # 1.6213524930553831 on both in the first 2-draw check).
  ulp = function(d, k) {
    if (k == 0) return(d)
    odd <- seq_len(nrow(d)) %% 2 == 1
    d$x[odd] <- d$x[odd] * (1 + 2e-15 * k)
    d
  },
  ref = list(
    # the reviewer's starts (dev/reviews/gpjoint-rv-hs.R ref_starts():
    # each sd at 1, the exact length scales at r1, the approximate one at
    # 0.3 r2), with the two levels' exact length scales crossed, as the
    # levels can take different scales and the default box around the
    # fit's basin does not cross between them
    starts = function(keys, p_fit) {
      th <- grep("^theta:", keys)
      # the blocks' theta positions, read from the frame as the reviewer
      # did, not assumed
      f0 <- case$fit(case$data(case$seed), dry_run = "objective")
      bks <- Filter(function(b) b$covstruct %in% c("gp", "hsgp"),
                    f0$frame$re_blocks)
      ex <- Filter(function(b) b$covstruct == "gp", bks)
      gr <- c(0.1, 0.3, 1, 3, 8)
      out <- NULL
      for (r1 in gr) for (r1b in gr) for (r2 in c(0.3, 3)) {
        p <- p_fit
        for (b in bks) {
          r <- if (b$covstruct == "hsgp") r2 * 0.3 else
            if (identical(b, ex[[1]])) r1 else r1b
          p[th[b$theta_idx[1]]] <- 0
          p[th[b$theta_idx[-1]]] <- log(r)
        }
        out <- rbind(out, p)
      }
      out
    }
  )
)
