# Lane gpby (round of 2026-12-03), fix round 1, H2: how many steps of the
# joint sweep to descend from. One process, the lane build of fix round 1
# (the joint maximum is a second start beside the base start). Per row
# four arms, rotated row by row:
#   off  gp_marginal_joint() mocked to return no cell: the base's start
#   m1, m3, m11  gp_joint_steps set to 1, 3 and 11 (11 = every step)
# each with logLik, code, warning classes and wall time; and, with ref =
# 1, a reference: the best of theta starts per gp() block (length scale
# 0.1, 0.3, 1, 3, 8 at sd 1; an iso = FALSE block takes every pair of
# 0.1, 0.3, 1, 3, 8 by 0.3, 3, 30), which bypasses the start scan.
# Row sets:
#   lane  dev/gpby-r87-scope.R's data (seed 74000 + 31 seed + n)
#   rv    dev/reviews/gpby-rv-grid.R's data (seed 91000 + 37 seed + n)
#   Rscript dev/gpby-r87-mgrid.R <set> <classes> <seeds> <ns> <ref 0|1>
args <- commandArgs(TRUE)
set <- args[1]
classes <- strsplit(args[2], ",")[[1]]
seeds <- eval(parse(text = args[3]))
nns <- eval(parse(text = args[4]))
do_ref <- identical(args[5], "1")
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM mgrid | frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real_joint <- ns$gp_marginal_joint
real_steps <- ns$gp_joint_steps
stopifnot(is.function(real_joint), is.function(ns$gp_marginal_joint_max))
fitq <- function(...) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w), el = proc.time()[[3]] - t0)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x),
               step = function(x) 2 * (x > 5) - 1)
mk_lane <- function(cl, x, f, n) {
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
mk_rv <- function(cl, x, f, n) {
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
arm_set <- function(a) {
  if (a == "off") {
    put("gp_marginal_joint", function(...) list())
  } else {
    put("gp_joint_steps", as.integer(sub("m", "", a)))
  }
}
arm_reset <- function() {
  put("gp_marginal_joint", real_joint)
  put("gp_joint_steps", real_steps)
}
arms0 <- c("off", "m1", "m3", "m11")
row <- 0L
for (cl in classes) for (seed in seeds) for (cn in names(curves)) {
  for (n in nns) {
    if (set == "lane") {
      set.seed(74000 + seed * 31 + n)
      x <- sort(round(runif(n, 0, 10), 4))
      m <- mk_lane(cl, x, curves[[cn]], n)
    } else {
      set.seed(91000 + seed * 37 + n)
      x <- sort(round(runif(n, 0, 10), 4))
      m <- mk_rv(cl, x, curves[[cn]], n)
    }
    row <- row + 1L
    arms <- arms0[(seq_along(arms0) + row - 2L) %% 4L + 1L]
    res <- list()
    for (a in arms) {
      arm_set(a)
      res[[a]] <- fitq(m$fo, data = m$d, family = m$fam)
      arm_reset()
    }
    txt <- vapply(arms0, function(a) {
      r <- res[[a]]
      if (inherits(r$fit, "error")) return(sprintf("%s ERROR", a))
      sprintf("%s %.6f c%d [%s] %.2f", a, as.numeric(logLik(r$fit)),
              r$fit$opt$convergence, paste(r$warn, collapse = ","), r$el)
    }, "")
    ref <- NA_real_
    if (do_ref && !inherits(res$off$fit, "error")) {
      f0 <- res$off$fit
      bks <- Filter(function(b) b$covstruct %in% c("gp", "hsgp"),
                    f0$frame$re_blocks)
      aniso <- any(vapply(bks, function(b) length(b$theta_idx) > 2L, NA))
      grid <- if (aniso) {
        expand.grid(r1 = c(0.1, 0.3, 1, 3, 8), r2 = c(0.3, 3, 30))
      } else data.frame(r1 = c(0.1, 0.3, 1, 3, 8), r2 = NA)
      ref <- -Inf
      for (i in seq_len(nrow(grid))) {
        th <- f0$estimates$theta
        for (b in bks) {
          li <- b$theta_idx[-1]
          th[b$theta_idx[1]] <- 0
          th[li] <- log(if (length(li) > 1L) c(grid$r1[i], grid$r2[i],
                                              rep(1, length(li) - 2L))[
                                                seq_along(li)] else grid$r1[i])
        }
        r2 <- fitq(m$fo, data = m$d, family = m$fam,
                   start = list(theta = th))
        if (inherits(r2$fit, "error")) next
        v <- as.numeric(logLik(r2$fit))
        if (is.finite(v) && v > ref) ref <- v
      }
    }
    cat(sprintf("MG %s %s %s %d %d | %s | ref %.6f\n", set, cl, cn, n, seed,
                paste(txt, collapse = " | "), ref))
    flush.console()
  }
}
cat("MG DONE\n")
