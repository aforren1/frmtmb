# Second short check of lane nlpole (fix round 2); copy of
# nlpole-short-sepcert.R with student_t(1, 0, 1) and a bound at about 50x.
# Short check of lane nlpole fix round 1: the two-point certificate of
# sep_certificate_nl() with a prior that is not monotone along the ray
# (cauchy, student_t) and with a bound between 2x and 1000x. Separated
# bernoulli band data (y = x > 2), a / (x + b). For each fit: the
# penalized objective along a (b held) at 1, 2, 10, 100, 1000, 1e4 times
# the estimate, to see whether the ray has a minimum the two points miss.
#   REV_ARM=before|after Rscript dev/reviews/nlpole-short-sepcert.R
source("dev/reviews/nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
ray <- function(r) {
  p <- r$opt$par
  vapply(c(1, 2, 10, 100, 1000, 1e4), function(f) {
    q <- p; q[1] <- f * p[1]
    v <- tryCatch(r$obj$fn(q), error = function(e) NA)
    as.numeric(v)
  }, 1)
}
cases <- list(
  cauchy01 = list(pr = c(prior(cauchy(0, 1), nlpar = "a"),
                         prior(normal(-2, 1), nlpar = "b")),
                  st = c(1, -2)),
  cauchy5 = list(pr = c(prior(cauchy(0, 5), nlpar = "a"),
                        prior(normal(-2, 1), nlpar = "b")),
                 st = c(1, -2)),
  t3 = list(pr = c(prior(student_t(3, 0, 2.5), nlpar = "a"),
                   prior(normal(-2, 1), nlpar = "b")),
            st = c(1, -2)),
  t3far = list(pr = c(prior(student_t(3, 0, 2.5), nlpar = "a"),
                      prior(normal(-2, 1), nlpar = "b")),
               st = c(1221, -2.01)),
  ub100far = list(pr = c(prior(normal(0, 1e4), nlpar = "a", ub = 100),
                         prior(normal(-2, 1), nlpar = "b")),
                  st = c(50, -2.01)),
  ub1e4far = list(pr = c(prior(normal(0, 1e4), nlpar = "a", ub = 1e4),
                         prior(normal(-2, 1), nlpar = "b")),
                  st = c(1221, -2.01)),
  flatfar = list(pr = NULL, st = c(1221, -2.01)),
  t1 = list(pr = c(prior(student_t(1, 0, 1), nlpar = "a"),
                   prior(normal(-2, 1), nlpar = "b")), st = c(1, -2)),
  t1small = list(pr = c(prior(student_t(1, 0, 1), nlpar = "a"),
                        prior(normal(-2, 1), nlpar = "b")), st = c(0.05, -2)),
  t1far = list(pr = c(prior(student_t(1, 0, 1), nlpar = "a"),
                      prior(normal(-2, 1), nlpar = "b")), st = c(1221, -2.01)),
  ub50x = list(pr = c(set_prior("", nlpar = "a", ub = 200),
                      prior(normal(-2, 1), nlpar = "b")), st = c(4, -2)),
  ub50xn = list(pr = c(prior(normal(0, 1e4), nlpar = "a", ub = 200),
                       prior(normal(-2, 1), nlpar = "b")), st = c(4, -2))
)
for (nm in names(cases)) for (s in 1:4) {
  cs <- cases[[nm]]
  set.seed(800 + s)
  x <- runif(100, 0, 4)
  d <- data.frame(x = x, y = as.integer(x > 2))
  r <- tt(if (is.null(cs$pr)) {
    frm(f_ab, data = d, family = bernoulli(), start = list(beta = cs$st))
  } else {
    frm(f_ab, data = d, family = bernoulli(), prior = cs$pr,
        start = list(beta = cs$st))
  })
  if (iserr(r)) { cat("SC", nm, s, "ERROR", r$msg, "\n"); next }
  se <- suppressWarnings(sqrt(diag(vcov(r))))
  rv <- ray(r)
  cat(sprintf(paste0("SC %s %d | pen %.6f code %s | a %.6g b %.6g | se %s",
                     " | w %s | ray x1,2,10,100,1e3,1e4: %s\n"),
              nm, s, -r$opt$objective, r$opt$convergence,
              r$estimates$beta[1], r$estimates$beta[2],
              paste(signif(se, 3), collapse = " "), cls(r, "w"),
              paste(signif(rv, 7), collapse = " ")))
}
cat("DONE\n")
