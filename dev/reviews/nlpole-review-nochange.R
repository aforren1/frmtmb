# Review of lane nlpole: bodies with a pole outside the data span, to 17
# digits, before and after. Compare the two logs line by line.
#   REV_ARM=before|after Rscript dev/reviews/nlpole-review-nochange.R
source("dev/reviews/nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
f_mm <- bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE)
f_bin <- bf(y | trials(n) ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE)
line <- function(tag, r) {
  if (iserr(r)) return(cat("NC", tag, "ERROR", r$msg, "\n"))
  se <- tryCatch(suppressWarnings(sqrt(diag(vcov(r)))),
                 error = function(e) NA)
  cat(sprintf("NC %s | %.17g | %s | %s | %s | w %s m %s\n", tag, ll(r),
              paste(sprintf("%.17g", r$estimates$beta), collapse = " "),
              paste(sprintf("%.12g", se), collapse = " "),
              r$opt$convergence, cls(r, "w"), cls(r, "m")))
}
for (s in 1:8) {
  set.seed(1000 + s)
  x <- runif(300, 0, 4)
  # hyperbola with the pole at -0.7, t3 noise
  d <- data.frame(x = x, y = 1 / (x + 0.7) + 0.1 * rt(300, 3))
  line(sprintf("ab-t3 %d", s), tt(frm(f_ab, data = d)))
  d$y <- 1 + 1 / (x + 0.7) + rnorm(300, 0, 0.1)
  line(sprintf("cab-norm %d", s), tt(frm(f_cab, data = d)))
  x2 <- runif(300, 0.05, 5)
  d2 <- data.frame(x = x2, y = 8 * x2 / (1.5 + x2) + 0.5 * rt(300, 4))
  line(sprintf("mm-t4 %d", s), tt(frm(f_mm, data = d2)))
  d2$n <- sample(5:30, 300, replace = TRUE)
  d2$y <- rbinom(300, d2$n, plogis(-2 + 4 * x2 / (1 + x2)))
  line(sprintf("binmm %d", s),
       tt(frm(f_bin, data = d2, family = binomial())))
  d2$y <- rpois(300, 8 * x2 / (1.5 + x2))
  line(sprintf("poismm %d", s),
       tt(frm(f_mm, data = d2, family = poisson(link = "identity"))))
}
cat("DONE\n")
