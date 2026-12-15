# The NaN-gradient stop of y ~ x + (1 | obs), sigma ~ 1 + (1 | h) with
# few levels of h: is it the observation-level term, and is there a
# maximum?
source("dev/olre-hdr.R")
source("dev/olre-lib.R")
for (H in c(5, 10)) for (s in 1:2) {
  set.seed(10 * H + s)
  n <- 300
  d <- data.frame(x = rnorm(n), h = factor(sample(seq_len(H), n, TRUE)),
                  obs = factor(seq_len(n)))
  u <- rnorm(H, 0, 0.4)
  d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, 0.6 * exp(u[d$h]))
  lab <- sprintf("H %d seed %d", H, s)
  olre_show(paste(lab, "no obs term"),
            olre_run(frm(bf(y ~ x, sigma ~ 1 + (1 | h)), data = d)))
  olre_show(paste(lab, "obs term, optim"),
            olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ 1 + (1 | h)), data = d,
                         control = frmtmb_control(optimizer = "optim"))))
  olre_show(paste(lab, "obs term, sigma ~ h"),
            olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ h), data = d)))
  r <- olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ 1 + (1 | h)), data = d,
                    control = frmtmb_control(verbose = TRUE)))
  olre_show(paste(lab, "obs term, verbose"), r, tab = FALSE)
  for (x in tail(r$m, 6)) cat("  M:", substr(gsub("\n", " ", x), 1, 200), "\n")
}
