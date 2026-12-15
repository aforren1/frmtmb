# M1: the test-cert.R assertion on a NULL design, applied to the lane's
# pre-review olre_confounded() (the current body with the guard put back
# to `NCOL(sig[["Z"]]) > 0L`). It must read FALSE under the NCOL of R
# before 4.4.0, where the fixed function reads TRUE.
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-hdr.R")
ns <- asNamespace("frmtmb")
fixed_guard <- quote((!is.null(sig[["Z"]]) && ncol(sig[["Z"]]) > 0L))
old_guard <- quote(NCOL(sig[["Z"]]) > 0L)
hits <- 0L
swap <- function(e) {
  if (identical(e, fixed_guard)) { hits <<- hits + 1L; return(old_guard) }
  if (is.call(e)) for (i in seq_along(e)) if (!is.null(e[[i]])) e[[i]] <- swap(e[[i]])
  e
}
pre <- ns$olre_confounded
body(pre) <- swap(body(pre))
cat("guard swapped:", hits, "\n")
stopifnot(hits == 1L)
old_ncol <- new.env(parent = ns)
old_ncol$NCOL <- function(x) if (is.null(x)) 1L else base::NCOL(x)
set.seed(3)
n <- 60
d <- data.frame(x = rnorm(n), x2 = rep(c(0, 1), length.out = n), obs = factor(seq_len(n)))
d$y <- 1 + d$x + rnorm(n)
fr <- suppressWarnings(frm(bf(y ~ x + (1 | obs), sigma ~ x2), data = d, dry_run = "frame"))
bk <- fr$re_blocks[[1L]]
lp <- fr$linpreds[[bk$components[[1L]]$lp_key]]
f_fix <- ns$olre_confounded
environment(f_fix) <- old_ncol
cat("fixed, NCOL(NULL) = 1:", f_fix(fr, lp), "\n")
environment(pre) <- old_ncol
cat("pre-review, NCOL(NULL) = 1:", pre(fr, lp), "\n")
environment(pre) <- ns
cat("pre-review, this R's NCOL:", pre(fr, lp), "\n")
