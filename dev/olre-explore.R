source("dev/olre-hdr.R")
set.seed(1)
n <- 60
d <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE), h = factor(sample(1:5, n, TRUE)),
                obs = factor(seq_len(n)), g1 = factor("a"))
d$y <- 1 + d$x + rnorm(n)
show_lp <- function(fr) {
  for (k in names(fr$linpreds)) {
    lp <- fr$linpreds[[k]]
    cat("--", k, ": fields", paste(names(lp), collapse = ","), "\n")
    cat("   par", lp$par, "idx", paste(lp$idx, collapse = ","), " X cols",
        NCOL(lp$X), " nl_body", deparse(lp$nl_body), "\n")
    if (length(lp$mo)) str(lp$mo, max.level = 2)
  }
  for (bk in fr$re_blocks) {
    cat("block", bk$group_name, "n_levels", bk$n_levels, "dim", bk$dim, "dpar", bk$dpar,
        "lp_key", bk$components[[1]]$lp_key, "c_idx", paste(bk$c_idx, collapse = ","), "\n")
  }
}
fr <- frm(bf(y ~ x + (1 | obs), sigma ~ mo(z)), data = d, dry_run = "frame")
show_lp(fr)
fr <- suppressWarnings(frm(bf(y ~ a + b, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE), data = d,
          dry_run = "frame"))
show_lp(fr)
str(fr$spec, max.level = 1)
