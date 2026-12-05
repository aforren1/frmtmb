# Review of lane ordbeta, probe F: compat rows of ordbeta against xbeta;
# frm_sample default priors against brms 2.24.0's default_prior() on
# cases the lane's test does not cover.
# Output: dev/reviews/ordbeta-rv-out/f.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
ob <- frm_compat(NULL, "ordbeta")
xb <- frm_compat(NULL, "xbeta")
key <- function(t) ifelse(t$feature_a %in% c("ordbeta", "xbeta"), t$feature_b, t$feature_a)
ob$k <- key(ob); xb$k <- key(xb)
m <- merge(ob[, c("k", "status")], xb[, c("k", "status")], by = "k",
           suffixes = c(".ordbeta", ".xbeta"), all = TRUE)
cat("pairs:", nrow(m), " same status:", sum(m$status.ordbeta == m$status.xbeta, na.rm = TRUE), "\n")
print(m[is.na(m$status.ordbeta) | is.na(m$status.xbeta) |
          m$status.ordbeta != m$status.xbeta, ])

cat("\n-- default priors, brms 2.24.0 --\n")
set.seed(1)
d <- data.frame(x = rnorm(100))
d$y <- c(0, 1, runif(98))
cases <- list(
  list(f = brms::bf(y ~ x, kappa ~ x), fam = brms::ordbeta(link_kappa = "softplus")),
  list(f = brms::bf(y ~ x), fam = brms::ordbeta(link_kappa = "identity", link_xi = "log1p")),
  list(f = brms::bf(y ~ x, xi ~ 0 + x), fam = brms::ordbeta()))
for (cs in cases) {
  p <- brms::default_prior(cs$f, data = d, family = cs$fam)
  print(as.data.frame(p)[p$class %in% c("xi", "kappa", "Intercept") & p$dpar %in% c("", "xi", "kappa"),
                         c("prior", "class", "coef", "dpar")])
}
cat("DONE\n")
