# Lane ordbeta, probe 10: where 1 - mu rounds to 0 in mu itself, and
# where the exact 1 - mu (from eta) underflows the doubles, for the
# probit and cloglog links. Output: dev/ordbeta-out/probe10.txt
f <- function(g, lo, hi) uniroot(g, c(lo, hi), tol = 1e-12)$root
cat(sprintf("probit: mu = pnorm(eta) is 1 from eta %.4f\n",
            f(function(e) (pnorm(e) < 1) - 0.5, 5, 12)))
cat(sprintf("probit: pnorm(-eta) is 0 from eta %.4f\n",
            f(function(e) (pnorm(-e) > 0) - 0.5, 30, 45)))
cat(sprintf("cloglog: mu = 1 - exp(-exp(eta)) is 1 from eta %.4f\n",
            f(function(e) ((-expm1(-exp(e))) < 1) - 0.5, 2, 5)))
cat(sprintf("cloglog: exp(-exp(eta)) is 0 from eta %.4f\n",
            f(function(e) (exp(-exp(e)) > 0) - 0.5, 5, 8)))
cat("DONE\n")
