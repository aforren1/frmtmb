# Lane startchk probe 3: the tier every family of family_t1_links reads at
# each of its T1 links and at one other link, on a dry-run fit. Finds a
# family whose link is stored elsewhere than where cert_family_tier()
# looks (a T1 link that reads T2).
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe3.R <lib>
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", as.character(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), " RTMB", as.character(packageVersion("RTMB")),
    "\n")
ns <- asNamespace("frmtmb")
set.seed(3)
n <- 60
d <- data.frame(x = rnorm(n))
d$yc <- rnorm(n)
d$yp <- exp(rnorm(n))
d$yk <- rpois(n, 2)
d$yb <- rbinom(n, 1, 0.5)
d$nt <- 5L
d$ybin <- rbinom(n, 5, 0.4)
d$yo <- factor(sample(1:4, n, TRUE), ordered = TRUE)
d$yf <- factor(sample(c("a", "b", "c"), n, TRUE))
m <- t(rmultinom(n, 5, c(0.3, 0.3, 0.4)))
colnames(m) <- c("a", "b", "c")
d$ym <- m
spec <- list(
  gaussian = list(yc ~ x, c("identity", "log")),
  lognormal = list(yp ~ x, c("identity", "log")),
  poisson = list(yk ~ x, c("log", "sqrt")),
  binomial = list(ybin | trials(nt) ~ x, c("logit", "probit", "cloglog",
                                          "cauchit")),
  bernoulli = list(yb ~ x, c("logit", "probit", "cloglog", "cauchit")),
  exponential = list(yp ~ x, c("log", "identity")),
  geometric = list(yk ~ x, c("log", "sqrt")),
  multinomial = list(ym | trials(nt) ~ x, "logit"),
  categorical = list(yf ~ x, "logit"),
  cumulative = list(yo ~ x, c("logit", "probit", "cloglog", "cauchit")),
  sratio = list(yo ~ x, c("logit", "probit", "cloglog", "cauchit")),
  cratio = list(yo ~ x, c("logit", "probit", "cloglog", "cauchit")),
  acat = list(yo ~ x, c("logit", "probit")),
  hurdle_poisson = list(yk ~ x, c("log", "sqrt")))
# the T1 links of the certificate's documentation (rellib-r31 has no
# family_t1_links; its own table, cert_t1_pairs, held the same pairs)
t1 <- if (exists("family_t1_links", ns)) get("family_t1_links", ns) else list(
  gaussian = "identity", lognormal = "identity", poisson = "log",
  binomial = c("logit", "probit", "cloglog"),
  bernoulli = c("logit", "probit", "cloglog"), exponential = "log",
  geometric = "log", multinomial = "logit", categorical = "logit",
  cumulative = c("logit", "probit", "cloglog"),
  sratio = c("logit", "probit", "cloglog"),
  cratio = c("logit", "probit", "cloglog"), acat = "logit",
  hurdle_poisson = "log")
bad <- 0L
for (nm in names(spec)) {
  for (lk in spec[[nm]][[2]]) {
    fam <- tryCatch(get(nm, ns)(link = lk), error = function(e) e)
    if (inherits(fam, "error")) {
      cat(sprintf("%-15s %-8s constructor error: %s\n", nm, lk,
                  conditionMessage(fam)))
      next
    }
    fit <- tryCatch(suppressWarnings(suppressMessages(
      frm(spec[[nm]][[1]], data = d, family = fam, dry_run = "objective"))),
      error = function(e) e)
    if (inherits(fit, "error")) {
      cat(sprintf("%-15s %-8s fit error: %s\n", nm, lk,
                  substr(conditionMessage(fit), 1, 120)))
      next
    }
    tier <- ns$cert_tier(fit)
    want <- if (lk %in% t1[[nm]]) "T1" else "T2"
    ok <- identical(tier, want)
    if (!ok) bad <- bad + 1L
    cat(sprintf("%-15s %-8s tier %s want %s %s\n", nm, lk, tier, want,
                if (ok) "ok" else "MISMATCH"))
  }
}
cat("STARTCHK PROBE3 DONE mismatches", bad, "\n")
