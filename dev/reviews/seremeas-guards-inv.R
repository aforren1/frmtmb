# Re-review of the seremeas guards: invariance of every SE (outer from
# cov.fixed, coefficients from summary()) over 20 ulp draws, on the
# test-se-axis.R designs (axis_data(), x..x^7) and the earlier review's
# K = 4, x..x^6 design (rv-6).
#   Rscript seremeas-guards-inv.R <base|lane> <K> <grp 0|1> <deg> <seed> <ks>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
K <- as.integer(a[2])
grp <- a[3] == "1"
deg <- as.integer(a[4])
seed <- as.integer(a[5])
ks <- eval(parse(text = a[6]))
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "arm", arm, "K", K, "grp", grp, "deg", deg, "seed", seed, "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
all_se <- NULL
for (k in ks) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(seq_len(30), length.out = 300)))
  u <- stats::rnorm(30, 0, 0.5)[d$g]
  cuts <- switch(as.character(K), "2" = c(-Inf, 0.4, Inf),
                 "3" = c(-Inf, 0, 0.8, Inf),
                 "4" = c(-Inf, -0.5, 0.3, 1.1, Inf))
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(300), cuts,
                     labels = letters[seq_len(K)]), ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  fo <- stats::as.formula(paste("yc ~", paste(paste0("x", 1:deg), collapse = " + "),
                                if (grp) "+ (1 | g)"))
  fit <- q(frm(fo, data = d, family = cumulative(), REML = TRUE))
  sdr <- frmtmb:::sdr_of(fit)
  an <- fit$cache$se_fit_an
  so <- sqrt(diag(sdr$cov.fixed))
  sc <- unname(q(summary(fit))$fixed[paste0("x", 1:deg), "Est.Error"])
  all_se <- rbind(all_se, c(so, sc))
  cat(sprintf("RESULT %s k %d: lost [%s] | remeasured %s rows [%s] | outer se %s | coef se %s\n",
              arm, k, paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              isTRUE(an$remeasured), paste(an$axis_rows, collapse = ","),
              paste(sprintf("%.8g", so), collapse = " "),
              paste(sprintf("%.8g", sc), collapse = " ")))
}
mm <- apply(all_se, 2, function(v) max(v) / min(v))
cat(sprintf("MAXMIN %s K %d grp %d deg %d seed %d: worst %.7f | per column %s\n",
            arm, K, grp, deg, seed, max(mm),
            paste(sprintf("%.6f", mm), collapse = " ")))
cat("DONE\n")
