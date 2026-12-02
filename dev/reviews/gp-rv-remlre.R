# Reviewer of lane gp: the lane's second filed item (REML group effects drawn
# jointly with beta while beta is drawn on its own). y ~ x + (1 | g), 12
# levels, 5 rows each, set.seed(6403); predict(ndraws = 4000, set.seed(1)) at
# rows 1 and 2 (their own g), under ML, REML and
# profile. The ML and profile estimates are the same model's.
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
set.seed(6403)
g <- factor(rep(1:12, each = 5))
x <- rnorm(60)
d <- data.frame(x = x, g = g, y = 1 + 0.5 * x + rnorm(12)[g] + 0.3 * rnorm(60))
nd <- d[1:2, ]
q <- function(expr) suppressWarnings(suppressMessages(expr))
routes <- list(ml = list(), reml = list(REML = TRUE),
               profile = list(control = frmtmb_control(profile = TRUE)))
for (rt in names(routes)) {
  f <- q(do.call(frm, c(list(bf(y ~ x + (1 | g)), data = d, family = gaussian()),
                        routes[[rt]])))
  set.seed(1)
  p <- q(predict(f, newdata = nd, summary = FALSE, ndraws = 4000))
  set.seed(1)
  e <- p
  cat(sprintf("REMLRE %s ll %.6f sigma %.4f sd_g %.4f | predict sd %s | fitted sd %s\n", rt,
              as.numeric(logLik(f)), exp(f$estimates$betad[1]), exp(f$estimates$theta[1]),
              paste(sprintf("%.3f", apply(p, 2, sd)), collapse = " "),
              paste(sprintf("%.3f", apply(e, 2, sd)), collapse = " ")))
}
cat("DONE\n")
