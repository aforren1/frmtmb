# Reviewer of lane gp, 6403 outside the Newton plan: y ~ gp(x) + (1 | g)
# under ML, REML = TRUE and profile = TRUE. Data of dev/gp-reml-draw.R
# (set.seed(9200), 30 rows, 2 sin(x) + N(0, 0.2)) plus a group of 5 levels
# with effects N(0, 0.5) drawn after it. predict(newdata, ndraws = 4000,
# set.seed(1)) at rows 5 and 15 (their own g) and at x 60.
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
set.seed(9200)
n <- 30
d <- data.frame(x = sort(stats::runif(n, 0, 10)))
d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
d$g <- factor(rep(1:5, length.out = n))
u <- rnorm(5, 0, 0.5)
d$y <- d$y + u[d$g]
nd <- data.frame(x = c(d$x[5], d$x[15], 60), g = d$g[c(5, 15, 1)])
q <- function(expr) suppressWarnings(suppressMessages(expr))
routes <- list(ml = list(), reml = list(REML = TRUE),
               profile = list(control = frmtmb_control(profile = TRUE)))
for (rt in names(routes)) {
  f <- q(do.call(frm, c(list(bf(y ~ gp(x) + (1 | g)), data = d, family = gaussian()),
                        routes[[rt]])))
  plan <- ns$gp_field_draw_plan(f, ns$gp_drawn_b(f))
  set.seed(1)
  p <- q(predict(f, newdata = nd, summary = FALSE, ndraws = 4000))
  cat(sprintf("DRAW2 %s ll %.6f sigma %.4f | plan NULL %d newton NULL %d | sd %s\n", rt,
              as.numeric(logLik(f)), exp(f$estimates$betad[1]), is.null(plan),
              is.null(plan$newton), paste(sprintf("%.3f", apply(p, 2, sd)), collapse = " ")))
}
cat("DONE\n")
