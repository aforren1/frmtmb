# Review of lane cumse: conditional_effects() of the cumulative REML fit of
# cumse-review-cum7d.R against the same fit's fitted(re_formula = NA) at the
# same grid, and against the ML fit of the same model.
#   Rscript cumse-review-cum7e.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
deg <- 7L
set.seed(1)
n <- 300L
ng <- 30L
d <- data.frame(x = stats::runif(n, 1, 2),
                g = factor(rep(seq_len(ng), length.out = n)))
for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
xs <- paste0("x", 1:deg)
u <- stats::rnorm(ng, 0, 0.5)[d$g]
us <- stats::rnorm(ng, 0, 0.5)[d$g]
d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n),
                   c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
               ordered = TRUE)
fo <- stats::as.formula(paste("yc ~", paste(xs, collapse = " + "), "+ (1 | g)"))
for (reml in c(TRUE, FALSE)) {
  fit <- q(frm(fo, data = d, family = cumulative(), REML = reml))
  ce <- q(conditional_effects(fit, effects = "x1"))[[1]]
  cat("REML", reml, "ce columns:", paste(head(names(ce), 12), collapse = " "),
      "\n")
  print(utils::head(ce[, intersect(c("x1", "x2", "effect1__", "cats__",
                                     "estimate__", "se__"), names(ce))], 4))
  print(utils::tail(ce[, intersect(c("x1", "x2", "effect1__", "cats__",
                                     "estimate__", "se__"), names(ce))], 3))
}
