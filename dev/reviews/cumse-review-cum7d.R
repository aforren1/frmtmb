# Review of lane cumse, F1: which readers give the coefficients of the
# cumulative REML fit of cumse-review-cum7.R (seed 1, tau_raw_1 lost) a
# finite standard error. The reference marginal SE of x7 is 1872.8 and
# of x1 134939.7 (cumse-review-cum7b-lane.txt).
#   Rscript cumse-review-cum7d.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 160), "\n", sep = "")
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
}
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
fit <- quiet(frm(fo, data = d, family = cumulative(), REML = TRUE), "fit")
h <- quiet(hypothesis(fit, c("x1 = 0", "x7 = 0")), "hypothesis")
print(h$hypothesis[, 1:3])
ci <- quiet(confint(fit), "confint")
print(ci[rownames(ci) %in% c("b_x1", "b_x7", "x1", "x7"), , drop = FALSE])
fx <- quiet(fixef(fit), "fixef")
print(fx[c("x1", "x7"), 1:2])
ce <- quiet(conditional_effects(fit, effects = "x1"), "conditional_effects")
cat("conditional_effects se__ range:",
    format(range(ce[[1]]$se__, na.rm = TRUE), digits = 4),
    "NaN", sum(is.nan(ce[[1]]$se__)), "of", nrow(ce[[1]]), "\n")
