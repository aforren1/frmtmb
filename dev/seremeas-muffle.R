# Lane seremeas (from dev/reviews/cumse-rr-muffle.R at c5198119): the
# cumulative REML fit of x..x^7 with (1 | g), seed 1, where the check
# measures the first threshold again and nothing is lost. Prints what
# diagnose() says of the Hessian (item 5722), then, with
# joint_cov_repair() mocked to return NULL as where its inner block does
# not invert (items 5712 and 5609), what summary(), vcov(), fitted() and
# predict() give and say.
#   Rscript dev/seremeas-muffle.R <base|lane> <seed>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seed <- as.integer(a[2])
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
suppressMessages(library(testthat))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "arm", arm, "seed", seed, "\n")
deg <- 7L
set.seed(seed)
n <- 300L; ng <- 30L
d <- data.frame(x = stats::runif(n, 1, 2),
                g = factor(rep(seq_len(ng), length.out = n)))
u <- stats::rnorm(ng, 0, 0.5)[d$g]
us <- stats::rnorm(ng, 0, 0.5)[d$g]
d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n),
                   c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
               ordered = TRUE)
for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
fo <- stats::as.formula(paste("yc ~", paste(paste0("x", 1:deg),
                                            collapse = " + "), "+ (1 | g)"))
show <- function(tag, expr) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 220), "\n", sep = "")
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
}
fit_once <- function() {
  show("frm", frm(fo, data = d, family = cumulative(), REML = TRUE))
}
fit <- fit_once()
s <- frmtmb:::sdr_of(fit)
cat("lost:", length(s$se_lost), " cov_fixed_prop:", !is.null(s$cov_fixed_prop),
    " sdreport pdHess:", s$pdHess, "\n")
dg <- utils::capture.output(dd <- show("diagnose", diagnose(fit)))
cat(paste0("  | ", grep("positive definite|measured again|Non-finite", dg,
                        value = TRUE)), sep = "\n")
cat("  diagnose()$pdHess:", dd$pdHess, "\n")
sm <- show("summary", summary(fit))
cat("summary Est.Error NaN:", sum(is.na(sm$fixed[, "Est.Error"])), "of",
    nrow(sm$fixed), "\n")

cat("== joint_cov_repair() mocked to return NULL\n")
fit2 <- fit_once()
local_mocked_bindings(joint_cov_repair = function(...) NULL,
                      .package = "frmtmb")
sm2 <- show("summary", summary(fit2))
cat("summary Est.Error NaN:", sum(is.na(sm2$fixed[, "Est.Error"])), "of",
    nrow(sm2$fixed), " values:",
    format(sm2$fixed[, "Est.Error"], digits = 4), "\n")
vb <- show("vcov", vcov(fit2))
cat("vcov sqrt diag:", format(sqrt(diag(vb)), digits = 4), "\n")
fi <- show("fitted", fitted(fit2))
se <- fi[, "Est.Error", ]
cat("fitted Est.Error NaN:", sum(is.na(se)), "of", length(se), "\n")
set.seed(9)
pr <- show("predict", predict(fit2, newdata = d[1:6, ], ndraws = 200))
cat("predict dims", dim(pr), "\n")
