# Lane cumse: where the lost group sd of item 4915 enters fitted()'s
# Est.Error. The fit of dev/sparsese-cumlost.R (30 groups of 10 rows,
# degree-5 raw polynomial, cumulative, REML) at a seed; prints what
# get_joint_cov(), fit_draw_space() and fd_joint_root() hand fitted().
#   Rscript dev/cumse-probe.R <base|lane> <seed> [limit]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seed <- as.integer(a[2])
if (length(a) >= 3L) options(frmtmb.joint_root_max = as.numeric(a[3]))
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib", dirname(find.package("frmtmb")), "seed", seed, "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(seed)
ng <- 30L
n <- 300L
d <- data.frame(x = stats::runif(n, 1, 2),
                g = factor(rep(seq_len(ng), length.out = n)),
                f = factor(rep(c("a", "b"), length.out = n)))
for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
d$u <- stats::rnorm(ng, 0, 0.5)[d$g]
d$e <- stats::rnorm(n, 0, 0.3)
d$z <- stats::rlogis(n)
eta <- sin(3 * d$x) + d$u + 0.3 * (d$f == "b")
d$yc <- factor(cut(0.8 * eta + d$z, c(-Inf, 0, 0.8, Inf),
                   labels = c("lo", "mid", "hi")), ordered = TRUE)
fit <- q(frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d,
             family = cumulative(), REML = TRUE))
cat("opt$par:", format(fit$opt$par, digits = 6), "\n")
sdr <- q(frmtmb:::sdr_of(fit))
cat("lost:", paste(names(sdr$se_lost), sdr$se_lost), "\n")
cat("cov_fixed_prop:\n"); print(sdr$cov_fixed_prop)
cat("cov_fixed_root null:", is.null(sdr$cov_fixed_root), "\n")
cat("se_null:\n"); print(sdr$se_null)
Qw <- sdr$joint_precision_white
cat("joint_precision_white null:", is.null(Qw), "\n")
if (!is.null(Qw)) {
  rn <- rownames(Qw)
  dq <- Matrix::diag(Qw)
  cat("white diag range by name:\n")
  print(tapply(dq, rn, range))
  cat("any nonfinite in Qw:", any(!is.finite(as.matrix(Qw))), "\n")
}
cat("joint_root null:", is.null(sdr$joint_root), "\n")
jc <- q(frmtmb:::get_joint_cov(fit))
cat("jc class V:", class(jc$V)[1], " root null:", is.null(jc$root),
    " Vrest null:", is.null(jc$Vrest), " lost_pos:", jc$lost_pos, "\n")
V <- as.matrix(jc$V)
cat("jc V diag by name (range):\n")
print(tapply(diag(V), jc$names, range))
r <- fit$obj$env$random
f <- setdiff(seq_len(nrow(V)), r)
wi <- q(frmtmb:::joint_cov_white_inner(fit, sdr, r, f))
cat("joint_cov_white_inner null:", is.null(wi), " names:", names(wi), "\n")
ds <- q(frmtmb:::fit_draw_space(fit))
cat("draw space names:", ds$map$names, "\n")
cat("draw space V null:", is.null(ds$V), " root null:", is.null(ds$root),
    " jc null:", is.null(ds$jc), "\n")
if (!is.null(ds$V)) print(signif(diag(ds$V), 4))
fi <- q(fitted(fit))
cat("fitted max Est.Error:", format(max(fi[, "Est.Error", ]), digits = 5),
    " above 0.5:", sum(fi[, "Est.Error", ] > 0.5), "of",
    length(fi[, "Est.Error", ]), "\n")
