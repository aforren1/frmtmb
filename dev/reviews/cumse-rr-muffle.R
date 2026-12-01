# Re-review of lane cumse, fix round 2: what the muffled "NaNs produced" in
# par_est_se() hides. On the F1 design (seed 1, the axis rule measures the
# threshold, nothing lost, cov_fixed_prop set): which entries of
# as.list(sdreport, "Std. Error") are NaN and where any of them is shown
# (summary(), fixef(), ranef(), diagnose()).
#   Rscript cumse-rr-muffle.R <seed>
seed <- as.integer(commandArgs(trailingOnly = TRUE)[1])
.libPaths(c("C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "seed", seed, "\n")
deg <- 7L
set.seed(seed)
n <- 300L; ng <- 30L
d <- data.frame(x = stats::runif(n, 1, 2), g = factor(rep(seq_len(ng), length.out = n)))
u <- stats::rnorm(ng, 0, 0.5)[d$g]
us <- stats::rnorm(ng, 0, 0.5)[d$g]
d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n),
                   c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")), ordered = TRUE)
for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
fo <- stats::as.formula(paste("yc ~", paste(paste0("x", 1:deg), collapse = " + "), "+ (1 | g)"))
ws <- character(0)
fit <- withCallingHandlers(frm(fo, data = d, family = cumulative(), REML = TRUE),
  warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
s <- frmtmb:::sdr_of(fit)
cat("fit warnings:", length(ws), " lost:", length(s$se_lost),
    " cov_fixed_prop:", !is.null(s$cov_fixed_prop), "\n")
raw <- withCallingHandlers(as.list(s, what = "Std. Error"), warning = function(w) {
  cat("  as.list W:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") })
for (nm in names(raw)) cat(sprintf("  %-8s n %4d NaN %d\n", nm, length(raw[[nm]]),
                                   sum(is.nan(raw[[nm]]))))
show <- function(expr, tag) withCallingHandlers(expr, warning = function(w) {
  cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 150), "\n", sep = "")
  invokeRestart("muffleWarning") })
sm <- show(summary(fit), "summary")
cat("summary fixed Est.Error NaN:", sum(is.na(sm$fixed[, "Est.Error"])),
    " random NaN:", sum(is.na(unlist(lapply(sm$random, function(x) x[, "Est.Error"])))), "\n")
re <- show(ranef(fit), "ranef")
rg <- re[[1]]
ee <- if (length(dim(rg)) == 3L) rg[, "Est.Error", ] else
  if (is.data.frame(rg) || is.matrix(rg)) rg[, grep("Error", colnames(rg))] else unlist(rg)
cat("ranef class:", class(rg), " Est.Error NaN:", sum(is.na(ee)), "of", length(ee), "\n")
dg <- show(diagnose(fit), "diagnose")
cat("diagnose ran:", !is.null(dg), "\n")
