# Reviewer of lane parity4: which parameter of the one-position gp level
# runs to -Inf at the false convergence
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
set.seed(1)
d <- data.frame(x = c(runif(30, 0, 10), 5, 5, 5),
                g = factor(c(rep(c("a", "b"), 15), "c", "c", "c")))
d$y <- sin(d$x) + 0.05 * rnorm(nrow(d))
f <- suppressWarnings(frm(bf(y ~ g + gp(x, by = g, scale = FALSE)), data = d))
s <- suppressWarnings(summary(f))
print(s$gp %||% s$random %||% names(s))
print(suppressWarnings(VarCorr(f)))
cat("theta:", f$estimates$theta, "\n")
ob <- frm(bf(y ~ g + gp(x, by = g, scale = FALSE)), data = d, dry_run = "objective")$obj
cat("objective start theta:", ob$par[names(ob$par) == "theta"], "\n")
cat("fn at start:", ob$fn(ob$par), "\n")
p2 <- ob$par; p2[names(p2) == "theta"][6] <- 0
cat("fn with theta6 = 0:", ob$fn(p2), " grad finite:", all(is.finite(ob$gr(p2))), "\n")
cat("fit iterations:", f$opt$iterations, "evaluations:", f$opt$evaluations, "\n")
