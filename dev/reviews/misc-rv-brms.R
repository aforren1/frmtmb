# Review of lane misc: what brms 2.24.0 does on the edge cases (no compile).
# Also frmtmb (lane build) on fixed mixing proportions, with and without refcat.
# Usage: Rscript misc-rv-brms.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(brms))
sink(out)
cat("brms", as.character(packageVersion("brms")), dirname(find.package("brms")), "\n")
show <- function(lab, expr) {
  ws <- character()
  r <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) paste("ERROR:", substr(conditionMessage(e), 1, 300)))
  cat(lab, ":", if (is.numeric(r)) format(r, digits = 7) else
    if (is.character(r)) r else paste0("<", class(r)[1], ">"), "\n")
  for (m in ws) cat("    WARN:", substr(m, 1, 200), "\n")
  invisible(r)
}
set.seed(1450)
n <- 100
d <- data.frame(x = rnorm(n), z = rnorm(n), y = rnorm(n))
mixna <- brms::mixture(gaussian, gaussian, refcat = NA)
show("no theta formula, refcat NA: stancode builds",
     nchar(paste(brms::stancode(bf(y ~ 1), family = mixna, data = d), collapse = "")))
show("fixed thetas, refcat NA", nchar(paste(brms::stancode(bf(y ~ 1, theta1 = 0.3, theta2 = 0.7), family = mixna, data = d), collapse = "")))
show("fixed thetas, default", nchar(paste(brms::stancode(bf(y ~ 1, theta1 = 0.3, theta2 = 0.7), family = brms::mixture(gaussian, gaussian), data = d), collapse = "")))
show("refcat = TRUE", class(brms::mixture(gaussian, gaussian, refcat = TRUE)))
show("theta1 = 0.3, theta2 ~ x, refcat NA", brms::stancode(bf(y ~ 1, theta1 = 0.3, theta2 ~ x), family = mixna, data = d))
gp <- brms::default_prior(bf(y ~ 1, theta1 ~ x, theta2 ~ z), family = mixna, data = d)
print(as.data.frame(gp)[, c("prior", "class", "coef", "dpar")])
sd1 <- brms::standata(bf(y ~ 1, theta1 ~ x, theta2 ~ z), family = mixna, data = d)
cat("standata names with theta:", grep("theta", names(sd1), value = TRUE), "\n")

cat("\n== mrf with a region in levels and no data\n")
nb <- list(r1 = c(2L), r2 = c(1L, 3L), r3 = c(2L, 4L), r4 = c(3L, 5L), r5 = c(4L))
set.seed(11)
reg <- factor(sample(paste0("r", 1:4), 150, TRUE), levels = paste0("r", 1:5))
dm <- data.frame(reg = reg, y = rnorm(150))
show("brms standata mrf r5 unobserved", dim(brms::standata(bf(y ~ s(reg, bs = "mrf", xt = list(nb = nb))), data = dm)$Zs_1_1))
show("mgcv gam mrf r5 unobserved", length(coef(mgcv::gam(y ~ s(reg, bs = "mrf", xt = list(nb = nb)), data = dm))))

cat("\n== s(g, bs = 're') character newdata in brms\n")
set.seed(7)
dg <- data.frame(x = runif(60), g = factor(sample(letters[1:6], 60, TRUE)), y = rnorm(60))
fe <- brms::brm(bf(y ~ s(g, bs = "re")), data = dg, empty = TRUE)
show("standata newdata character g", dim(brms::standata(fe, newdata = data.frame(x = 0.2, y = 0, g = c("a", "b")))$Zs_1_1))
fe2 <- brms::brm(bf(y ~ s(x, by = g)), data = dg, empty = TRUE)
show("by-factor: unused extra level in newdata", length(brms::standata(fe2, newdata = data.frame(x = 0.2, y = 0, g = factor(c("a", "b"), levels = c(letters[1:6], "zz"))))))
cat("DONE\n")
sink()
