# Review of lane misc: smooth_newdata_levels() edge cases, lane vs base.
# Usage: Rscript misc-rv-smooth.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "brms", as.character(packageVersion("brms")),
    "mgcv", as.character(packageVersion("mgcv")), "\n")
show <- function(lab, expr) {
  ws <- character()
  r <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) paste("ERROR:", substr(conditionMessage(e), 1, 200)))
  cat(lab, ":", if (is.numeric(r)) format(r, digits = 7) else
    if (is.character(r)) r else paste0("<", class(r)[1], ">"), "\n")
  for (m in ws) cat("    WARN:", substr(m, 1, 160), "\n")
  invisible(r)
}
est <- function(fit, nd) fitted(fit, newdata = nd)[, "Estimate"]

set.seed(5)
n <- 200
d <- data.frame(x = runif(n), z = runif(n),
                f = factor(sample(c("a", "b"), n, TRUE)))
d$y <- ifelse(d$f == "a", sin(2 * pi * d$x), cos(2 * pi * d$x)) +
  0.5 * d$z + rnorm(n, 0, 0.3)

cat("\n== 1. fit factor with an unused level c (levels a, b, c; no row c)\n")
du <- d
du$f <- factor(as.character(d$f), levels = c("a", "b", "c"))
fu <- show("fit s(x, by = f), unused level", frm(bf(y ~ s(x, by = f)), data = du))
if (inherits(fu, "frmtmb_fit")) {
  show("levels of frame f", levels(fu$frame[["data_frame"]][["f"]]))
  show("newdata f = a, b, c (factor)",
       est(fu, data.frame(x = 0.2, f = factor(c("a", "b", "c")))))
  show("newdata f = c only", est(fu, data.frame(x = 0.2, f = "c")))
}

cat("\n== 2. ordered factor by\n")
do <- d
do$f <- factor(as.character(d$f), levels = c("a", "b"), ordered = TRUE)
fo <- show("fit y ~ f + s(x, by = f), ordered", frm(bf(y ~ f + s(x, by = f)), data = do))
if (inherits(fo, "frmtmb_fit")) {
  show("fitted same rows", max(abs(est(fo, do[1:5, ]) - fitted(fo)[1:5, "Estimate"])))
  show("newdata ordered", est(fo, data.frame(x = 0.2, f = factor(c("a", "b"), levels = c("a", "b"), ordered = TRUE))))
  show("newdata unordered factor", est(fo, data.frame(x = 0.2, f = factor(c("a", "b")))))
  show("newdata character", est(fo, data.frame(x = 0.2, f = c("a", "b"))))
}

cat("\n== 3. NA in newdata factor\n")
fb <- frm(bf(y ~ s(x, by = f)), data = d)
show("newdata f = a, NA", est(fb, data.frame(x = 0.2, f = factor(c("a", NA), levels = c("a", "b")))))
show("newdata f = a, NA (character)", est(fb, data.frame(x = 0.2, f = c("a", NA))))
show("newdata f = b subset levels", est(fb, data.frame(x = 0.2, f = factor("b"))))
show("newdata f levels reversed", est(fb, data.frame(x = 0.2, f = factor(c("a", "b"), levels = c("b", "a")))))

cat("\n== 4. numeric by\n")
fn <- frm(bf(y ~ s(x, by = z)), data = d)
show("numeric by newdata", est(fn, data.frame(x = c(0.2, 0.4), z = c(0.5, 1))))

cat("\n== 5. two smooths sharing f\n")
f2 <- frm(bf(y ~ f + s(x, by = f) + s(z, by = f)), data = d)
show("shared f, character", est(f2, data.frame(x = 0.2, z = 0.3, f = c("a", "b"))))
show("shared f, factor", est(f2, data.frame(x = 0.2, z = 0.3, f = factor(c("a", "b")))))
show("shared f, new level", est(f2, data.frame(x = 0.2, z = 0.3, f = c("a", "c"))))

cat("\n== 6. s(f, bs = 're') and s(x, f, bs = 'fs')\n")
set.seed(7)
dg <- data.frame(x = runif(300), g = factor(sample(letters[1:6], 300, TRUE)))
dg$y <- sin(2 * pi * dg$x) + c(-1, -0.5, 0, 0.3, 0.6, 1)[as.integer(dg$g)] + rnorm(300, 0, 0.3)
fre <- show("fit s(g, bs = re)", frm(bf(y ~ s(x) + s(g, bs = "re")), data = dg))
if (inherits(fre, "frmtmb_fit")) {
  show("re: character newdata", est(fre, data.frame(x = 0.2, g = c("a", "b"))))
  show("re: new level, default", est(fre, data.frame(x = 0.2, g = c("a", "zz"))))
  show("re: new level, allow_new_levels", fitted(fre, newdata = data.frame(x = 0.2, g = c("a", "zz")), allow_new_levels = TRUE)[, "Estimate"])
}
ffs <- show("fit s(x, g, bs = fs)", frm(bf(y ~ s(x, g, bs = "fs", k = 5)), data = dg))
if (inherits(ffs, "frmtmb_fit")) {
  show("fs: character newdata", est(ffs, data.frame(x = 0.2, g = c("a", "b"))))
  show("fs: new level, allow_new_levels", fitted(ffs, newdata = data.frame(x = 0.2, g = c("a", "zz")), allow_new_levels = TRUE)[, "Estimate"])
}

cat("\n== 7. te/ti with a factor margin (re)\n")
fte <- show("fit te(x, g, bs = c(tp, re))", frm(bf(y ~ te(x, g, bs = c("tp", "re"), k = c(5, 6))), data = dg))
if (inherits(fte, "frmtmb_fit")) {
  show("te: factor newdata", est(fte, data.frame(x = 0.2, g = factor(c("a", "b"), levels = letters[1:6]))))
  show("te: character newdata", est(fte, data.frame(x = 0.2, g = c("a", "b"))))
  show("te: new level", est(fte, data.frame(x = 0.2, g = c("a", "zz"))))
}

cat("\n== 8. character in the fit data\n")
dc <- d
dc$f <- as.character(d$f)
fc <- show("fit s(x, by = f) with character f", frm(bf(y ~ s(x, by = f)), data = dc))
if (inherits(fc, "frmtmb_fit")) {
  show("class of frame f", class(fc$frame[["data_frame"]][["f"]]))
  show("character newdata", est(fc, data.frame(x = 0.2, f = c("a", "b"))))
  show("factor newdata", est(fc, data.frame(x = 0.2, f = factor(c("a", "b")))))
  show("character newdata, new level", est(fc, data.frame(x = 0.2, f = c("a", "c"))))
  show("factor newdata, new level", est(fc, data.frame(x = 0.2, f = factor(c("a", "c")))))
}

cat("\n== 9. mrf with a region in levels but no data\n")
nb <- list(r1 = c(2L), r2 = c(1L, 3L), r3 = c(2L, 4L), r4 = c(3L, 5L), r5 = c(4L))
set.seed(11)
reg <- factor(sample(paste0("r", 1:4), 150, TRUE), levels = paste0("r", 1:5))
dm <- data.frame(reg = reg, y = c(0.1, 0.5, 0.2, -0.3)[as.integer(reg)] + rnorm(150, 0, 0.2))
fm <- show("fit s(reg, bs = mrf, xt = nb) with r5 unobserved",
           frm(bf(y ~ s(reg, bs = "mrf", xt = list(nb = nb))), data = dm))
if (inherits(fm, "frmtmb_fit")) {
  show("levels of frame reg", levels(fm$frame[["data_frame"]][["reg"]]))
  show("predict r4, r5 (factor)", est(fm, data.frame(reg = factor(c("r4", "r5"), levels = paste0("r", 1:5)))))
  show("predict r4, r5 (character)", est(fm, data.frame(reg = c("r4", "r5"))))
}

cat("\n== 10. by-factor fit factor has level that mgcv drops? interaction with f in parametric\n")
fbp <- frm(bf(y ~ f + s(x, by = f)), data = d)
show("parametric+by, character", est(fbp, data.frame(x = 0.2, f = c("a", "b"))))
show("parametric+by, new level", est(fbp, data.frame(x = 0.2, f = c("a", "c"))))
show("parametric+by, new level allow_new_levels", fitted(fbp, newdata = data.frame(x = 0.2, f = c("a", "c")), allow_new_levels = TRUE)[, "Estimate"])

cat("\n== 11. predict() with draws and newdata (by-factor)\n")
set.seed(1)
show("predict() char newdata", colMeans(t(predict(fb, newdata = data.frame(x = 0.2, f = c("a", "b")), summary = FALSE)))[1:2])
cat("DONE\n")
sink()
