# Lane slopecenter, fix round 1, F4: where is the 0.389 of the review's
# nested seed 506 (autoscale = FALSE)? The twin's theta mapped into x's
# units against the fit's, block by block, and the objective when each
# block alone is moved to the twin's values (the rest held).
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
ex <- parse("dev/reviews/slopecenter-review-oos.R")
for (e in ex) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        as.character(e[[2]]) %in% c("mk", "forms", "std")) eval(e)
}
d <- mk("nested", 506)
f <- suppressWarnings(suppressMessages(frm(forms$nested, data = d,
  control = frmtmb_control(autoscale = FALSE))))
dz <- std(d, "nested")
z <- frm(forms$nested, data = dz)
m <- mean(d$x)
s <- sd(d$x)
A <- matrix(c(1, 0, -m / s, 1 / s), 2)
th_z <- z$opt$par[names(z$opt$par) == "theta"]
th_f <- f$opt$par[names(f$opt$par) == "theta"]
raw <- function(t) {
  M <- ns$autoscale_theta_root(t, "us", 2L)
  ns$autoscale_root_theta(A %*% M, "us", 2L)
}
cat("fit theta:  ", signif(th_f, 6), "\n")
cat("twin mapped:", signif(c(raw(th_z[1:3]), raw(th_z[4:6])), 6), "\n")
cat("twin theta: ", signif(th_z, 6), "\n")
p <- f$opt$par
it <- which(names(p) == "theta")
f0 <- f$obj$fn(p)
for (bl in list(1:3, 4:6)) {
  q <- p
  q[it[bl]] <- raw(th_z[bl])
  cat("block", paste(bl, collapse = ""), "moved to the twin: gain",
      signif(f0 - f$obj$fn(q), 4), "\n")
}
q <- p
q[it] <- c(raw(th_z[1:3]), raw(th_z[4:6]))
cat("both blocks: gain", signif(f0 - f$obj$fn(q), 4), "\n")
U <- ns$outer_re_basis(f)
for (b in attr(U, "blocks")) cat("block pos", b$pos, "centered:", signif(b$to_c(p[b$pos]), 5), "\n")
g5 <- ns$se_sd_gain_up(f, 5)
cat("se_sd_gain_up(theta 5):", g5, "moved", attr(g5, "moved"), "\n")
g4 <- ns$se_sd_gain_up(f, 4)
cat("se_sd_gain_up(theta 4):", g4, "moved", attr(g4, "moved"), "\n")
cat("scale", ns$se_sd_scale(f, 5), "\n")
