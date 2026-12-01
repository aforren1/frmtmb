# Review of lane parity3: (1) the shape of ranef() and coef() of an exact
# gp() term, base and lane; (2) rr()'s new Est.Error against fitted() on a
# model without an intercept, where the prediction at z = 1, w = 0, x = 0
# is the rr effect of z alone; (3) a fit that lost standard errors
# (the gr(g, by = f) fixture of test-se-tier.R, seed 11): NaN counts and
# warning classes of ranef(), coef() and fitted().
#   P3R_ARM=base|lane Rscript dev/reviews/parity3-review-extra.R
arm <- Sys.getenv("P3R_ARM", "lane")
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-parity3-lib"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb from", dirname(system.file(package = "frmtmb")), "\n")
cap <- function(e) {
  ws <- character()
  v <- withCallingHandlers(tryCatch(e, error = function(c) c),
    warning = function(w) {
      ws <<- c(ws, paste0("[", class(w)[1], "] ",
                          substr(conditionMessage(w), 1, 140)))
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, ws = unique(ws))
}
shp <- function(x) {
  if (inherits(x, "error")) return(paste("ERROR", conditionMessage(x)))
  if (!is.list(x)) return(paste("vector", length(x)))
  paste(vapply(names(x), function(g) {
    a <- unclass(x)[[g]]
    d <- dim(a)
    paste0("$", g, " [", paste(d, collapse = "x"), "] first dimnames: ",
           paste(vapply(dimnames(a), function(v) paste(head(v, 4),
                                                       collapse = ","), ""),
                 collapse = " | "))
  }, ""), collapse = "\n    ")
}
set.seed(31)
n <- 60
dd <- data.frame(x = runif(n, 0, 4), z = rnorm(n))
dd$y <- sin(1.5 * dd$x) + 0.3 * dd$z + rnorm(n, 0, 0.4)
fg <- cap(frm(bf(y ~ z + gp(x)), family = gaussian(), data = dd))$v
cat("\n## gp(x), 60 distinct positions\n")
cat("  ranef:", shp(cap(ranef(fg))$v), "\n")
cat("  coef: ", shp(cap(coef(fg))$v), "\n")
if (arm == "lane") {
  cf <- cap(coef(fg))$v
  a <- unclass(cf)[[1]]
  re <- unclass(ranef(fg))[[1]]
  cat("  coef 'Intercept' Estimate", format(a[1, "Estimate", "Intercept"],
                                            digits = 6),
      " fixef", format(fixef(fg)["Intercept", "Estimate"], digits = 6), "\n")
  k3 <- dimnames(a)[[3]][3]
  cat("  coef coefficient", k3, "Estimate", format(a[1, "Estimate", k3],
                                                  digits = 6),
      " ranef same position", format(re[1, "Estimate", 1], digits = 6), "\n")
}

if (arm == "lane") {
  # (2) rr without an intercept
  set.seed(32)
  n <- 120
  g <- factor(rep(sprintf("g%02d", 1:12), each = 10))
  d2 <- data.frame(x = rnorm(n), z = rnorm(n), w = rnorm(n), g = g)
  l <- rnorm(12)
  d2$y <- 0.5 * d2$x + l[g] * (0.6 * d2$z + 0.3 * d2$w) + rnorm(n, 0, 0.5)
  fr <- cap(frm(bf(y ~ 0 + x + rr(0 + z + w | g, d = 1)),
                family = gaussian(), data = d2))
  for (w in fr$ws) cat("  rr fit warning:", w, "\n")
  re <- unclass(ranef(fr$v))$g
  nd <- data.frame(x = 0, z = 1, w = 0, g = factor(levels(g), levels(g)))
  fv <- fitted(fr$v, newdata = nd, scale = "linear")
  cat("\n## rr(0 + z + w | g, d = 1), no intercept\n")
  cat("  ranef coefs:", dimnames(re)[[3]], "\n")
  cat("  Estimate z vs fitted: max rel", format(max(abs(
    re[, "Estimate", "z"] - fv[, "Estimate"]) / abs(fv[, "Estimate"])),
    digits = 3), "\n")
  cat("  Est.Error z / fitted Est.Error:", paste(format(range(
    re[, "Est.Error", "z"] / fv[, "Est.Error"]), digits = 10),
    collapse = " to "), "\n")
}

# (3) lost standard errors
set.seed(11)
d3 <- data.frame(x = rnorm(160), g = factor(rep(1:16, 10)))
d3$f <- factor(ifelse(as.integer(d3$g) <= 8, "a", "b"))
u <- cbind(rnorm(16, 0, 0.7), rnorm(16, 0, 0.4))
d3$y <- rnorm(160, 1 + 0.5 * d3$x + u[d3$g, 1] + u[d3$g, 2] * d3$x, 1)
f3 <- cap(frm(bf(y ~ x + (1 + x | gr(g, by = f))), family = gaussian(),
              data = d3, start = list(beta = c(mean(d3$y), 0),
                                      betad = log(sd(d3$y)))))$v
cat("\n## lost SE fixture: se_lost", names(frmtmb:::sdr_of(f3)$se_lost), "\n")
if (arm == "lane") {
  r <- cap(ranef(f3))
  cf <- cap(coef(f3))
  cat("  ranef warnings:", r$ws, sep = "\n    ")
  cat("\n  coef warnings:", cf$ws, sep = "\n    ")
  cat("\n  ranef NaN Est.Error by coef:",
      apply(r$v$g[, "Est.Error", ], 2, function(v) sum(is.nan(v))), "of 16\n")
  cat("  coef NaN Est.Error by coef:",
      apply(cf$v$g[, "Est.Error", ], 2, function(v) sum(is.nan(v))),
      "of 16 (", dimnames(cf$v$g)[[3]], ")\n")
  nd <- data.frame(x = 1, g = factor(levels(d3$g), levels(d3$g)),
                   f = d3$f[match(levels(d3$g), d3$g)])
  fv <- cap(fitted(f3, newdata = nd, scale = "linear"))
  cat("  fitted at x = 1 per level, NaN Est.Error:",
      sum(is.nan(fv$v[, "Est.Error"])), "of 16; warnings:", fv$ws, "\n")
} else {
  r <- cap(ranef(f3, condVar = TRUE))
  cat("  base condSD NaN:", sum(is.nan(attr(r$v$g, "condSD"))), " range",
      format(range(attr(r$v$g, "condSD"), na.rm = TRUE), digits = 4), "\n")
}
cat("done\n")
