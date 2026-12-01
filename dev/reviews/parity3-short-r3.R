# Short check of lane parity3, fix round 1, R3: on a fit whose objective
# integrates the random effects out, which coef() columns are NaN. A
# column should be NaN exactly when the group's modes enter it, and the
# others should carry fixef()'s Est.Error.
#   Rscript dev/reviews/parity3-short-r3.R > dev/reviews/parity3-short-r3.txt 2>&1
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cap <- function(e) {
  ws <- character()
  v <- withCallingHandlers(tryCatch(e, error = function(c) c),
    warning = function(w) {
      ws <<- c(ws, class(w)[1])
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, ws = unique(ws))
}
set.seed(5)
n <- 300
g <- factor(rep(sprintf("g%02d", 1:30), each = 10))
f <- factor(ifelse(as.integer(g) %% 2 == 0, "e", "o"))
x <- rnorm(n)
z <- rnorm(n)
m <- sample(1:4, n, TRUE)
u <- rnorm(30, 0, 0.6)[g]
s <- rnorm(30, 0, 0.4)[g]
d <- data.frame(g, f, x, z, m = factor(m, ordered = TRUE),
                y = 1 + 0.5 * x + 0.3 * z + u + rnorm(n),
                ys = 1 + (0.5 + s) * x + 0.3 * z + rnorm(n))
lat <- 0.8 * x + u + rlogis(n)
d$ord <- factor(cut(lat, c(-Inf, -1, 0.5, 2, Inf), labels = FALSE),
                ordered = TRUE)
d$cnt <- rpois(n, exp(0.3 + 0.3 * x + u))
cases <- list(
  intercept = list(bf(y ~ x + z + (1 | g)), gaussian()),
  slope_only = list(bf(ys ~ x + z + (0 + x | g)), gaussian()),
  gr_by = list(bf(y ~ x + z + (1 | gr(g, by = f))), gaussian()),
  mo = list(bf(y ~ mo(m) + x + (1 | g)), gaussian()),
  cs_acat = list(bf(ord ~ cs(x) + z + (1 | g)), acat()),
  cumulative = list(bf(ord ~ x + (1 | g)), cumulative()),
  poisson = list(bf(cnt ~ x + (1 | g)), poisson())
)
for (how in c("quadrature", "importance")) {
  cat("\n##", how, "\n")
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    fit <- cap(if (how == "quadrature") {
      frm(cs[[1]], family = cs[[2]], data = d, quadrature = TRUE)
    } else {
      frm(cs[[1]], family = cs[[2]], data = d, importance = 200L)
    })$v
    if (inherits(fit, "error")) {
      cat(sprintf("  %-11s FIT ERROR %s\n", nm,
                  substr(conditionMessage(fit), 1, 100)))
      next
    }
    cf <- cap(coef(fit))
    if (inherits(cf$v, "error")) {
      cat(sprintf("  %-11s coef ERROR %s\n", nm, conditionMessage(cf$v)))
      next
    }
    fx <- fixef(fit)
    for (gname in names(cf$v)) {
      a <- cf$v[[gname]]
      cn <- dimnames(a)[[3]]
      nan <- apply(a[, "Est.Error", , drop = FALSE], 3,
                   function(v) all(is.nan(v)))
      matches <- vapply(cn, function(k) {
        if (nan[[k]]) return("NaN")
        if (!k %in% rownames(fx)) return("not in fixef")
        r <- unique(a[, "Est.Error", k]) / fx[k, "Est.Error"]
        if (length(r) == 1 && isTRUE(all.equal(r, 1))) "= fixef SE" else
          paste("other", format(r[1], digits = 4))
      }, "")
      cat(sprintf("  %-11s $%-3s %s   [warn: %s]\n", nm, gname,
                  paste(paste0(cn, ": ", matches), collapse = "; "),
                  paste(cf$ws, collapse = ",")))
    }
  }
}
cat("done\n")
