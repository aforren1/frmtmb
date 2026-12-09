# Reviewer run for the dstarts MEDIUM "quantile_elf()'s automatic
# quadrature route stops on a rule breakdown instead of falling back".
# Part 1 searches for a natural breakdown on the automatic route. Part 2
# forces one (trace() makes quad_fit()'s Laplace-optimum seed and every
# other seed fail to tape) to show what frm() does with it.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(frmtmb)
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
des <- function(seed, sd_g, n_per = 4, ng = 20) {
  set.seed(seed)
  n <- ng * n_per
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(ng), each = n_per)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(ng, 0, sd_g)[as.integer(d$g)] + stats::rnorm(n)
  d
}
one <- function(d, fam) {
  t0 <- proc.time()[[3]]
  r <- tryCatch(suppressWarnings(suppressMessages(
         frm(y ~ x + (1 | g), family = fam, data = d))),
       error = function(e) e)
  el <- proc.time()[[3]] - t0
  if (inherits(r, "error")) {
    list(out = "ERROR", cls = paste(setdiff(class(r), c("error", "condition", "simpleError", "rlang_error")), collapse = "/"),
         msg = substr(gsub("\n", " ", conditionMessage(r)), 1, 120), el = el)
  } else {
    list(out = if (isTRUE(r$quadrature)) "quad" else "laplace", cls = "", msg = "", el = el)
  }
}
tab <- list()
for (sm in c(0.25, 0.05, 0.01)) for (sd_g in c(0.7, 0)) for (seed in 1:8) {
  d <- des(seed, sd_g)
  o <- one(d, quantile_elf(smoothing = sm))
  tab[[length(tab) + 1]] <- data.frame(smoothing = sm, sd_g = sd_g, seed = seed,
                                       out = o$out, cls = o$cls, sec = round(o$el, 1),
                                       msg = o$msg)
  if (o$out == "ERROR") cat("ERR", sm, sd_g, seed, o$cls, o$msg, "\n")
}
T <- do.call(rbind, tab)
cat("\nPART 1: automatic route outcomes (smoothing x group sd x 8 seeds)\n")
print(table(paste0("s=", T$smoothing, " sd_g=", T$sd_g), T$out))
cat("error classes:\n"); print(table(T$cls[T$out == "ERROR"]))

# PART 2: forced breakdown. RTMB::MakeADFun calls with integrate= inside
# quad_fit() error, so every attempt fails and quad_fit() raises its
# breakdown error.
cat("\nPART 2: forced breakdown\n")
bq <- as.list(body(get("quad_fit", ns)))
at_best <- which(vapply(bq, function(e) identical(deparse(e), "best <- NULL"), TRUE))
cat("tracing quad_fit at step", at_best, "(best <- NULL): every attempt() returns NULL\n")
trace("quad_fit", where = ns, print = FALSE, at = at_best,
      tracer = quote({
        attempt <- function(tpl) NULL
      }))
d <- des(1, 0.7)
r2 <- tryCatch(frm(y ~ x + (1 | g), family = quantile_elf(), data = d),
               error = function(e) e)
cat("frm() default, quantile_elf, forced breakdown ->",
    if (inherits(r2, "error")) paste("ERROR", paste(class(r2), collapse = "/"), "\n  ",
                                     substr(conditionMessage(r2), 1, 300))
    else paste("fit, quadrature =", r2$quadrature), "\n")
untrace("quad_fit", where = ns)
r3 <- tryCatch(suppressWarnings(frm(y ~ x + (1 | g), family = quantile_elf(), data = d,
                                    quadrature = FALSE)), error = function(e) e)
cat("same data, quadrature = FALSE ->", if (inherits(r3, "error")) "ERROR" else
    paste("fit, logLik", format(as.numeric(logLik(r3)), digits = 10)), "\n")
cat("done\n")
