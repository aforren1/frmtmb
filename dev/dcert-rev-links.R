# Reviewer (dcert review): the links each T1 family accepts, and which
# families separation_check() covers. Reads the installed rellib-r29 build.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
t1 <- c("gaussian", "poisson", "binomial", "lognormal", "multinomial",
        "cumulative", "bernoulli", "geometric", "exponential", "sratio",
        "cratio", "acat", "categorical")
reg <- frmtmb:::family_registry
cat("registry class:", class(reg), "\n")
for (f in t1) {
  e <- tryCatch(if (is.environment(reg)) get(f, envir = reg) else reg[[f]],
                error = function(e) NULL)
  cat("\n==", f, "\n")
  if (is.null(e)) { cat("  not found in registry\n"); next }
  if (is.function(e)) {
    fm <- formals(e)
    for (a in names(fm)) {
      if (grepl("link", a)) cat("  formal", a, "=", paste(deparse(fm[[a]]), collapse = ""), "\n")
    }
  } else {
    str(e, max.level = 1, give.attr = FALSE)
  }
}
# try the constructors directly with a non log-concave link
try_link <- function(fam, link) {
  r <- tryCatch({ f <- do.call(fam, list(link = link)); paste("accepted:", f$link %||% "?") },
                error = function(e) paste("refused:", conditionMessage(e)))
  cat(sprintf("%-12s link=%-8s %s\n", fam, link, substr(r, 1, 120)))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
for (fam in c("binomial", "bernoulli", "cumulative", "sratio", "cratio", "acat"))
  try_link(fam, "cauchit")
for (fam in c("gaussian")) for (l in c("log", "inverse")) try_link(fam, l)
for (fam in c("poisson")) for (l in c("identity", "sqrt")) try_link(fam, l)
for (fam in c("exponential", "geometric")) try_link(fam, "identity")
