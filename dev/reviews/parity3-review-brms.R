# Review of lane parity3: brms 2.23.0's ranef() and coef() on ten models
# the lane did not run (dev/reviews/parity3-review-data.R). One chain of
# 1000 iterations each, seed 20261124, rstan: the shape and order are the
# point, the values only roughly.
#   Rscript dev/reviews/parity3-review-brms.R > \
#     dev/reviews/parity3-review-brms.txt 2>&1
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
.libPaths("C:/Users/adf44/AppData/Local/R/win-library/4.6")
suppressPackageStartupMessages(library(brms))
options(mc.cores = 1)
cat("brms", as.character(packageVersion("brms")), "\n")
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev/reviews"
source(file.path(here, "parity3-review-data.R"))
dd <- p3r_data()
models <- p3r_models(bf, gaussian, categorical, acat, gr = gr, mm = mm,
                     cs = cs, set_rescor = set_rescor)
out_rds <- file.path(here, "parity3-review-brms.rds")
res <- if (file.exists(out_rds)) readRDS(out_rds) else list()
pri <- list(nl = c(prior(normal(2, 1), nlpar = "A"),
                   prior(normal(0.6, 0.5), nlpar = "k")))
for (nm in names(models)) {
  if (!is.null(res[[nm]])) next
  m <- models[[nm]]
  t0 <- proc.time()[["elapsed"]]
  args <- list(formula = m$f, data = dd, chains = 1, iter = 1000,
               refresh = 0, seed = 20261124, silent = 2, backend = "rstan",
               prior = pri[[nm]])
  if (!is.null(m$fam)) args$family <- m$fam
  fit <- tryCatch(suppressWarnings(do.call(brm, args)),
                  error = function(e) e)
  if (inherits(fit, "error")) {
    cat("\n####", nm, "ERROR", conditionMessage(fit), "\n")
    res[[nm]] <- list(err = conditionMessage(fit))
    saveRDS(res, out_rds)
    next
  }
  re <- tryCatch(ranef(fit), error = function(e) e)
  cf <- tryCatch(coef(fit), error = function(e) e)
  fx <- fixef(fit)
  res[[nm]] <- list(ranef = re, coef = cf, fixef = fx)
  saveRDS(res, out_rds)
  cat("\n####", nm, "secs", round(proc.time()[["elapsed"]] - t0), "\n")
  for (w in c("ranef", "coef")) {
    x <- res[[nm]][[w]]
    if (inherits(x, "error")) {
      cat(w, "ERROR", conditionMessage(x), "\n")
      next
    }
    for (g in names(x)) {
      a <- x[[g]]
      cat(w, " $", g, " [", paste(dim(a), collapse = " x "), "]\n", sep = "")
      cat("  levels:", paste(dimnames(a)[[1]], collapse = " "), "\n")
      cat("  stats:", paste(dimnames(a)[[2]], collapse = " "), "\n")
      cat("  coefs:", paste(dimnames(a)[[3]], collapse = " "), "\n")
    }
  }
}
cat("\ndone\n")
