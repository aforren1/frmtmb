# Lane parity3: the exact shape of brms 2.23.0's ranef() and coef() on
# sampled fits, read rather than recalled (item 7103). Each model is
# sampled with 2 chains of 2000 iterations, seed 20261122, rstan. The
# summaries are saved to dev/parity3-out/brms-ranef.rds for the side by
# side comparison (dev/parity3-ranef-cmp.R), which runs in a process
# without brms.
#   Rscript dev/parity3-brms-ranef.R > dev/parity3-out/brms-ranef.txt 2>&1
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
.libPaths("C:/Users/adf44/AppData/Local/R/win-library/4.6")
suppressPackageStartupMessages(library(brms))
options(mc.cores = 1)
cat("brms", as.character(packageVersion("brms")), "\n")
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev"
source(file.path(here, "parity3-data.R"))
dd <- parity3_data()
data("sleepstudy", package = "lme4", envir = environment())

ctl <- list(chains = 2, iter = 2000, refresh = 0, seed = 20261122,
            silent = 2, backend = "rstan")
run <- function(f, fam, data) {
  do.call(brm, c(list(formula = f, family = fam, data = data), ctl))
}
safe <- function(e) {
  tryCatch(suppressWarnings(e), error = function(c) {
    structure(list(msg = conditionMessage(c)), class = "probeErr")
  })
}
show <- function(label, x) {
  cat("\n==", label, "\n")
  if (inherits(x, "probeErr")) {
    cat("ERROR:", x$msg, "\n")
    return(invisible())
  }
  cat("class:", class(x), " names:", names(x), "\n")
  for (g in names(x)) {
    a <- x[[g]]
    cat(" $", g, " class ", paste(class(a), collapse = "/"), " dim ",
        paste(dim(a), collapse = " x "), "\n", sep = "")
    dn <- dimnames(a)
    for (k in seq_along(dn)) {
      v <- dn[[k]]
      cat("   dimnames[[", k, "]]: ",
          if (is.null(v)) "NULL" else paste(head(v, 6), collapse = " "),
          if (length(v) > 6) " ...", "\n", sep = "")
    }
    at <- setdiff(names(attributes(a)), c("dim", "dimnames"))
    if (length(at)) cat("   other attributes:", at, "\n")
  }
}

models <- list(
  sleep = list(f = bf(Reaction ~ Days + (Days | Subject)),
               fam = gaussian(), data = sleepstudy),
  dist = list(f = bf(y ~ x + (1 | g), sigma ~ z + (1 | g)),
              fam = gaussian(), data = dd),
  ord = list(f = bf(ord ~ x + (1 | g)), fam = cumulative(), data = dd),
  inter = list(f = bf(y ~ x + (1 | g:h)), fam = gaussian(), data = dd),
  nore = list(f = bf(y ~ x), fam = gaussian(), data = dd)
)
res <- list()
for (nm in names(models)) {
  m <- models[[nm]]
  t0 <- proc.time()[[3]]
  fit <- suppressWarnings(suppressMessages(run(m$f, m$fam, m$data)))
  cat("\n#### model", nm, "fitted in", round(proc.time()[[3]] - t0), "s\n")
  r <- list(
    ranef = safe(ranef(fit)),
    coef = safe(coef(fit)),
    ranef_nosum = safe(ranef(fit, summary = FALSE)),
    coef_nosum = safe(coef(fit, summary = FALSE)),
    ranef_robust = safe(ranef(fit, robust = TRUE)),
    ranef_probs = safe(ranef(fit, probs = c(0.1, 0.5, 0.9))),
    coef_probs = safe(coef(fit, probs = 0.9)),
    ranef_pars = safe(ranef(fit, pars = "Intercept")),
    ranef_groups = safe(ranef(fit, groups = "nonesuch")),
    fixef = safe(fixef(fit))
  )
  for (k in names(r)) {
    if (k == "fixef") next
    show(paste(nm, k), r[[k]])
  }
  if (!inherits(r$ranef, "probeErr")) {
    cat("\nfirst rows of ranef()[[1]]:\n")
    print(head(r$ranef[[1]][, , 1], 3))
    cat("first rows of coef()[[1]]:\n")
    print(head(r$coef[[1]][, , 1], 3))
  }
  # the posterior SD of a coefficient sum against the two SDs: is coef's
  # Est.Error the SD of the summed draws (it should be)
  if (nm == "sleep") {
    cs <- coef(fit, summary = FALSE)$Subject[, 1, "Intercept"]
    cat("coef Est.Error of level 1 Intercept:",
        r$coef$Subject[1, "Est.Error", "Intercept"], " sd of sum draws:",
        sd(cs), "\n")
  }
  res[[nm]] <- r[c("ranef", "coef", "ranef_robust", "ranef_probs",
                   "coef_probs", "ranef_pars", "ranef_groups", "fixef")]
}
dir.create(file.path(here, "parity3-out"), showWarnings = FALSE)
saveRDS(res, file.path(here, "parity3-out", "brms-ranef.rds"))
cat("\nsaved\n")
