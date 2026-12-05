# Lane ppout, fix round 1: hurdle_cumulative's outputs against brms
# 2.24.0's posterior_predict.brmsprep() at frmtmb's per-draw parameters
# (thresholds from the natural draws, mu and hu from eval_dpars()).
# Worktree sources through pkgload::load_all(). Data seed 20261203,
# chain seed 7, PIT seed 11.
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
WT <- "C:/Users/adf44/source/r/frmtmb-wt-ppout"
suppressMessages({
  pkgload::load_all(WT, quiet = TRUE)
  pkgload::load_all(file.path(WT, "extensions/frmtmb.sample"), quiet = TRUE)
})
cat("lib: brms", as.character(packageVersion("brms")), "\n")
set.seed(20261203)
n <- 60
d <- data.frame(x = rnorm(n))
yo <- as.integer(cut(d$x + rlogis(n), c(-Inf, -1, 0.5, Inf)))
d$y <- ifelse(runif(n) < 0.3, 0L, yo)
fit <- suppressWarnings(frm(bf(y ~ x), family = hurdle_cumulative(),
                            data = d))
ds <- suppressWarnings(suppressMessages(
  frm_sample(fit, chains = 1, iter = 46, warmup = 40, refresh = 0,
             seed = 7)))
S <- nrow(ds$draws)
idx <- draws_index(ds)
dps <- lapply(seq_len(S), function(k) {
  eval_dpars(draws_fit_at(ds, k, idx))[[1L]]
})
mat <- function(nm) t(vapply(dps, function(dp) rep_len(as.numeric(dp[[nm]]), n),
                             numeric(n)))
th <- ds$draws[, grep("^b_Intercept\\[", colnames(ds$draws)), drop = FALSE]
cat("dpars:", names(dps[[1L]]), "| thresholds:", colnames(th), "\n")
prep <- structure(list(ndraws = S, nobs = n), class = "brmsprep")
prep$dpars <- list(mu = mat("mu"), hu = mat("hu"), disc = 1)
prep$thres <- list(thres = unname(as.matrix(th)))
prep$family <- brms::brmsfamily("hurdle_cumulative")
prep$family$fun <- "hurdle_cumulative"
prep$data <- list(Y = d$y)
pp_b <- function(.obj, ...) brms:::posterior_predict.brmsprep(.obj, ...)
for (v in list(list(output = "probability"), list(output = "density"),
               list(output = "probability", q = 1),
               list(output = "quantile", p = 0.3),
               list(output = "quantile", p = 0.8),
               list(output = "pit"))) {
  set.seed(11)
  a <- tryCatch(do.call(posterior_predict, c(list(ds), v)),
                error = function(e) conditionMessage(e))
  set.seed(11)
  b <- tryCatch(do.call(pp_b, c(list(prep), v)),
                error = function(e) conditionMessage(e))
  lab <- paste(names(v), unlist(v), collapse = " ")
  if (is.character(a) || is.character(b)) {
    cat("HCUM", lab, "| frmtmb:", if (is.character(a)) a else "ok",
        "| brms:", if (is.character(b)) b else "ok", "\n")
    next
  }
  r <- max(abs(a - b) / pmax(abs(b), 1e-300))
  cat(sprintf("HCUM %-28s maxrel=%.3e  identical=%s\n", lab, r,
              identical(unname(a), unname(b))))
}
