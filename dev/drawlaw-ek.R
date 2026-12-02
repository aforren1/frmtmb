# Lane drawlaw, backlog 6474: a check on predict()'s draws of the
# expected response, measured before it is built. For each fit, the
# replicates of predict() on the training rows (1000 draws, seed 1, the
# same loop as predict_simulate(): the parameter draw, the group-effect
# draw, the dpars), the expected response E[y | replicate] of each row
# (response_mean()), and per row the Pareto k of the tail of
# |E - median(E)| (loo::psis() on its log), on the rows a screen passes
# (the largest draw's share of the sum above `scr`). Prints per fit: rows
# screened, rows with k > 0.7, the largest k, and predict()'s mean error
# against the truth where the generator has one.
# Usage: Rscript dev/drawlaw-ek.R <lib or "base"> <group> [...]
#   groups: p28 (sweep mixture_poisson boundary seeds 1, 28), mix40g,
#   mix40p, mix40c (dev/drawdir-cases.R), mixg, mixp, wb, zip, sweep
#   (dev/predraw2-cases.R)
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
source("dev/drawdir-cases.R")
scr <- as.numeric(Sys.getenv("DRAWLAW_SCR", "0.05"))
q <- function(expr) suppressMessages(suppressWarnings(expr))
ek_of <- function(fit, ndraws = 1000L) {
  rspec <- fit$spec$responses[[1]]
  fam <- rspec$family
  if (ns$fam_is_category_valued(fam)) return(NULL)
  av <- fit$frame[["aterm_values"]][[rspec$resp_name]]
  set.seed(1)
  draw <- q(ns$predict_par_drawer(fit, TRUE, ndraws))
  seeds <- sample.int(.Machine$integer.max, ndraws)
  bdraw <- ns$predict_b_drawer(fit, NULL, attr(draw, "delta"), ndraws, TRUE)
  E <- NULL
  for (s in seq_len(ndraws)) {
    fs <- draw(s)
    if (!is.null(bdraw)) fs <- bdraw(fs, s)
    set.seed(seeds[s])
    dpv <- ns$predict_dpar_values(fs, rspec, NULL, NULL, FALSE)
    e <- tryCatch(as.numeric(ns$response_mean(fam, dpv, av)),
                  error = function(e) NULL)
    if (is.null(e)) return(NULL)
    if (is.null(E)) E <- matrix(NA_real_, ndraws, length(e))
    E[s, ] <- e
  }
  E
}
k_rows <- function(E) {
  med <- apply(E, 2, stats::median)
  A <- abs(sweep(E, 2, med))
  A[!is.finite(A)] <- NA
  sh <- apply(A, 2, function(a) max(a, na.rm = TRUE) / sum(a, na.rm = TRUE))
  rows <- which(is.finite(sh) & sh > scr)
  k <- rep(NA_real_, ncol(E))
  for (j in rows) {
    a <- A[, j]
    a <- a[is.finite(a) & a > 0]
    if (length(a) < 50) next
    k[j] <- suppressWarnings(loo::psis(log(a), r_eff = 1))$diagnostics$pareto_k
  }
  list(k = k, sh = sh, screened = length(rows))
}
ids_of <- function(g) {
  switch(g,
    p28 = c("mix40:mixture_poisson:boundary:1",
            "mix40:mixture_poisson:boundary:28"),
    mix40g = paste0("mix40:mixture_gaussian:boundary:", 1:40),
    mix40p = paste0("mix40:mixture_poisson:boundary:", 1:40),
    mix40c = paste0("mix40:mixture_cumulative:interior:", 1:40),
    dc_ids(g))
}
for (g in args[-1]) {
  for (id in ids_of(g)) {
    t0 <- proc.time()[[3]]
    r <- tryCatch(q(dc_fit(id)), error = function(e) NULL)
    if (is.null(r) && !grepl("^mix40", id)) {
      r <- tryCatch(q(case_fit(id)), error = function(e) NULL)
    }
    fit <- r$fit
    if (is.null(fit)) {
      cat(sprintf("%-40s no fit\n", id))
      next
    }
    E <- tryCatch(ek_of(fit), error = function(e) {
      cat("  error:", conditionMessage(e), "\n")
      NULL
    })
    if (is.null(E)) {
      cat(sprintf("%-40s no E\n", id))
      next
    }
    kr <- k_rows(E)
    tm <- r$truth_mean
    if (is.null(tm) && grepl("mixture_poisson:boundary", id)) {
      tm <- exp(1 + 0.3 * r$d$x)
    }
    if (is.null(tm) && grepl("mixture_gaussian:boundary", id)) {
      tm <- 0.5 * r$d$x
    }
    err <- if (!is.null(tm)) mean(abs(colMeans(E) - tm)) else NA_real_
    fv <- if (!is.null(tm)) {
      mean(abs(fitted(fit)[, "Estimate"] - tm))
    } else NA_real_
    chk <- fit$cache[["draw_check"]]
    cat(sprintf("%-40s rows %4d screened %4d k>0.7 %4d max k %6.3f max share %.3f | E mae %10.4g fitted mae %.4g | fire %s | %.0f s\n",
                id, ncol(E), kr$screened, sum(kr$k > 0.7, na.rm = TRUE),
                suppressWarnings(max(kr$k, na.rm = TRUE)),
                max(kr$sh, na.rm = TRUE), err, fv, isTRUE(chk$fire),
                proc.time()[[3]] - t0))
  }
}
cat("DONE\n")
