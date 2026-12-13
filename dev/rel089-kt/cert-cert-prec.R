# Copied from lane cert's dev/cert-prec.R for the 0.89.0 consolidation, reading
# the corpus from dev/fitcorpus/. Its "flat arm" (a measured stand-in for
# the stub) is moot on the merged build, whose flat test is lane flat's.
# Lane cert: the two precedence defects of the certificate, on one build.
#   Rscript dev/cert-prec.R <libs separated by ;> <tag>
# Run from the worktree root. Prints one line per draw.
#
# A  separation beside a non-zero code (dcert backlog MEDIUM "A non-zero
#    optimizer code next to separation silences the SE check"). The
#    construction is lane dcert's run R1 (frmtmb-wt-dcert/dev/dcert-repro.R,
#    seed 2028, 400 rows, 20 groups; nlminb reported with its code-9
#    message), 20 ulp draws of x (k = 1..20).
# B  a gp() edge on a fit that is not certified (dcert MEDIUM "A 'Boundary
#    fit' message certifies gp() fits that are short"): corpus case
#    d-gp-hbypois (dev/cert-corpus/cases), draws 0..19, its gap to the
#    corpus reference from data/baseline-088.tsv. On the lane build the arm
#    "flat" replaces the stub flat test by a measured one (Hessian of the
#    objective by central differences of its gradient, scaled to unit
#    diagonal, smallest over largest eigenvalue, flat in [-1e-6, 1e-6)),
#    as the round's flat test will do.
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
tag <- a[2]
suppressPackageStartupMessages(library(frmtmb))
cat("tag", tag, "frmtmb", format(packageVersion("frmtmb")),
    find.package("frmtmb"), "\n")
has_cert <- exists("cert_reason", asNamespace("frmtmb"))
grab <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(expr,
    warning = function(x) { w[[length(w) + 1L]] <<- x
      invokeRestart("muffleWarning") },
    message = function(x) { m[[length(m) + 1L]] <<- x
      invokeRestart("muffleMessage") })
  list(value = v, w = w, m = m)
}
lab <- function(x) {
  r <- if (has_cert) frmtmb:::cert_reason(x) else character(0)
  paste0(class(x)[1L], if (length(r)) paste0("{", paste(r, collapse = "+"), "}"))
}
said <- function(r) paste0("w=[", paste(vapply(r$w, lab, ""), collapse = ","),
                           "] m=[", paste(vapply(r$m, lab, ""), collapse = ","), "]")

cat("\n== A separation + group sd at 0, code-9 report\n")
mk1 <- function(seed) {
  set.seed(seed)
  n <- 400
  d <- data.frame(x = rnorm(n), k = rbinom(n, 1, 0.25),
                  g = factor(sample(1:20, n, TRUE)))
  d$y <- ifelse(d$k == 1, 1L, rbinom(n, 1, plogis(0.2 + 0.6 * d$x)))
  d
}
code9 <- function(par, fn, gr, lower, upper, control) {
  o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper,
                     control = list(iter.max = 1000, eval.max = 2000))
  list(par = o$par, objective = o$objective, convergence = 1L,
       message = "function evaluation limit reached without convergence (9)")
}
d1 <- mk1(2028)
tA <- character(0)
for (k in 1:20) {
  dk <- d1
  dk$x <- d1$x * (1 + 2e-15 * k)
  r <- grab(frm(y ~ k + x + (1 | g), data = dk, family = bernoulli(),
                control = frmtmb_control(optimizer = code9, restarts = 0)))
  s <- paste0("code=", r$value$opt$convergence, " ", said(r),
              if (has_cert) paste0(" level=", r$value$cert$level))
  cat("A k", k, s, "\n")
  tA <- c(tA, s)
}
cat("A table:\n"); print(table(tA))

cat("\n== B d-gp-hbypois, draws 0..19\n")
source("dev/fitcorpus/lib.R")
cs <- fc_load_cases("d-gp-hbypois")[[1]]
base <- fc_read_tsv("dev/fitcorpus/data/baseline-088.tsv")
base <- base[base$id == cs$id, ]
flat_measured <- function(fit, hess = NULL) {
  t0 <- as.numeric(Sys.time())
  p <- fit$opt$par
  H <- tryCatch(stats::optimHess(p, fit$obj$fn, fit$obj$gr),
                error = function(e) NULL)
  if (is.null(H) || !all(is.finite(H))) {
    return(list(run = FALSE, ratio = NA_real_, flat = FALSE,
                pars = character(), source = NA_character_, seconds = 0))
  }
  H <- (H + t(H)) / 2
  s <- 1 / sqrt(abs(diag(H)))
  S <- H * outer(s, s)
  e <- eigen(S, symmetric = TRUE)
  ratio <- min(e$values) / max(e$values)
  flat <- ratio >= -1e-6 && ratio < 1e-6
  v <- e$vectors[, which.min(e$values)]
  nm <- frmtmb:::outer_par_names(fit)
  list(run = TRUE, ratio = ratio, flat = flat,
       pars = if (flat) nm[abs(v) > 0.2] else character(),
       source = "richardson", seconds = as.numeric(Sys.time()) - t0)
}
tB <- character(0)
for (k in 0:19) {
  d <- fc_draw_data(cs, k)
  r <- grab(cs$fit(d))
  gap <- base$gap[base$k == k]
  s <- paste0("gap088=", signif(as.numeric(gap), 4), " ",
              base$outcome[base$k == k], " now ", said(r),
              if (has_cert) paste0(" level=", r$value$cert$level))
  if (has_cert) {
    ns <- asNamespace("frmtmb")
    old <- get("cert_flat_check", ns)
    unlockBinding("cert_flat_check", ns)
    assign("cert_flat_check", flat_measured, ns)
    rf <- tryCatch(grab(cs$fit(d)), finally = {
      assign("cert_flat_check", old, ns)
      lockBinding("cert_flat_check", ns)
    })
    fl <- rf$value$cert$evidence$flat
    s <- paste0(s, " | flat arm ratio=", signif(fl$ratio, 3), " ",
                said(rf), " level=", rf$value$cert$level)
  }
  cat("B k", k, s, "\n")
  tB <- c(tB, sub("gap088=[^ ]+ ", "", sub(" ratio=[^ ]+", "", s)))
}
cat("B table:\n"); print(table(tB))
cat("done\n")
