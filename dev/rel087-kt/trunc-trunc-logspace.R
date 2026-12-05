# Lane trunc, item 4 (brms #1899): log_sum_exp(), log1m_exp(),
# log_diff_exp() and log1p_exp() at their edges, in frmtmb's nonlinear
# body table (nl_stan_funs, on doubles and on the tape, value and
# gradient), against Stan's own math library (generated quantities of
# a compiled program) and brms 2.24.0's R functions.
#   TRUNC_ARM=<lane|base> Rscript dev/trunc-logspace.R
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/trunc-trunc-common.R")
trunc_helpers(c("helper-brms.R"))
nsf <- frmtmb:::nl_stan_funs
edges <- list(
  log_sum_exp = list(c(-Inf, -Inf, Inf, Inf, -Inf, 3, 0, NaN, -Inf, 2),
                     c(-Inf, 2, Inf, 1, Inf, -Inf, 0, 1, NaN, 2)),
  log_diff_exp = list(c(-Inf, 2, 2, 1, Inf, Inf, 3, 0, -Inf, NaN, 5),
                      c(-Inf, 2, 3, -Inf, Inf, 1, -Inf, -1e-300, 1, 1, Inf)),
  log1m_exp = list(c(-Inf, -800, -1, -log(2), -1e-300, 0, 1e-300, 1, Inf,
                     NaN)),
  log1p_exp = list(c(-Inf, -800, 0, 800, Inf, NaN)))
# Stan's values
nms <- names(edges)
decl <- unlist(lapply(nms, function(nm) {
  n <- length(edges[[nm]][[1]])
  c(sprintf("  array[%d] real x_%s;", n, nm),
    if (length(edges[[nm]]) == 2) sprintf("  array[%d] real y_%s;", n, nm))
}))
gq_decl <- vapply(nms, function(nm) {
  sprintf("  array[%d] real r_%s;", length(edges[[nm]][[1]]), nm)
}, "")
gq <- unlist(lapply(nms, function(nm) {
  n <- length(edges[[nm]][[1]])
  vapply(seq_len(n), function(i) {
    a <- if (length(edges[[nm]]) == 1) sprintf("x_%s[%d]", nm, i) else
      sprintf("x_%s[%d], y_%s[%d]", nm, i, nm, i)
    sprintf("  r_%s[%d] = %s(%s);", nm, i, nm, a)
  }, "")
}))
code <- paste(c("data {", decl, "}", "generated quantities {", gq_decl, gq,
                "}"), collapse = "\n")
# Stan reads no NaN in data: those points are Stan's NaN by its own
# rule (every function here returns NaN for a NaN argument), and are
# sent as 0 and printed as NaN
sdat <- list()
for (nm in nms) {
  z <- function(v) as.array(ifelse(is.nan(v), 0, v))
  sdat[[paste0("x_", nm)]] <- z(edges[[nm]][[1]])
  if (length(edges[[nm]]) == 2) {
    sdat[[paste0("y_", nm)]] <- z(edges[[nm]][[2]])
  }
}
stan <- tryCatch({
  sf <- suppressMessages(suppressWarnings(rstan::sampling(
    brms_stan_model(code), data = sdat, algorithm = "Fixed_param",
    chains = 1, iter = 1, warmup = 0, refresh = 0)))
  rstan::extract(sf)
}, error = function(e) {
  cat("STAN ERROR:", conditionMessage(e), "\n")
  NULL
})
bns <- asNamespace("brms")
show <- function(v) paste(format(v, digits = 6), collapse = " ")
for (nm in nms) {
  g <- edges[[nm]]
  k <- length(g)
  n <- length(g[[1]])
  cat("==", nm, "\n")
  cat("  x       :", show(g[[1]]), "\n")
  if (k == 2) cat("  y       :", show(g[[2]]), "\n")
  if (!is.null(stan)) {
    sv <- as.numeric(stan[[paste0("r_", nm)]])
    sv[Reduce(`|`, lapply(g, is.nan))] <- NaN
    cat("  Stan    :", show(sv), "\n")
  }
  b <- tryCatch(do.call(get(nm, bns), g), error = function(e) conditionMessage(e))
  cat("  brms R  :", show(b), "\n")
  dbl <- suppressWarnings(do.call(nsf[[nm]], g))
  cat("  frm dbl :", show(dbl), "\n")
  # each point on its own tape, so a NaN at one point cannot reach another
  tv <- tg <- matrix(NA_real_, n, k)
  for (i in seq_len(n)) {
    pt <- vapply(g, `[`, 0, i)
    tp <- tryCatch(RTMB::MakeTape(function(p) {
      if (k == 1) nsf[[nm]](p) else nsf[[nm]](p[1], p[2])
    }, pt), error = function(e) NULL)
    if (is.null(tp)) next
    tv[i, 1] <- suppressWarnings(as.numeric(tp(pt)))
    tg[i, ] <- suppressWarnings(as.numeric(tp$jacobian(pt)))
  }
  cat("  frm tape:", show(tv[, 1]), "\n")
  for (a in seq_len(k)) cat(sprintf("  d/darg%d :", a), show(tg[, a]), "\n")
  if (k == 2) {
    # the first argument on the tape, the second a constant: a data
    # column in a nonlinear body
    mv <- mg <- rep(NA_real_, n)
    for (i in seq_len(n)) {
      yc <- g[[2]][i]
      tp <- tryCatch(RTMB::MakeTape(function(p) nsf[[nm]](p, yc), g[[1]][i]),
                     error = function(e) NULL)
      if (is.null(tp)) next
      mv[i] <- suppressWarnings(as.numeric(tp(g[[1]][i])))
      mg[i] <- suppressWarnings(as.numeric(tp$jacobian(g[[1]][i])))
    }
    cat("  tape(x), y data:", show(mv), "\n")
    cat("  d/dx           :", show(mg), "\n")
  }
}
cat("DONE trunc-logspace\n")
