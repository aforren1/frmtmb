# Lane nestq: dev/nestq-design.R over a grid of designs (see the designs line).
# Lane nestq: look for a small skew_normal (1 | ga/gb) design for a core
# test. Per design and seed, the fit from alpha = 0 with quadrature =
# TRUE: time, alpha, the reported objective, the nested rule anchored at
# the estimate (as test-quadrature-nested.R's quad_nest_at() computes it),
# rounds, and the warning classes.
# Run: NESTQ_LIB=<lib or empty> Rscript dev/nestq-design.R
nestq_lib <- Sys.getenv("NESTQ_LIB")
.libPaths(c(if (nzchar(nestq_lib)) nestq_lib,
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
sim <- function(seed, ng, nt, sa, sb, al) {
  set.seed(seed)
  n <- ng * nt
  d <- data.frame(ga = factor(rep(seq_len(ng), each = nt)),
                  gb = factor(rep(c("i", "ii"), length.out = n)),
                  x = rnorm(n))
  ab <- interaction(d$ga, d$gb, drop = TRUE)
  d$y <- 0.2 + 0.5 * d$x + rnorm(ng, 0, sa)[d$ga] +
    rnorm(nlevels(ab), 0, sb)[ab] + RTMBdist::rskewnorm2(n, 0, 1, al)
  d
}
fo <- bf(y ~ x + (1 | ga / gb))
start0 <- function(d) {
  st <- unclass(par_template(fo, data = d, family = skew_normal()))
  for (cp in names(st)) {
    nm <- names(st[[cp]])
    if (!is.null(nm)) st[[cp]][grepl("alpha", nm)] <- 0
  }
  st
}
rule_at <- function(fit, par, nodes = c(11L, 15L)) {
  fr <- fit$frame
  lap <- RTMB::MakeADFun(ns$build_objective(fr), fr$par_template,
                         random = "b", map = fr$map, silent = TRUE)
  plan <- ns$quad_check_blocks(fr)
  pl <- ns$imp_par_list(fr$par_template, par, fr$map)
  r <- tryCatch({
    qo <- ns$quad_nest_objective(fr, plan, ns$quad_nest_anchor(lap, plan, par),
                                 nodes, pl)
    qo$prime(pl)
    qo$fn(pl)
  }, error = function(e) NA_real_)
  r
}
designs0 <- list(
  c(ng = 12, nt = 8, sa = 0.7, sb = 0.6, al = 5),
  c(ng = 8, nt = 8, sa = 0.7, sb = 0.6, al = 5),
  c(ng = 8, nt = 6, sa = 0.7, sb = 0.6, al = 5),
  c(ng = 6, nt = 8, sa = 0.7, sb = 0.6, al = 5),
  c(ng = 8, nt = 8, sa = 0.5, sb = 0.3, al = 5),
  c(ng = 10, nt = 6, sa = 0.5, sb = 0.3, al = 3))
designs <- lapply(split(g <- expand.grid(ng = c(6, 8), nt = c(4, 6), sa = 0.7, sb = 0.6, al = c(2, 3, 5)), seq_len(nrow(g))), unlist)
seeds <- as.integer(strsplit(Sys.getenv("NESTQ_SEEDS", "1,2,3"), ",")[[1]])
for (ds in designs) {
  for (seed in seeds) {
    d <- sim(seed, ds[["ng"]], ds[["nt"]], ds[["sa"]], ds[["sb"]], ds[["al"]])
    w <- character(0)
    t0 <- proc.time()[[3]]
    fit <- tryCatch(suppressMessages(withCallingHandlers(
      frm(fo, data = d, family = skew_normal(), quadrature = TRUE,
          start = start0(d)),
      warning = function(c) {
        w <<- c(w, class(c)[1])
        invokeRestart("muffleWarning")
      })), error = function(e) e)
    el <- proc.time()[[3]] - t0
    if (inherits(fit, "error")) {
      cat(sprintf("%-32s seed %d ERROR %s\n", paste(names(ds), ds, sep = "=", collapse = " "),
                  seed, conditionMessage(fit)))
      next
    }
    p <- fit$opt$par
    ra <- rule_at(fit, p)
    cat(sprintf("%-32s seed %d %5.1fs rounds=%s alpha=%-10.4g obj=%.6f rule_at=%.6f gap=%+.4g warn=%s\n",
                paste(names(ds), ds, sep = "=", collapse = " "), seed, el,
                fit$quad_nested$rounds, p[[4]], fit$opt$objective, ra,
                fit$opt$objective - ra, paste(unique(w), collapse = ",")))
  }
}
cat("done\n")
