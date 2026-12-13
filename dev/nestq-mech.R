# Lane nestq: which objective is evaluated where on a nested-quadrature
# fit started at alpha = 0 (skew_normal, y ~ x + (1 | ga/gb), the data of
# dev/nestq-dstarts-nest.R). Per data seed, at the Laplace warm start
# (the anchor) and at the reported point:
#   - the frozen nested tape (the fit's own obj),
#   - the nested rule re-anchored there, at the fit's nodes and at 21 x 21
#     and 31 x 31 (on doubles, quad_nest_objective()),
#   - the Laplace objective,
#   - the independent integral (stats::integrate, true_nll()).
# Plus the frozen tape against the integral as alpha alone moves from the
# anchor's value toward the reported one, and what escape_stationary()
# saw (traced). And the Laplace fit (quadrature = FALSE) from the same
# start, whose escape runs on the Laplace objective.
# Run: NESTQ_LIB=<lib or empty> Rscript dev/nestq-mech.R
nestq_lib <- Sys.getenv("NESTQ_LIB")
.libPaths(c(if (nzchar(nestq_lib)) nestq_lib,
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
src <- readLines("dev/nestq-dstarts-nest.R")
eval(parse(text = src[grep("^sim <- ", src):(grep("^run <- ", src) - 1)]))
ns <- asNamespace("frmtmb")
seeds <- as.integer(strsplit(Sys.getenv("NESTQ_SEEDS", "20261209,20261210,20261211,20261212,20261213"), ",")[[1]])

QN <- new.env()
suppressMessages(trace("quad_nest_fit", where = ns, print = FALSE,
      exit = quote(assign("env", environment(), envir = QN))))
ESC <- new.env()
suppressMessages(trace("escape_stationary", where = ns, print = FALSE,
      exit = quote({
        r <- returnValue()
        ESC$calls[[length(ESC$calls) + 1L]] <- list(
          n_obj_random = length(obj$env$random),
          in_obj = opt$objective, in_par = opt$par,
          out_obj = r$objective, out_par = r$par,
          rec = r$stationary_escape)
      })))

rule_at <- function(e, par, nodes) {
  tryCatch({
    anc <- ns$quad_nest_anchor(e$lap_obj, e$plan, par)
    pl <- ns$imp_par_list(e$template, par, e$map)
    q <- ns$quad_nest_objective(e$frame, e$plan, anc, nodes, pl, e$nlp)
    q$prime(pl)
    as.numeric(q$fn(pl))
  }, error = function(err) NA_real_)
}
f10 <- function(x) formatC(x, digits = 10, format = "f")

for (seed in seeds) {
  d <- sim(seed)
  ESC$calls <- list()
  t0 <- proc.time()[[3]]
  fit <- suppressMessages(withCallingHandlers(
    frm(fo, data = d, family = skew_normal(), quadrature = TRUE,
        start = start0(d)),
    warning = function(w) {
      cat("  warning [", class(w)[1], "] ",
          substr(gsub("\\s+", " ", conditionMessage(w)), 1, 120), "\n", sep = "")
      invokeRestart("muffleWarning")
    }))
  el <- proc.time()[[3]] - t0
  e <- QN$env
  p0 <- e$lap_opt$par
  pe <- fit$opt$par
  cat(sprintf("\nseed %d (%.1fs): nested rounds %d settled %s, nodes %s\n",
              seed, el, fit$quad_nested$rounds, fit$quad_nested$settled,
              paste(e$nodes, collapse = "x")))
  cat("  Laplace warm start (anchor): alpha", format(p0[[4]], digits = 5),
      " code", e$lap_opt$convergence, "\n")
  for (ci in seq_along(ESC$calls)) {
    cc <- ESC$calls[[ci]]
    cat(sprintf("  escape call %d on a tape with %d random: in %s (alpha %.4g) -> out %s (alpha %.4g), record %s\n",
                ci, cc$n_obj_random, f10(cc$in_obj), cc$in_par[[4]],
                f10(cc$out_obj), cc$out_par[[4]],
                paste(names(cc$rec), format(cc$rec, digits = 4), sep = "=", collapse = " ")))
  }
  tab <- function(lab, p) {
    c(point = lab, alpha = format(p[[4]], digits = 5),
      frozen = f10(fit$obj$fn(p)),
      rule_fit_nodes = f10(rule_at(e, p, e$nodes)),
      rule_21 = f10(rule_at(e, p, c(21L, 21L))),
      rule_31 = f10(rule_at(e, p, c(31L, 31L))),
      laplace = f10(e$lap_obj$fn(p)),
      integral = f10(true_nll(p, d)))
  }
  out <- rbind(tab("anchor", p0), tab("reported", pe))
  print(noquote(out))
  cat("  reported objective", f10(fit$opt$objective), "\n")
  cat("  frozen tape against the integral, alpha alone moved (others at the reported point):\n")
  for (a in c(p0[[4]], 1, 3, 10, 30, 100, 1e3, 1e5, pe[[4]])) {
    q <- pe; q[[4]] <- a
    fr <- fit$obj$fn(q); ti <- true_nll(q, d)
    cat(sprintf("    alpha %-10.4g frozen %s integral %s frozen - integral %+.5f\n",
                a, f10(fr), f10(ti), fr - ti))
  }
  # the Laplace route from the same start: its escape runs on the
  # Laplace objective
  lf <- suppressWarnings(suppressMessages(
    frm(fo, data = d, family = skew_normal(), start = start0(d))))
  cat(sprintf("  Laplace fit from alpha = 0: alpha %.5g objective %s code %d integral there %s\n",
              lf$opt$par[[4]], f10(lf$opt$objective), lf$opt$convergence,
              f10(true_nll(lf$opt$par, d))))
}
suppressMessages(untrace("quad_nest_fit", where = ns))
suppressMessages(untrace("escape_stationary", where = ns))
cat("done\n")
