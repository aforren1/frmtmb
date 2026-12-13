# Reviewer of lane nestq, base build rellib-r29: the mechanism on two
# seeds. alpha = 0 fit; the frozen nested tape (fit$obj, anchored at the
# Laplace warm start) read at the base's reported point, at the lane's
# reported point (dev/nestq-rev-lane.rds) and with alpha alone moved to
# 30 and 1000; against the reviewer's integral my_nll(). Also the rule
# re-anchored at the base's point (fit's nodes).
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
source("dev/nestq-rev-common.R")
src <- readLines("dev/nestq-dstarts-nest.R")
eval(parse(text = src[grep("^dsn <- ", src):(grep("^# -log L by nested", src) - 1)]))
source("dev/nestq-truev.R")
lane <- readRDS("dev/nestq-rev-lane.rds")
QN <- new.env()
suppressMessages(trace("quad_nest_fit", where = ns, print = FALSE,
      exit = quote(assign("env", environment(), envir = QN))))
rule_at <- function(e, par, nodes) {
  tryCatch({
    anc <- ns$quad_nest_anchor(e$lap_obj, e$plan, par)
    pl <- ns$imp_par_list(e$template, par, e$map)
    q <- ns$quad_nest_objective(e$frame, e$plan, anc, nodes, pl, e$nlp)
    q$prime(pl)
    as.numeric(q$fn(pl))
  }, error = function(err) NA_real_)
}
for (seed in c(20261209L, 20261213L)) {
  d <- sim(seed)
  r <- fit_w(d, start0(d))
  f <- r$fit
  e <- QN$env
  pa <- e$lap_opt$par
  pe <- f$opt$par
  pl <- lane[[as.character(seed)]]$par
  cat(sprintf("\nseed %d base alpha0: %.1fs rounds %s code %d anchor alpha %.3g reported alpha %.6g\n",
              seed, r$sec, f$quad_nested$rounds, f$opt$convergence, pa[[4]], pe[[4]]))
  for (w in r$warn) cat("  warning", w, "\n")
  row <- function(lab, p) {
    fr <- f$obj$fn(p); ex <- my_nll(p, d)
    tv <- tryCatch(true_v(p, d), error = function(e) NA_real_)
    cat(sprintf("  %-26s alpha %-12.6g frozen %s integral %s (lane's true_v %s) frozen - integral %+.5f\n",
                lab, p[[4]], f10(fr), f10(ex), f10(tv), fr - ex))
  }
  row("anchor", pa)
  row("base reported", pe)
  cat("    base reported objective", f10(f$opt$objective),
      " rule re-anchored there (fit nodes)", f10(rule_at(e, pe, e$nodes)), "\n")
  row("lane reported", pl)
  cat("    lane reported objective", f10(lane[[as.character(seed)]]$obj),
      " lane integral there", f10(lane[[as.character(seed)]]$integral), "\n")
  for (a in c(30, 1000)) {
    q <- pe; q[[4]] <- a
    row(paste0("base point, alpha ", a), q)
  }
}
cat("done\n")
