# Lane slopes2, item 5785: what decides the silent short stop of a slope
# column under the ratio threshold. Per design and seed: the affine twin
# (ref), autoscale = FALSE (F), TRUE (T) and the default (D); then, on the
# F fit, the centered tape (built with the ratio threshold moved to 1 in
# the session, so that every centered block has one) and a polish on it
# from the fit's point: its gain is a proof that F stopped short.
# Usage: Rscript dev/slopes2-p1.R <lib|base> <out.tsv> <designs> <seeds>
a <- commandArgs(TRUE)
arm <- a[1]
out <- a[2]
nms <- strsplit(a[3], ",")[[1]]
seeds <- eval(parse(text = a[4]))
.libPaths(c(if (arm == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
source("dev/slopes2-designs.R")
ns <- asNamespace("frmtmb")
run1 <- function(expr) {
  wt <- character(0)
  bd <- 0L
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(w) {
      wt <<- c(wt, substr(conditionMessage(w), 1, 50))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      if (grepl("^Boundary", conditionMessage(m))) bd <<- bd + 1L
      invokeRestart("muffleMessage")
    })
  if (inherits(f, "error")) return(list(fit = NULL, ll = NA, nw = NA, bd = NA, wt = conditionMessage(f)))
  list(fit = f, ll = as.numeric(logLik(f)), nw = length(wt), bd = bd,
       wt = paste(gsub("[\t\n]", " ", wt), collapse = " || "))
}
polish <- function(fit) {
  ct <- tryCatch(ns$centered_tape(fit), error = function(e) NULL)
  if (is.null(ct)) return(c(gc = NA, gain = NA, f0u = NA))
  g <- as.numeric(ct$obj$gr(ct$pc))
  f0 <- as.numeric(ct$obj$fn(ct$pc))
  o <- suppressWarnings(stats::nlminb(ct$pc, ct$obj$fn, ct$obj$gr))
  c(gc = max(abs(g)), gain = f0 - o$objective, f0u = fit$opt$objective - f0)
}
hdr <- !file.exists(out)
for (nm in nms) for (seed in seeds) {
  ds <- designs[[nm]]
  d <- ds$data(seed)
  fam <- ds$family
  rr <- if (!is.null(ds$ref)) run1(frm(ds$form, data = ds$ref(d), family = fam)) else list(ll = NA)
  rF <- run1(frm(ds$form, data = d, family = fam,
                 control = frmtmb_control(autoscale = FALSE)))
  rT <- run1(frm(ds$form, data = d, family = fam,
                 control = frmtmb_control(autoscale = TRUE)))
  rD <- run1(frm(ds$form, data = d, family = fam))
  vc <- if (!is.null(rF$fit)) tryCatch({
    v <- VarCorr(rF$fit)
    cr <- unlist(lapply(v, function(e) {
      m <- attr(e, "correlation") %||% e$cor
      if (is.matrix(m) && nrow(m) > 1) m[lower.tri(m)] else NULL
    }))
    if (length(cr)) max(abs(cr)) else NA
  }, error = function(e) NA) else NA
  old <- ns$autoscale_slope_ratio
  assignInNamespace("autoscale_slope_ratio", 1, "frmtmb")
  pF <- if (!is.null(rF$fit)) {
    f2 <- rF$fit
    if (is.environment(f2$cache)) rm(list = ls(f2$cache), envir = f2$cache)
    tryCatch(polish(f2), error = function(e) c(gc = NA, gain = NA, f0u = NA))
  } else c(gc = NA, gain = NA, f0u = NA)
  assignInNamespace("autoscale_slope_ratio", old, "frmtmb")
  row <- data.frame(design = nm, seed = seed, ll_ref = rr$ll, ll_F = rF$ll,
    ll_T = rT$ll, ll_D = rD$ll, w_F = rF$nw, w_T = rT$nw, w_D = rD$nw,
    bd_F = rF$bd, bd_T = rT$bd, c_F = if (!is.null(rF$fit)) rF$fit$opt$convergence else NA,
    as_D = isTRUE(rD$fit$autoscaled), rhoF = vc,
    gcF = pF[["gc"]], gainF = pF[["gain"]], f0u = pF[["f0u"]],
    wt_F = rF$wt, wt_D = rD$wt)
  utils::write.table(row, out, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = hdr, append = !hdr)
  hdr <- FALSE
  cat(nm, seed, "done\n")
}
cat("DONE\n")
