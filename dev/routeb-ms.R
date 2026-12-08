# Lane routeb: each case against a multi-start reference. Arms per case:
# D the default; F autoscale = FALSE; S the twin on the slope columns
# centered on their mean and scaled by their sd; R the twin centered on
# the median and scaled by the mad (NA where a mad is 0); L lme4's ML fit
# of the S twin (gaussian us() designs only; NA elsewhere). The reference
# is the best arm over every library run (dev/routeb-mssum.R). Under a
# prior ("prior" set) the value compared is the log posterior in the raw
# column's units, logLik + the prior's log density at the slope's
# coefficient and sd mapped back (dev/routeb-designs.R prior_logdens()).
# Usage: Rscript dev/routeb-ms.R <lib|r28|r27> <out.tsv> <set> <seeds> [arms]
a <- commandArgs(TRUE)
arm <- a[1]
out <- a[2]
set <- a[3]
seeds <- eval(parse(text = a[4]))
arms <- if (length(a) > 4) strsplit(a[5], "")[[1]] else c("D", "F", "S", "R", "L")
.libPaths(c(if (arm == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            if (arm == "r27") "C:/Users/adf44/source/r/rellib-r27" else
              "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", arm, "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
source("dev/routeb-designs.R")
cs <- case_set(set)
cols_of <- function(d) intersect(c("x", "x1", "x2"), names(d))
slope_est <- function(f, m) {
  # the slope's coefficient and sd in the raw column's units (column / m)
  fe <- fixef(f)
  b <- if ("x" %in% rownames(fe)) fe["x", "Estimate"] / m else NA_real_
  vc <- tryCatch(VarCorr(f)$g$sd, error = function(e) NULL)
  sd <- if (!is.null(vc) && "x" %in% rownames(vc)) vc["x", "Estimate"] / m else
    NA_real_
  c(b = b, sd = sd)
}
run1 <- function(expr, seed = NA, prior = FALSE, m = 1) {
  wc <- character(0)
  wt <- character(0)
  mc <- character(0)
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(w) {
      wc <<- c(wc, class(w)[1])
      wt <<- c(wt, substr(conditionMessage(w), 1, 50))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      mc <<- c(mc, class(m)[1])
      invokeRestart("muffleMessage")
    })
  el <- proc.time()[["elapsed"]] - t0
  if (inherits(f, "error")) {
    return(list(ll = NA, lp = NA, lpc = NA, code = NA, wc = paste("ERROR",
      substr(conditionMessage(f), 1, 60)), mc = "", rb = NA, rbb = NA,
      el = el, se = NA, par = NA))
  }
  ll <- as.numeric(logLik(f))
  # the point re-evaluated on the centered tape, where the user's tape
  # loses digits near a singular covariance
  llc <- tryCatch({
    ct <- ns$centered_tape(f)
    -as.numeric(ct$obj$fn(ct$pc))
  }, error = function(e) NA_real_)
  if (!length(llc)) llc <- NA_real_
  lp <- ll
  lpc <- llc
  if (prior) {
    se <- slope_est(f, m)
    lp <- ll + prior_logdens(seed, se[["b"]], se[["sd"]])
    lpc <- llc + prior_logdens(seed, se[["b"]], se[["sd"]])
  }
  se <- tryCatch(suppressWarnings(suppressMessages(sqrt(diag(vcov(f))))),
                 error = function(e) NA)
  list(ll = ll, lp = lp, lpc = lpc, code = f$opt$convergence,
       wc = paste(wc, collapse = ","), mc = paste(mc, collapse = ","),
       rb = !is.null(f$opt$prefit_point),
       rbb = isTRUE(f$opt$prefit_point$boundary),
       el = el, se = paste(format(se, digits = 10), collapse = ","),
       par = paste(format(f$opt$par, digits = 10), collapse = ","))
}
run_lme4 <- function(form, d) {
  if (!requireNamespace("lme4", quietly = TRUE)) return(list(ll = NA))
  wc <- character(0)
  f <- withCallingHandlers(tryCatch(
    lme4::lmer(form, data = d, REML = FALSE), error = function(e) e),
    warning = function(w) {
      wc <<- c(wc, "W")
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  if (inherits(f, "error")) return(list(ll = NA, wc = "ERROR", sing = NA))
  list(ll = as.numeric(logLik(f)), wc = paste(wc, collapse = ","),
       sing = lme4::isSingular(f))
}
hdr <- !file.exists(out)
for (nm in names(cs)) for (seed in seeds) {
  ds <- cs[[nm]]
  d <- ds$data(seed)
  fam <- ds$family
  pr <- isTRUE(ds$prior)
  cl <- cols_of(d)
  dS <- d
  dR <- d
  mS <- stats::sd(d$x)
  mR <- stats::mad(d$x)
  okR <- TRUE
  for (v in cl) {
    dS[[v]] <- (d[[v]] - mean(d[[v]])) / stats::sd(d[[v]])
    mx <- stats::mad(d[[v]])
    if (!(mx > 0)) okR <- FALSE
    dR[[v]] <- (d[[v]] - stats::median(d[[v]])) / mx
  }
  fit_on <- function(dd, m, ctl = frmtmb_control()) {
    if (pr) {
      frm(ds$form, data = dd, family = fam, prior = prior_of(seed, m),
          control = ctl)
    } else {
      frm(ds$form, data = dd, family = fam, control = ctl)
    }
  }
  na <- list(ll = NA, lp = NA, lpc = NA, code = NA, wc = "", mc = "", rb = NA,
             rbb = NA, el = NA, se = NA, par = NA)
  rD <- if ("D" %in% arms) run1(fit_on(d, 1), seed, pr, 1) else na
  rF <- if ("F" %in% arms) {
    run1(fit_on(d, 1, frmtmb_control(autoscale = FALSE)), seed, pr, 1)
  } else na
  rS <- if ("S" %in% arms) run1(fit_on(dS, mS), seed, pr, mS) else na
  rR <- if ("R" %in% arms && okR) run1(fit_on(dR, mR), seed, pr, mR) else na
  rL <- if ("L" %in% arms && isTRUE(ds$lme4)) run_lme4(ds$form, dS) else
    list(ll = NA, wc = "", sing = NA)
  row <- data.frame(arm = arm, set = set, design = nm, seed = seed,
    v_D = rD$lp, vc_D = rD$lpc, v_F = rF$lp, vc_F = rF$lpc,
    v_S = rS$lp, v_R = rR$lp, v_L = rL$ll,
    ll_D = rD$ll, code_D = rD$code, rb_D = rD$rb, rbb_D = rD$rbb,
    w_D = rD$wc, m_D = rD$mc, w_F = rF$wc, m_F = rF$mc,
    w_S = rS$wc, m_S = rS$mc, w_R = rR$wc, m_R = rR$mc,
    w_L = rL$wc, sing_L = rL$sing,
    el_D = rD$el, el_F = rF$el, se_D = rD$se, par_D = rD$par)
  utils::write.table(row, out, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = hdr, append = !hdr)
  hdr <- FALSE
  cat(nm, seed, "done\n")
}
cat("DONE\n")
