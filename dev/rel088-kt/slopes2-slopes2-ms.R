# Lane slopes2, fix round: the default against the best of four fits of
# the same model. Per design and seed: the default (D), autoscale = FALSE
# (F), the twin on the column centered on its mean and scaled by its sd
# (S), and the twin centered on its median and scaled by its median
# absolute deviation (R, NA where that is 0). Run once per library; the
# reference is the best of every arm of both (dev/slopes2-mssum.R).
# Sets: "sweep", the review's twelve designs (dev/reviews/slopes2-rv-bulk.R),
# and "lane", outlier_dose and year_zero30 (dev/slopes2-designs.R) and the
# review's outfar.
# Usage: Rscript dev/slopes2-ms.R <lib|base> <out.tsv> <sweep|lane> <seeds>
a <- commandArgs(TRUE)
arm <- a[1]
out <- a[2]
seeds <- eval(parse(text = a[4]))
.libPaths(c(if (arm == "lib") "C:/Users/adf44/source/r/rellib-r28" else
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
if (a[3] == "sweep") {
  src <- readLines("dev/reviews/slopes2-rv-bulk.R")
  i <- grep("^std <- function", src)
  j <- grep("^nms <- ", src) - 1L
  eval(parse(text = src[i:j]))
  for (nm in names(designs)) designs[[nm]]$family <- gaussian()
} else {
  source("dev/slopes2-designs.R")
  designs$outfar <- designs$outlier_dose
  designs$outfar$data <- function(seed) {
    d <- designs$outlier_dose$data(seed)
    d$x[c(7, 150, 290)] <- 5000
    d
  }
  designs <- designs[c("outlier_dose", "year_zero30", "outfar")]
}
run1 <- function(expr) {
  wt <- character(0)
  bd <- 0L
  st <- 0L
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(w) {
      wt <<- c(wt, substr(conditionMessage(w), 1, 60))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      if (grepl("^Boundary", conditionMessage(m))) bd <<- bd + 1L
      if (inherits(m, "frmtmb_autoscale_starts")) st <<- st + 1L
      invokeRestart("muffleMessage")
    })
  el <- proc.time()[["elapsed"]] - t0
  if (inherits(f, "error")) {
    return(list(ll = NA, nw = NA, bd = NA, st = NA, el = el, par = NA,
                se = NA, wt = paste("ERROR", conditionMessage(f))))
  }
  se <- tryCatch(suppressWarnings(sqrt(diag(vcov(f)))), error = function(e) NA)
  list(ll = as.numeric(logLik(f)), nw = length(wt), bd = bd, st = st, el = el,
       par = paste(format(f$opt$par, digits = 17), collapse = ","),
       se = paste(format(se, digits = 17), collapse = ","),
       wt = paste(gsub("[\t\n]", " ", wt), collapse = " || "))
}
hdr <- !file.exists(out)
for (nm in names(designs)) for (seed in seeds) {
  ds <- designs[[nm]]
  d <- ds$data(seed)
  fam <- ds$family
  dS <- d
  dS$x <- (d$x - mean(d$x)) / stats::sd(d$x)
  dR <- d
  mx <- stats::mad(d$x)
  dR$x <- (d$x - stats::median(d$x)) / mx
  rD <- run1(frm(ds$form, data = d, family = fam))
  rF <- run1(frm(ds$form, data = d, family = fam,
                 control = frmtmb_control(autoscale = FALSE)))
  rS <- run1(frm(ds$form, data = dS, family = fam))
  rR <- if (mx > 0) run1(frm(ds$form, data = dR, family = fam)) else
    list(ll = NA, nw = NA)
  row <- data.frame(arm = arm, design = nm, seed = seed,
    ll_D = rD$ll, ll_F = rF$ll, ll_S = rS$ll, ll_R = rR$ll,
    w_D = rD$nw, w_F = rF$nw, bd_D = rD$bd, st_D = rD$st, el_D = rD$el,
    el_F = rF$el, par_D = rD$par, se_D = rD$se, wt_D = rD$wt)
  utils::write.table(row, out, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = hdr, append = !hdr)
  hdr <- FALSE
  cat(nm, seed, "done\n")
}
cat("DONE\n")
