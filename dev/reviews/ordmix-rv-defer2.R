# Review of lane ordmix (round of 2026-11-30), backlog 5582: which reader
# of a waiting ordinal-mixture fit gives the deferred threshold warning,
# and how often. Data of test-ordinal-mixture.R's omx_re_data(): seed 38
# cum_sratio (a threshold SE of 4495) and seed 2 cum_cum (placed, the
# absent case). Each reader runs on its own waiting copy (fresh cache,
# evals 0, then fit_end_checks() and se_check(), as the test's
# omx_waiting()); then summary() twice after it.
#   Rscript dev/reviews/ordmix-rv-defer2.R <arm>
# Fix round 1: each waiting copy ALSO gets se_explained = "convergence"
# before se_check() (a stop short of the maximum), the case of item 5.
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "\n")
ns <- asNamespace("frmtmb")
omx_re_data <- function(seed, n = 300, G = 20) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  cls <- stats::rbinom(n, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + stats::rlogis(n)
  g <- rep_len(seq_len(G), n)
  lat <- lat + stats::rnorm(G, 0, 0.5)[g]
  d$y <- 1L + (lat > -1 + 0.1 * d$z) + (lat > 0) + (lat > 1 - 0.1 * d$z)
  d$g <- factor(g)
  d
}
catchw <- function(expr) {
  w <- character()
  v <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage")),
  error = function(e) e)
  list(v = v, w = w)
}
tag <- function(w) {
  if (!length(w)) return("-")
  paste(ifelse(grepl("do not place", w, fixed = TRUE), "DEGEN-THRES",
          ifelse(grepl("degenerate boundary", w, fixed = TRUE), "DEGEN",
            ifelse(grepl("Standard errors are not available", w,
                         fixed = TRUE), "SELIST", substr(w, 1, 50)))),
        collapse = " + ")
}
waiting <- function(fit) {
  g <- fit
  g$cache <- new.env(parent = emptyenv())
  g$opt$evals <- 0L
  w <- catchw({
    ns$fit_end_checks(g)
    g$cache$se_explained <- "convergence"
    ns$se_check(g, g$control)
  })$w
  list(fit = g, w = w, waits = !is.null(g$cache$se_deferred),
       pend = length(g$cache$fit_end_deferred))
}
nd <- function(d) d[1:5, ]
readers <- list(
  print = function(f, d) utils::capture.output(print(f)),
  logLik = function(f, d) logLik(f),
  fitted = function(f, d) fitted(f),
  predict = function(f, d) predict(f, newdata = nd(d)),
  ranef = function(f, d) ranef(f),
  coef = function(f, d) coef(f),
  summary = function(f, d) summary(f),
  vcov = function(f, d) vcov(f),
  fixef = function(f, d) fixef(f),
  confint = function(f, d) confint(f),
  linpred_se = function(f, d) frm_linpred(f, newdata = nd(d), se.fit = TRUE),
  diagnose = function(f, d) utils::capture.output(diagnose(f)),
  emmeans = function(f, d) emmeans::emmeans(f, ~ x),
  user_suppress_vcov = function(f, d) suppressWarnings(vcov(f))
)
cases <- list(
  s38_cum_sratio = list(seed = 38, fam = function()
    mixture(cumulative(), sratio())),
  s2_cum_cum = list(seed = 2, fam = function()
    mixture(cumulative(), cumulative()))
)
for (cn in names(cases)) {
  cs <- cases[[cn]]
  d <- omx_re_data(cs$seed)
  r <- catchw(frm(bf(y ~ x + z + (1 | g)), family = cs$fam(), data = d))
  fit <- r$v
  cat(sprintf("%s %s fit: ll %.4f code %d waited %s | fit warnings: %s\n",
              arm, cn, as.numeric(logLik(fit)), fit$opt$convergence,
              !is.null(fit$cache$se_deferred), tag(r$w)))
  s1 <- catchw(summary(fit))
  s2 <- catchw(summary(fit))
  cat(sprintf("%s %s as fitted: summary1 %s | summary2 %s\n", arm, cn,
              tag(s1$w), tag(s2$w)))
  for (rn in names(readers)) {
    wt <- waiting(fit)
    a <- catchw(readers[[rn]](wt$fit, d))
    b <- catchw(summary(wt$fit))
    c2 <- catchw(summary(wt$fit))
    err <- if (inherits(a$v, "error")) {
      paste0(" ERROR ", substr(conditionMessage(a$v), 1, 80))
    } else ""
    cat(sprintf(paste0("%s %s reader %-18s waits %s pend %d | at fit-end %s",
                       " | reader %s%s | summary after %s | again %s\n"),
                arm, cn, rn, wt$waits, wt$pend, tag(wt$w), tag(a$w), err,
                tag(b$w), tag(c2$w)))
  }
  next
  for (ctl in c("se_true", "stop", "ignore")) {
    r2 <- catchw(if (ctl == "se_true") {
      frm(bf(y ~ x + z + (1 | g)), family = cs$fam(), data = d, se = TRUE)
    } else {
      frm(bf(y ~ x + z + (1 | g)), family = cs$fam(), data = d,
          control = frmtmb_control(check_se = ctl))
    })
    err <- if (inherits(r2$v, "error")) {
      paste0(" ERROR ", substr(conditionMessage(r2$v), 1, 120))
    } else ""
    sm <- if (!inherits(r2$v, "error")) catchw(summary(r2$v))$w else character()
    cat(sprintf("%s %s control %-8s | fit %s%s | summary %s\n", arm, cn, ctl,
                tag(r2$w), err, tag(sm)))
  }
}
cat("ORDMIX-RV defer", arm, "done", format(Sys.time()), "\n")
