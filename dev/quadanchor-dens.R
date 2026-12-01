# Lane quadanchor, fix round 3: where a skew-normal quadrature fit with no
# run-off spends its time (short check 2, finding 2a), and what each form
# of pnorm_log_tape() costs. The review's sn_quad fit
# (dev/reviews/quadanchor-short2-dens.R: 200 rows, 40 groups, true alpha
# 4), with pnorm_log_tape() replaced in the namespace by each variant,
# runs interleaved round-robin; the minimum of <runs> per variant, the
# logLik, the count of rule tapes (MakeADFun with integrate =) and of
# rule evaluations, and the tape length of one row's log Phi.
#   Rscript dev/quadanchor-dens.R <lib|base> <runs> [variant...]
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
runs <- as.integer(a[2])
vars <- if (length(a) > 2) a[-(1:2)] else "asis"
ns <- asNamespace("frmtmb")
cap <- 1000
forms <- list(
  asis = NULL,
  plain = function(w, cap = 1000) RTMB::pnorm(w, log.p = TRUE),
  # (also in dev/quadanchor-dens-forms.R)
  lower = function(w, cap = 1000) {
    t <- w + cap
    d <- 0.5 * (t - abs(t))
    e <- w - d
    q <- d * (d - 2 * cap)
    RTMB::pnorm(e, log.p = TRUE) - 0.5 * q - log1p(-d / cap) +
      (1 / cap^2 - 1 / (d - cap)^2)
  },
  # both clamps, without the 1 / w^2 term
  nofix = function(w, cap = 1000) {
    t <- w + cap
    d <- 0.5 * (t - abs(t))
    s <- w - cap
    h <- 0.5 * (s + abs(s))
    e <- w - d - h + 40 * h / (1 + h)
    q <- d * (d - 2 * cap)
    RTMB::pnorm(e, log.p = TRUE) - 0.5 * q - log1p(-d / cap)
  }
)
if (exists("pnorm_log_tape", ns)) forms$asis <- get("pnorm_log_tape", ns)
# extra variants from a file, if given: dev/quadanchor-dens-forms.R
if (file.exists("dev/quadanchor-dens-forms.R")) {
  source("dev/quadanchor-dens-forms.R", local = TRUE)
}
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
set.seed(42)
d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:40, each = 5)))
eta <- 0.3 + 0.5 * d$x + stats::rnorm(40, 0, 0.5)[d$g]
invisible(stats::rpois(200, exp(eta)))
invisible(stats::rbinom(200, 1, stats::plogis(eta)))
invisible(eta + stats::rnorm(200))
d$ys <- 0.5 * d$x + stats::rnorm(40, 0, 0.6)[d$g] + sn(200, 4)
cnt <- new.env()
mk <- RTMB::MakeADFun
set_form <- function(v) {
  if (!exists("pnorm_log_tape", ns)) return(invisible())
  unlockBinding("pnorm_log_tape", ns)
  assign("pnorm_log_tape", forms[[v]], ns)
  lockBinding("pnorm_log_tape", ns)
}
# rule tapes and their evaluations, counted by wrapping MakeADFun's result
rns <- asNamespace("RTMB")
unlockBinding("MakeADFun", rns)
assign("MakeADFun", function(...) {
  o <- mk(...)
  if (!is.null(list(...)$integrate)) {
    cnt$tapes <- cnt$tapes + 1L
    f0 <- o$fn
    g0 <- o$gr
    o$fn <- function(...) {
      cnt$fn <- cnt$fn + 1L
      f0(...)
    }
    o$gr <- function(...) {
      cnt$gr <- cnt$gr + 1L
      g0(...)
    }
  }
  o
}, rns)
one <- function() {
  cnt$tapes <- 0L
  cnt$fn <- 0L
  cnt$gr <- 0L
  t0 <- proc.time()[["elapsed"]]
  f <- suppressWarnings(frm(ys ~ x + (1 | g), family = skew_normal(),
                            data = d, quadrature = TRUE))
  list(t = proc.time()[["elapsed"]] - t0, ll = as.numeric(logLik(f)),
       tapes = cnt$tapes, fn = cnt$fn, gr = cnt$gr)
}
res <- lapply(vars, function(v) list())
names(res) <- vars
for (i in seq_len(runs)) for (v in vars) {
  set_form(v)
  res[[v]][[i]] <- one()
}
for (v in vars) {
  tm <- vapply(res[[v]], `[[`, 0, "t")
  r <- res[[v]][[1]]
  nodes <- NA_integer_
  if (!is.null(forms[[v]])) {
    tp <- RTMB::MakeTape(function(x) forms[[v]](x), -3)
    nodes <- tryCatch(length(utils::capture.output(tp$print())),
                      error = function(e) NA_integer_)
  }
  cat(sprintf(paste0("DENS %-8s min %.3f s (runs %s) ll %.10f tapes %d",
                     " fn %d gr %d logPhi-tape-lines %s\n"),
              v, min(tm), paste(format(tm, digits = 3), collapse = ","),
              r$ll, r$tapes, r$fn, r$gr, format(nodes)))
}
# where the time goes, for the first variant
set_form(vars[1])
pf <- tempfile()
Rprof(pf, interval = 0.01)
invisible(one())
Rprof(NULL)
s <- summaryRprof(pf)$by.total
print(utils::head(s[, c("total.time", "total.pct", "self.time")], 30))
cat("END\n")
