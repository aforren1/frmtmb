# Lane nlpole2: the consolidation probe's seed 1 with autoscale = FALSE
# (copy of dev/rel088-ms4-nlslope.R's data and body): every run of the
# pole escape (start, end, objective, code), every refit (logLik, code,
# b), every nl_far_at_max() answer, what each escape call returns, and
# the fit returned.
#   NLPOLE2_ARM=before|after Rscript dev/nlpole2-ms4trace.R [seed]
args <- commandArgs(trailingOnly = TRUE)
seed <- if (length(args)) as.integer(args[1]) else 1L
source("dev/nlpole2-common.R")
dat <- function(seed) {
  set.seed(seed)
  x <- runif(400, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  n <- length(x)
  g <- factor(sample(1:20, n, TRUE))
  z <- stats::rnorm(n)
  ua <- stats::rnorm(20, 0, 0.3)[g]
  us <- stats::rnorm(20, 0, 0.1)[g]
  data.frame(x = x, g = g, t = 2000 + 3 * z,
             y = (1 + ua + us * z) / (x - 2) + rnorm(n, 0, 0.2))
}
body <- bf(y ~ a / (x + b), a ~ 1 + (1 + t | g), b ~ 1, nl = TRUE)
d <- dat(seed)
cat("hole of b: (", -min(d$x[d$x > 2]), ",", -max(d$x[d$x < 2]), ")\n")
in_esc <- function() {
  any(vapply(sys.calls(), function(cl) {
    is.call(cl) && identical(cl[[1L]], as.name("nl_pole_escape"))
  }, NA))
}
suppressMessages(trace("optimize_obj", where = ns, print = FALSE,
  tracer = quote(if (!is.null(start_par)) {
    cat("  RUN", if (get("in_esc", globalenv())()) "esc" else "fit",
        "from", sprintf("%.5g", start_par), "\n")
  }),
  exit = quote(cat("     -> objective", sprintf("%.6f", returnValue()$objective),
                   "code", returnValue()$convergence, "par",
                   sprintf("%.5g", returnValue()$par), "\n"))))
suppressMessages(trace("nl_refit_held", where = ns, print = FALSE,
  exit = quote({
    rv <- returnValue()
    if (is.null(rv$fit)) cat("  REFIT NULL\n") else
      cat(sprintf("  REFIT ll %.6f code %d beta %s held %s\n",
                  as.numeric(logLik(rv$fit)), rv$fit$opt$convergence,
                  paste(sprintf("%.5g", rv$fit$estimates$beta),
                        collapse = " "),
                  paste(vapply(rv$held, function(h) class(h)[1], ""),
                        collapse = "+")))
  })))
if (exists("nl_far_at_max", envir = ns)) {
  suppressMessages(trace("nl_far_at_max", where = ns, print = FALSE,
    exit = quote({
      an <- ns$se_fit_analysis(r$fit, force = TRUE)
      cat(sprintf("  FARMAX %s lost %s\n", returnValue(),
                  if (length(an$lost)) paste(names(an$lost), an$lost,
                                             sep = ":", collapse = ",") else
                    "-"))
    })))
}
suppressMessages(trace("nl_hole_se", where = ns, print = FALSE,
  exit = quote(cat(sprintf("  HOLESE se %.4g span %.4g\n", returnValue(),
                           ck$span)))))
suppressMessages(trace("nl_pole_escape", where = ns, print = FALSE,
  tracer = quote(cat("ESCAPE call from ll",
                     sprintf("%.6f", -fit$opt$objective), "\n")),
  exit = quote({
    rv <- returnValue()
    if (exists("checks", inherits = FALSE)) {
      cat("  starts:", paste(vapply(checks, function(ck) ck$kind, ""),
                             collapse = " "), "\n")
    }
    cat(sprintf("ESCAPE returns fit %s ll1 %s kind %s refused %s wall %s\n",
                !is.null(rv$fit), format(rv$ll1 %||% NA),
                rv$where$kind %||% "-", !is.null(rv$refused),
                !is.null(rv$wall)))
  })))
r <- tt(frm(body, data = d, control = frmtmb_control(autoscale = FALSE)))
cat(sprintf("RETURNED ll %.6f code %s beta %s warn %s msg %s\n", llv(r),
            r$opt$convergence,
            paste(sprintf("%.5g", r$estimates$beta), collapse = " "),
            wsum(r), msum(r)))
for (m in attr(r, "m")) cat("MSG", substr(m, 1, 400), "\n")
