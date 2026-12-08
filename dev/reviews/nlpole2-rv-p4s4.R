# Reviewer of lane nlpole2: four poles, seed 4, where 0.87.1's escape kept
# a gap run (-458.36) and the lane's kept none (-467.11). Traces the
# escape's runs and refits on either arm (RV_ARM).
source("C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/reviews/nlpole2-rv-common.R")
poles <- c(0.4, 1.4, 2.6, 3.6)
s <- as.integer(Sys.getenv("RV_SEED", "4"))
set.seed(s)
x <- runif(500, 0, 4)
for (p in poles) x <- x[abs(x - p) > 0.2]
yt <- 1 / Reduce(`*`, lapply(poles, function(p) x - p))
d <- data.frame(x = x, y = yt + rnorm(length(x), 0, 0.2))
f <- bf(y ~ a / ((x + b) * (x + c) * (x + e) * (x + f)), a + b + c + e + f ~ 1, nl = TRUE)
inesc <- FALSE
suppressMessages(trace("nl_pole_escape", where = ns, print = FALSE,
  tracer = quote({inesc <<- TRUE; cat("ESC enter, fit ll", -fit$opt$objective, "\n")}),
  exit = quote({inesc <<- FALSE; rv <- returnValue()
    cat("ESC exit fit", !is.null(rv$fit), "refused", !is.null(rv$refused), "wall", !is.null(rv$wall), "\n")})))
suppressMessages(trace("optimize_obj", where = ns, print = FALSE,
  exit = quote(if (inesc && !is.null(start_par)) cat(sprintf("  RUN from %s -> obj %.4f code %s par %s\n",
    paste(sprintf("%.4g", start_par), collapse = ","), returnValue()$objective,
    returnValue()$convergence, paste(sprintf("%.4g", returnValue()$par), collapse = ","))))))
suppressMessages(trace("nl_refit_held", where = ns, print = FALSE,
  exit = quote(if (inesc) { f <- returnValue()$fit; cat(sprintf("  REFIT ll %.4f code %s\n",
    if (is.null(f)) NA else -f$opt$objective, if (is.null(f)) NA else f$opt$convergence)) })))
suppressMessages(trace("nl_hole_se", where = ns, print = FALSE,
  exit = quote(cat(sprintf("  HOLE_SE %.4g span %.4g\n", returnValue(), ck$span)))))
suppressMessages(trace("nl_wall_rises", where = ns, print = FALSE,
  exit = quote(if (inesc) cat("  WALL_RISES", returnValue(), "\n"))))
suppressMessages(trace("nl_pole_walls", where = ns, print = FALSE,
  exit = quote(if (inesc) cat(sprintf("  WALLS at=%s n=%d %s\n", at, length(returnValue()),
    paste(vapply(returnValue(), function(w) sprintf("[%.4g,%.4g] dist %.3g gap %.3g mixed %s", w$lo, w$hi, w$dist, w$gap, isTRUE(w$mixed)), ""), collapse = " | "))))))
q <- tt(frm(f, data = d))
cat(sprintf("FINAL ll %.6f code %s warn %s msg %s coefs %s\n", llv(q), q$opt$convergence,
            wsum(q), msum(q), paste(sprintf("%.4g", q$estimates$beta), collapse = ",")))
