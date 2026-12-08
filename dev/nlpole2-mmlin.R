# Lane nlpole2: lane nlstop2's limit row fn_mmlin n 50 seed 5 with
# `start` at the truth (Vm 1, K 1), where the lane's build adds
# frmtmb_nl_pole. What the escape's runs reached (start, end, objective,
# code, and the keep checks), the warning's text, what frm() returned,
# and fits from the far run's end and from the default start.
source("dev/nlpole2-common.R")
set.seed(5)
n <- 50
d <- data.frame(x = runif(n, 0, 1))
d$y <- 0.5 * d$x + rnorm(n, 0, 0.2)
fm <- bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE)
cat("walls: K = -x, from", -max(d$x), "to", -min(d$x), "\n")
suppressMessages(trace("optimize_obj", where = ns, print = FALSE,
  tracer = quote(if (!is.null(start_par)) {
    cat("RUN from", sprintf("%.6g", start_par), "\n")
  }),
  exit = quote(cat("   -> par", sprintf("%.6g", returnValue()$par),
                   "objective", sprintf("%.6f", returnValue()$objective),
                   "code", returnValue()$convergence, "\n"))))
suppressMessages(trace("nl_pole_escape", where = ns, print = FALSE,
  exit = quote({
    rv <- returnValue()
    cat("ESCAPE returns fit", !is.null(rv$fit), "ll0",
        sprintf("%.6f", rv$ll0 %||% NA), "ll1",
        sprintf("%.6f", rv$ll1 %||% NA), "kind", rv$where$kind %||% "-",
        "\n")
    if (!is.null(rv$fit)) {
      cat("   escape fit K", sprintf("%.6g", rv$fit$estimates$beta),
          "code", rv$fit$opt$convergence, "\n")
    }
  })))
r <- tt(frm(fm, data = d, start = list(beta = c(1, 1))))
cat(sprintf("RETURNED ll %.6f code %s beta %s\n", llv(r), r$opt$convergence,
            paste(sprintf("%.6g", r$estimates$beta), collapse = " ")))
for (m in attr(r, "m")) cat("MSG", m, "\n")
for (w in attr(r, "w")) cat("WARN", w, "\n")
untrace("optimize_obj", where = ns)
untrace("nl_pole_escape", where = ns)
q <- tt(frm(fm, data = d))
cat(sprintf("DEFAULT ll %.6f code %s beta %s warn %s msg %s\n", llv(q),
            q$opt$convergence,
            paste(sprintf("%.6g", q$estimates$beta), collapse = " "),
            wsum(q), msum(q)))
