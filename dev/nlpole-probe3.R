# Lane nlpole: why loose seed 4 (release review's loose design) moved
# from -88.974 to -88.338: the starts nl_pole_escape() made, the walls'
# holes and jumps, and where the kept run began.
source("dev/nlpole-common.R")
pole <- 1.3
s <- as.integer(Sys.getenv("SEED", "4"))
set.seed(930 + s)
x <- runif(400, 0, 3)
x <- x[abs(x - pole) > 0.5][1:50]
d <- data.frame(x = x, y = 0.2 / (x - pole) + rnorm(50, 0, 1.5))
suppressMessages(trace("nl_pole_escape", exit = quote({
  if (exists("starts", inherits = FALSE)) {
    for (i in seq_along(starts)) {
      ck <- checks[[i]]
      cat(sprintf("START %d kind %s v %.5f from %s lo %s hi %s\n", i,
                  ck$kind, starts[[i]]$v,
                  if (is.null(starts[[i]]$from)) "fit" else "cold",
                  format(ck$lo %||% NA), format(ck$hi %||% NA)))
    }
  }
  rv <- returnValue()
  if (!is.null(rv$fit)) {
    cat("KEPT", rv$where$kind, rv$where$lo, rv$where$hi, "ll", rv$ll1, "\n")
  }
}), print = FALSE, where = ns))
r <- tt(frm(band_form, data = d))
cat(sprintf("FIT ll %.6f b %.5f code %d msg %s\n", llv(r),
            r$estimates$beta[2], r$opt$convergence, msum(r)))
lp <- Filter(function(q) !is.null(q$nl_body), r$frame$linpreds)[[1L]]
off <- tt(frm(band_form, data = d, control = frmtmb_control(nl_starts = FALSE)))
wl <- ns$nl_pole_walls(off$frame, lp, off$estimates, "beta", 2L,
                       ns$nl_denoms(lp$nl_body), d$y)
str(wl)
