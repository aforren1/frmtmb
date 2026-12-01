# Lane nlpole: the error of a gap start in dev/nlpole-loose.R.
source("dev/nlpole-common.R")
set.seed(931); x <- runif(400, 0, 3); x <- x[abs(x - 1.3) > 0.5][1:50]
d <- data.frame(x = x, y = 0.2 / (x - 1.3) + rnorm(50, 0, 1.5))
q <- tt(frm(band_form, data = d, start = list(beta = c(0, -1)),
            control = frmtmb_control(nl_starts = FALSE, se = FALSE)))
print(q$msg)
q <- tt(frm(band_form, data = d, start = list(beta = c(0, -1)),
            control = frmtmb_control(nl_starts = FALSE)))
print(if (iserr(q)) q$msg else llv(q))
