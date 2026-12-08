# Lane nlpole2: each new assertion on 20 roundings of the response,
# y * (1 + 2e-15 k), k = 1..20: the default fit against the fit from the
# pole (nl_starts off), as the tests read it (|ll - ll_ref| < 1e-6 gap),
# and the message class.
#   exp   a / (exp(b) - x), hole 0.3, seed 1
#   cube  a / (b^3 + x^3), hole 0.3, seed 2
#   log   a / (log(b) - x), hole 0.3, seed 2
#   two   a / ((x + b)(x + c)), seed 1 (the ridge-first chain)
#   past  binomial Vm * xp / (K + xp), seed 9001
# NLPOLE2_ARM=before|after Rscript dev/nlpole2-ulp.R <designs> <k range>
args <- commandArgs(trailingOnly = TRUE)
des <- if (length(args)) strsplit(args[1], ",")[[1]] else
  c("exp", "cube", "log", "two", "past")
ks <- if (length(args) > 1) eval(parse(text = args[2])) else 1:20
source("dev/rel088-kt/nlpole2-nlpole2-common.R")
ctl <- frmtmb_control(nl_starts = FALSE)
q <- function(expr) suppressWarnings(suppressMessages(expr))
data_of <- function(de) {
  if (de == "exp") {
    set.seed(1); x <- runif(400, 0.05, 4); x <- x[abs(x - 2) > 0.3]
    return(list(d = data.frame(x = x, y = 1 / (2 - x) +
                                 rnorm(length(x), 0, 0.2)),
                f = bf(y ~ a / (exp(b) - x), a + b ~ 1, nl = TRUE),
                st = c(1, log(2)), fam = gaussian()))
  }
  if (de == "cube") {
    set.seed(2); x <- runif(400, -4, 4); x <- x[abs(x + 2) > 0.3]
    return(list(d = data.frame(x = x, y = 1 / (8 + x^3) +
                                 rnorm(length(x), 0, 0.2)),
                f = bf(y ~ a / (b^3 + x^3), a + b ~ 1, nl = TRUE),
                st = c(1, 2), fam = gaussian()))
  }
  if (de == "log") {
    set.seed(2); x <- runif(400, -1, 2); x <- x[abs(x - log(2)) > 0.3]
    return(list(d = data.frame(x = x, y = 1 / (log(2) - x) +
                                 rnorm(length(x), 0, 0.2)),
                f = bf(y ~ a / (log(b) - x), a + b ~ 1, nl = TRUE),
                st = c(1, 2), fam = gaussian()))
  }
  if (de == "two") {
    set.seed(1); x <- runif(400, 0, 4)
    x <- x[abs(x - 1) > 0.25 & abs(x - 3) > 0.25]
    return(list(d = data.frame(x = x, y = 1 / ((x - 1) * (x - 3)) +
                                 rnorm(length(x), 0, 0.2)),
                f = bf(y ~ a / ((x + b) * (x + c)), a + b + c ~ 1, nl = TRUE),
                st = c(1, -1, -3), fam = gaussian()))
  }
  set.seed(9001); xp <- runif(200, 0.1, 5)
  d <- data.frame(xp = xp, nt = 10L)
  d$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
  list(d = d, f = bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1,
                     nl = TRUE), st = c(0, -7.5), fam = binomial(), int = TRUE)
}
for (de in des) {
  z <- data_of(de)
  ok <- 0L; cls <- 0L; worst <- 0
  for (k in ks) {
    dk <- z$d
    # an integer response cannot be moved by ulps: move the covariate
    if (isTRUE(z$int)) dk$xp <- dk$xp * (1 + 2e-15 * k) else
      dk$y <- dk$y * (1 + 2e-15 * k)
    r <- tt(frm(z$f, family = z$fam, data = dk))
    ref <- q(frm(z$f, family = z$fam, data = dk, control = ctl,
                 start = list(beta = z$st)))
    off <- q(frm(z$f, family = z$fam, data = dk, control = ctl))
    gap <- llv(ref) - llv(off)
    rel <- abs(llv(r) - llv(ref)) / gap
    worst <- max(worst, rel)
    ok <- ok + isTRUE(gap > 0 && rel < 1e-6)
    cls <- cls + ("frmtmb_nl_pole_start" %in% attr(r, "mc"))
    cat(sprintf("ULP %s k %d | ll %.8f ref %.8f gap %.3f rel %.2e warn %s msg %s\n",
                de, k, llv(r), llv(ref), gap, rel, wsum(r), msum(r)))
  }
  cat(sprintf("ULPSUM %s | reach %d of %d | message %d of %d | worst rel %.2e\n",
              de, ok, length(ks), cls, length(ks), worst))
}
cat("DONE\n")
