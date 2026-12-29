# The parts of the exact gp() start code, each off in turn on generated gp()
# models where that part acts. The scan as a whole stays (prune-tests.R);
# this asks which of its parts the maximum needs, on the defaults.
#   Rscript dev/prune-gp.R <lib> <out> <shard> <shards>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
put <- function(p, f) { unlockBinding(p, ns); assign(p, f, ns); lockBinding(p, ns) }
some <- function(rv) length(rv) > 0L
parts <- list(
  second = list(fns = "gp_second_descent", off = quote(opt), act = function(rv) !is.null(rv$gp_second)),
  relin = list(fns = c("gp_relin_start", "gp_hsgp_relin"), off = quote(NULL), act = some),
  profile = list(fns = "gp_profile_applies", off = quote(FALSE), act = isTRUE),
  joint = list(fns = "gp_marginal_joint_max", off = quote(list()), act = some),
  ar = list(fns = "gp_marginal_ar", off = quote(if (length(frame[["autocor"]])) FALSE), act = is.list),
  body = list(fns = "gp_body_start", off = quote(NULL), act = some),
  working = list(fns = "gp_start_working", off = quote(NULL), act = some),
  marginal = list(fns = "gp_marginal_max", off = quote(NULL), act = some),
  units = list(fns = "gp_start_scan_units", off = quote(obj), act = some),
  polish = list(fns = "gp_marginal_polish", off = quote(out), act = some),
  alts = list(fns = "gp_marginal_alts", off = quote(list()), act = some))
acts <- new.env()
orig <- list()
for (p in names(parts)) for (f in parts[[p]]$fns) {
  g <- orig[[f]] <- get(f, envir = ns)
  see <- local({ p <- p; function(rv) if (isTRUE(tryCatch(parts[[p]]$act(rv), error = function(e) FALSE))) acts[[p]] <- TRUE })
  body(g) <- bquote({ on.exit(.(see)(returnValue(NULL)), add = TRUE); .(body(g)) })
  put(f, g)
}
watched <- mget(names(orig), envir = ns)
fit1 <- function(call) {
  w <- character(0); t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(call(), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  e <- inherits(f, "error")
  list(obj = if (e) NA else f$opt$objective, err = if (e) substr(gsub("[\t\n]", " ", conditionMessage(f)), 1, 80) else "",
       w = paste(sort(unique(w)), collapse = ";"), sec = proc.time()[[3]] - t0)
}
g <- expand.grid(form = c("gau", "by", "sigz", "bysigz", "ri", "pois", "bern", "gamma", "ar", "nl", "hsgp", "hbypois", "twod", "poisri"),
  curve = c("smooth", "step", "two", "trend"), n = c(40, 80), seed = 1:3, stringsAsFactors = FALSE)
mk <- function(r) function() {
  n <- r$n; set.seed(81000 + 31 * r$seed + n)
  x <- sort(round(runif(n, 0, 10), 4)); x2 <- round(runif(n, 0, 10), 4); z <- rnorm(n)
  h <- factor(sample(c("a", "b"), n, TRUE)); k <- factor(rep_len(1:8, n)); t <- seq_len(n)
  f <- switch(r$curve, smooth = sin(x), step = 2 * (x > 5) - 1, two = sin(x) + 0.4 * sin(10 * x), trend = exp(0.25 * x) / 4 + 0.2 * sin(3 * x))
  u <- rnorm(8, 0, 0.5)[k]; e <- rnorm(n)
  d <- data.frame(x, x2, z, h, k, t)
  co <- function(fo, fam = gaussian()) frm(fo, data = d, family = fam)
  switch(r$form,
    gau = { d$y <- f + 0.1 * e; co(y ~ gp(x)) },
    by = { d$y <- f * (h == "a") + 0.1 * e; co(y ~ h + gp(x, by = h)) },
    sigz = { d$y <- f + 0.1 * exp(0.5 * z) * e; co(bf(y ~ gp(x), sigma ~ z)) },
    bysigz = { d$y <- f + 0.05 * e; co(bf(y ~ h + gp(x, by = h), sigma ~ z)) },
    ri = { d$y <- f + u + 0.2 * e; co(y ~ gp(x) + (1 | k)) },
    pois = { d$y <- rpois(n, exp(f / 2 + 1)); co(y ~ gp(x), poisson()) },
    bern = { d$y <- rbinom(n, 1, plogis(2 * f)); co(y ~ gp(x), bernoulli()) },
    gamma = { d$y <- rgamma(n, 5, 5 / exp(f / 2)); co(y ~ gp(x), Gamma("log")) },
    ar = { d$y <- f + 0.3 * as.numeric(stats::filter(e, 0.6, "recursive")); co(y ~ gp(x) + ar(time = t)) },
    nl = { d$y <- (2 + f) * exp(0.3 * z) + 0.2 * e; co(bf(y ~ a * exp(b * z), a ~ gp(x), b ~ 1, nl = TRUE)) },
    hsgp = { d$y <- rpois(n, exp(f / 2 + 1)); co(y ~ gp(x, k = 10), poisson()) },
    hbypois = { d$y <- rpois(n, exp(f / 2 + 0.5 * cos(x2) + 1)); co(y ~ h + gp(x, by = h) + gp(x2, k = 10), poisson()) },
    twod = { d$y <- f + cos(x2) + 0.2 * e; co(y ~ gp(x, x2, iso = FALSE)) },
    poisri = { d$y <- rpois(n, exp(f / 2 + 1 + u)); co(y ~ z + gp(x) + (1 | k), poisson()) })
}
out <- list()
for (i in which(seq_len(nrow(g)) %% as.integer(a[4]) == as.integer(a[3]))) {
  r <- g[i, ]; call <- mk(r)
  rm(list = ls(acts), envir = acts)
  on <- fit1(call)
  for (p in ls(acts)) {
    for (f in parts[[p]]$fns) { q <- orig[[f]]; body(q) <- parts[[p]]$off; put(f, q) }
    off <- fit1(call)
    for (f in parts[[p]]$fns) put(f, watched[[f]])
    out[[length(out) + 1L]] <- data.frame(r, part = p, on = on$obj, off = off$obj, err_on = on$err, err_off = off$err,
      w_on = on$w, w_off = off$w, sec_on = on$sec, sec_off = off$sec)
  }
  if (nzchar(on$err)) cat("ERR", unlist(r), on$err, "\n")
}
write.table(do.call(rbind, out), paste0(a[2], "-", a[3], ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("GPSWEEP done rows", length(out), "\n")
