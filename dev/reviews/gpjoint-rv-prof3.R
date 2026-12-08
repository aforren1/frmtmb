# Reviewer of lane gpjoint: hunt for fits the 20-nat stop of the gp()
# profile start leaves short where 0.87.1's ladder (gp_profile_drop =
# Inf) found a higher point. Lane build only. Per row: the fit with an
# instrumented copy of gp_profile_relin() at drop = Inf, logging each
# step's value against the fit (d > 0 is above), each call apart. Where a
# direction read a step more than 20 below and then went on to a find,
# the fit is repeated at drop = 20 and both logLiks printed.
#   Rscript gpjoint-rv-prof3.R <classes comma> <seeds> <ns> [curves comma]
args <- commandArgs(TRUE)
classes <- strsplit(args[1], ",")[[1]]
seeds <- eval(parse(text = args[2]))
nns <- eval(parse(text = args[3]))
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM prof | frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real_prof <- ns$gp_profile_relin
real_drop <- ns$gp_profile_drop
stopifnot(real_drop == 20)
steplog <- character(0)
src <- deparse(real_prof)
i <- grep("o <- tryCatch(suppressWarnings(stats::nlminb(p[-at], ", src,
          fixed = TRUE)
j <- grep("if (f0 - o$objective > tol) {", src, fixed = TRUE)
k0 <- grep("best <- list(value = f0, par = NULL)", src, fixed = TRUE)
stopifnot(length(i) == 1L, length(j) == 1L, length(k0) == 1L)
src[k0] <- paste(src[k0], "; steplog <<- c(steplog, '|')")
src[j] <- paste("steplog <<- c(steplog, sprintf('%s%d:%.4f',",
                "if (dir > 0) 'u' else 'd', k, f0 - o$objective));", src[j])
cp <- eval(parse(text = src))
environment(cp) <- ns
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x),
               step = function(x) 2 * (x > 5) - 1,
               multi = function(x) sin(x) + 0.3 * sin(12 * x) + (x > 6))
mk <- function(cl, cn, n, seed) {
  set.seed(55000 + 41 * seed + n + 1000 * match(cl, all_classes))
  f <- curves[[cn]]
  x <- sort(round(runif(n, 0, 10), 4))
  z <- rnorm(n)
  x2 <- round(runif(n, 0, 10), 4)
  g <- factor(sample(c("a", "b"), n, TRUE))
  g8 <- factor(sample(letters[1:6], n, TRUE))
  fam <- gaussian()
  switch(cl,
    # heavy noise, varying with z
    gnoisy = { y <- f(x) + 0.4 * exp(0.6 * z) * rnorm(n)
               fo <- bf(y ~ gp(x), sigma ~ z) },
    # small n, low noise
    gsmall = { y <- f(x) + 0.05 * exp(0.5 * z) * rnorm(n)
               fo <- bf(y ~ gp(x), sigma ~ z) },
    # two fields with similar length scales
    gtwo = { y <- sin(2 * x) + sin(2.5 * x2) + 0.1 * exp(0.5 * z) * rnorm(n)
             fo <- bf(y ~ gp(x) + gp(x2), sigma ~ z) },
    gtwof = { y <- f(x) + 0.5 * cos(x2) + 0.1 * exp(0.5 * z) * rnorm(n)
              fo <- bf(y ~ gp(x) + gp(x2), sigma ~ z) },
    gby = { y <- f(x) * c(1, -1)[g] + 0.1 * exp(0.5 * z) * rnorm(n)
            fo <- bf(y ~ g + gp(x, by = g), sigma ~ z) },
    gre = { y <- f(x) + 0.1 * exp(rnorm(6, 0, 0.7))[g8] * rnorm(n)
            fo <- bf(y ~ gp(x), sigma ~ (1 | g8)) },
    lnorm = { y <- exp(f(x) / 2 + 0.2 * exp(0.5 * z) * rnorm(n))
              fo <- bf(y ~ gp(x), sigma ~ z); fam <- lognormal() },
    stud = { y <- f(x) + 0.1 * exp(0.5 * z) * rt(n, 4)
             fo <- bf(y ~ gp(x), sigma ~ z); fam <- student() },
    gam3 = { y <- rgamma(n, shape = 3 * exp(0.5 * z),
                         rate = 3 * exp(0.5 * z) / exp(f(x) / 2))
             fo <- bf(y ~ gp(x), shape ~ z); fam <- Gamma(link = "log") },
    nb = { y <- rnbinom(n, size = 5 * exp(0.5 * z), mu = exp(f(x) / 2 + 1.5))
           fo <- bf(y ~ gp(x), shape ~ z); fam <- negbinomial() },
    beta = { mu <- plogis(f(x) / 2)
             phi <- 20 * exp(0.5 * z)
             y <- rbeta(n, mu * phi, (1 - mu) * phi)
             y <- pmin(pmax(y, 1e-4), 1 - 1e-4)
             fo <- bf(y ~ gp(x), phi ~ z); fam <- Beta() },
    aniso = { y <- f(x) + 0.5 * cos(x2) + 0.1 * exp(0.5 * z) * rnorm(n)
              fo <- bf(y ~ gp(x, x2, iso = FALSE), sigma ~ z) },
    gx005 = { y <- f(x) + 0.005 * exp(0.7 * z) * rnorm(n)
              fo <- bf(y ~ gp(x), sigma ~ z) },
    gx01 = { y <- f(x) + 0.01 * exp(0.7 * z) * rnorm(n)
             fo <- bf(y ~ gp(x), sigma ~ z) },
    gbyx = { y <- f(x) * c(1, -1)[g] + 0.01 * exp(0.5 * z) * rnorm(n)
             fo <- bf(y ~ g + gp(x, by = g), sigma ~ z) },
    glow = { y <- f(x) + 0.02 * exp(0.7 * z) * rnorm(n)
             fo <- bf(y ~ gp(x), sigma ~ z) },
    gtwolow = { y <- f(x) + 0.5 * cos(x2) + 0.02 * exp(0.5 * z) * rnorm(n)
                fo <- bf(y ~ gp(x) + gp(x2), sigma ~ z) },
    gbylow = { y <- f(x) * c(1, -1)[g] + 0.02 * exp(0.5 * z) * rnorm(n)
               fo <- bf(y ~ g + gp(x, by = g), sigma ~ z) },
    gam50 = { y <- rgamma(n, shape = 50 * exp(0.5 * z),
                          rate = 50 * exp(0.5 * z) / exp(f(x) / 2))
              fo <- bf(y ~ gp(x), shape ~ z); fam <- Gamma(link = "log") })
  list(d = data.frame(x = x, x2 = x2, z = z, g = g, g8 = g8, y = y),
       fo = fo, fam = fam)
}
all_classes <- c("gnoisy", "gsmall", "gtwo", "gtwof", "gby", "gre", "lnorm",
                 "stud", "gam3", "nb", "beta", "aniso", "glow", "gtwolow",
                 "gbylow", "gam50", "gx005", "gx01", "gbyx")
fitq <- function(m, dr) {
  put("gp_profile_relin", cp)
  put("gp_profile_drop", dr)
  on.exit({
    put("gp_profile_relin", real_prof)
    put("gp_profile_drop", real_drop)
  })
  steplog <<- character(0)
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(
    tryCatch(frm(m$fo, data = m$d, family = m$fam), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    }, message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w), el = proc.time()[[3]] - t0,
       steps = steplog)
}
# per direction of each call: deepest step before the find, and whether
# it found
dirs <- function(steps) {
  out <- list()
  cur <- NULL
  for (s in steps) {
    if (s == "|") next
    dn <- substr(s, 1, 1)
    k <- as.integer(sub("^.(\\d+):.*", "\\1", s))
    v <- as.numeric(sub(".*:", "", s))
    if (k == 1L) { if (!is.null(cur)) out[[length(out) + 1L]] <- cur
                   cur <- list(dir = dn, v = numeric(0)) }
    cur$v <- c(cur$v, v)
  }
  if (!is.null(cur)) out[[length(out) + 1L]] <- cur
  out
}
llv <- function(f) if (inherits(f, "error")) NA_real_ else
  as.numeric(logLik(f))
cvs <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else names(curves)
for (cl in classes) for (seed in seeds) for (cn in cvs) {
  for (n in nns) {
    m <- tryCatch(mk(cl, cn, n, seed), error = function(e) NULL)
    if (is.null(m)) next
    a <- fitq(m, Inf)
    ds <- dirs(a$steps)
    found <- vapply(ds, function(d) any(d$v > 0), NA)
    dip <- vapply(ds, function(d) {
      v <- d$v
      w <- which(v > 0)
      pre <- if (length(w)) v[seq_len(w[1] - 1L)] else v
      if (length(pre)) min(pre) else 0
    }, 0)
    # the deepest dip before a find, over the directions that found
    dipf <- if (any(found)) min(dip[found]) else NA
    # directions a stop at 20 would cut before a find
    cut <- sum(found & dip < -20)
    cutnf <- sum(!found & dip < -20)
    txt <- sprintf("PROF %s %s %d %d | inf %.6f c%s [%s] %.2f | ndir %d found %d dipfound %s cut %d cutnofind %d",
                   cl, cn, n, seed, llv(a$fit),
                   if (inherits(a$fit, "error")) "E" else a$fit$opt$convergence,
                   paste(a$warn, collapse = ","), a$el, length(ds),
                   sum(found), format(dipf, digits = 5), cut, cutnf)
    if (cut > 0) {
      b <- fitq(m, 20)
      txt <- paste(txt, sprintf("| d20 %.6f c%s [%s] %.2f | diff %.6f",
                                llv(b$fit),
                                if (inherits(b$fit, "error")) "E" else b$fit$opt$convergence,
                                paste(b$warn, collapse = ","), b$el,
                                llv(a$fit) - llv(b$fit)))
    }
    cat(txt, "| steps", paste(a$steps, collapse = " "), "\n")
    flush.console()
  }
}
cat("PROF DONE\n")
