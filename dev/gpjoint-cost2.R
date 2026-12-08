# Lane gpjoint, item 3: dev/gpjoint-cost.R with a third arm, for the
# build that stops a ladder's direction far below the fit
# (gp_profile_drop). Arms per row, order rotated row by row, one process:
#   copy    an instrumented copy of the build's gp_profile_relin()
#   nodrop  the same with gp_profile_drop = Inf: the ladder of 0.87.1
#   off     gp_profile_applies() FALSE
# Per step: direction and number, nlminb iterations and evaluations, and
# the step's value against the fit's (f0 - value: positive is above).
# Data: seed 74000 + 31 seed + n; "gsigma" y ~ gp(x), sigma ~ z; "sz" the
# same with sigma ~ s(z, k = 5); "gamma" Gamma(log), shape ~ z.
#   Rscript dev/gpjoint-cost2.R lane <class> <seeds> <ns>
args <- commandArgs(TRUE)
arm <- args[1]
cl <- args[2]
seeds <- eval(parse(text = args[3]))
nn <- eval(parse(text = args[4]))
libs <- switch(arm,
  base = "C:/Users/adf44/source/r/rellib-r27",
  lane = c("C:/Users/adf44/source/r/wt-gpjoint-lib",
           "C:/Users/adf44/source/r/rellib-r27"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| class", cl, "\n")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real_prof <- ns$gp_profile_relin
real_app <- ns$gp_profile_applies
steplog <- character(0)
proft <- 0
# the build's function with a hook around each step's nlminb
copy_prof <- function() {
  src <- deparse(real_prof)
  i <- grep("o <- tryCatch(suppressWarnings(stats::nlminb(p[-at], ",
            src, fixed = TRUE)
  stopifnot(length(i) == 1L)
  j <- grep("if (f0 - o$objective > tol) {", src, fixed = TRUE)
  stopifnot(length(j) == 1L)
  src[i] <- paste("nev <- 0L; fn0 <- fn; fn <- function(q) {",
                  "nev <<- nev + 1L; fn0(q) };", src[i])
  src[j] <- paste("steplog <<- c(steplog, sprintf('%s%d:it%s/ev%d/d%.4f',",
                  "if (dir > 0) 'u' else 'd', k, o$iterations, nev,",
                  "f0 - o$objective));", src[j])
  f <- eval(parse(text = src))
  environment(f) <- ns
  f
}
cp <- copy_prof()
timed <- function(g) function(obj, frame, par) {
  t0 <- proc.time()[[3]]
  on.exit(proft <<- proft + proc.time()[[3]] - t0)
  g(obj, frame, par)
}
environment(timed) <- globalenv()
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w))
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x),
               step = function(x) 2 * (x > 5) - 1)
arms0 <- c("copy", "nodrop", "off")
real_drop <- ns$gp_profile_drop
row <- 0L
for (seed in seeds) for (cn in names(curves)) for (n in nn) {
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  z <- rnorm(n)
  e <- 0.02 * rnorm(n)
  f <- curves[[cn]]
  if (cl == "gamma") {
    d <- data.frame(x = x, z = z, y = rgamma(n, 400, 400 / exp(f(x) / 2)))
    fo <- bf(y ~ gp(x), shape ~ z)
    fam <- Gamma(link = "log")
  } else {
    d <- data.frame(x = x, z = z, y = f(x) + e)
    fo <- if (cl == "sz") bf(y ~ gp(x), sigma ~ s(z, k = 5)) else
      bf(y ~ gp(x), sigma ~ z)
    fam <- gaussian()
  }
  row <- row + 1L
  arms <- arms0[(seq_along(arms0) + row - 2L) %% 3L + 1L]
  res <- list()
  for (a in arms) {
    put("gp_profile_relin", timed(cp))
    if (a == "off") put("gp_profile_applies", function(frame) FALSE)
    if (a == "nodrop") put("gp_profile_drop", Inf)
    proft <- 0
    steplog <- character(0)
    t0 <- proc.time()[[3]]
    q <- fitq(fo, data = d, family = fam)
    el <- proc.time()[[3]] - t0
    put("gp_profile_relin", real_prof)
    put("gp_profile_applies", real_app)
    put("gp_profile_drop", real_drop)
    res[[a]] <- list(q = q, el = el, prof = proft, steps = steplog)
  }
  ll <- vapply(arms0, function(a) {
    f <- res[[a]]$q$fit
    if (inherits(f, "error")) NA_real_ else as.numeric(logLik(f))
  }, 0)
  ww <- function(a) paste(res[[a]]$q$warn, collapse = ",")
  cat(sprintf(paste("COST2 %s %s %d %d | ll copy %.6f nodrop %.6f off %.6f |",
                    "wall copy %.2f nodrop %.2f off %.2f | prof copy %.2f",
                    "nodrop %.2f | w copy [%s] nodrop [%s] off [%s] |",
                    "steps %s | nsteps %s\n"),
              cl, cn, n, seed, ll[1], ll[2], ll[3], res$copy$el,
              res$nodrop$el, res$off$el, res$copy$prof, res$nodrop$prof,
              ww("copy"), ww("nodrop"), ww("off"),
              paste(res$copy$steps, collapse = " "),
              paste(res$nodrop$steps, collapse = " ")))
  flush.console()
}
cat("COST DONE\n")
