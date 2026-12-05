# Lane gpby (round of 2026-12-03), item 3: dev/reviews/gp-rv-cost3.R with this
# lane's libraries (GPBY_ARM=after puts wt-gpby-lib first). Unchanged otherwise.
# gp-rv-cost3.R: gp-rv-cost2.R with two changes: the copies keep their
# `early` flag (in gp-rv-cost2.R environment(f) <- ns dropped it, so on a
# step that read above the fit both copies stopped with no start), and an
# optional 4th arg filters rows ("curve:n:seed" comma list).
# Reviewer of lane gp, fix round 1: what the converged first ladder step
# costs, and whether a sound early exit saves it. Arms per row, order
# rotated row by row, one process:
#   real  - the build's gp_profile_relin()
#   copy  - an instrumented copy of it (same steps, same caps), which logs
#           each step's nlminb iterations and evaluations, whether the step
#           read above the fit, and at which evaluation it first did
#   early - the copy, but a step stops at its first evaluation above the fit
#           by more than the same tol and takes that point as the start
#   off   - gp_profile_applies() FALSE
# Per arm: logLik, code, warnings, wall; "prof" is the wall inside
# gp_profile_relin() (summed over its calls). Data: the gsigma rows of
# dev/gpstop-ng.R (seed 74000 + 31 seed + n), y ~ gp(x) with sigma ~ z
# ("gsigma"), sigma ~ s(z, k = 5) ("sz"), or Gamma(log) with shape ~ z
# ("gamma", data of gp-rv-scope.R). Args: class seeds (R expr) ns (R expr)
args <- commandArgs(TRUE)
cl <- args[1]
seeds <- eval(parse(text = args[2]))
nn <- eval(parse(text = args[3]))
only <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else NULL
.libPaths(c(if (identical(Sys.getenv("GPBY_ARM"), "after")) "C:/Users/adf44/source/r/rellib-r26" else "C:/Users/adf44/source/r/rellib-r25", "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real_prof <- ns$gp_profile_relin
real_app <- ns$gp_profile_applies
stopifnot(grepl("150L", paste(deparse(real_prof), collapse = " ")))
steplog <- character(0)
copy_prof <- function(early) {
  f <- function(obj, frame, par) {
    pl <- obj$env$parList(par)
    p0 <- outer_from_template(pl, obj, frame)
    if (is.null(p0) || !isTRUE(all.equal(unname(p0), unname(par), tolerance = 1e-12))) return(NULL)
    keys <- gp_mean_relin_keys(frame)
    bks <- Filter(function(bk) {
      identical(bk[["covstruct"]], "gp") && gp_block_lp(bk, frame) %in% keys
    }, frame[["re_blocks"]] %||% list())
    li <- unlist(lapply(bks, function(bk) bk[["theta_idx"]][-1L]))
    if (!length(li)) return(NULL)
    room <- min(vapply(bks, function(bk) {
      D <- sqrt(Reduce(`+`, bk[["aux_D2"]])); D[D <= 0] <- Inf
      nn <- stats::median(apply(D, 1L, min))
      th <- as.numeric(pl[["theta"]])[bk[["theta_idx"]][-1L]]
      if (!is.finite(nn)) return(0)
      min(th) - log(gp_relin_ls_min * nn)
    }, 0))
    pl2 <- pl; pl2[["theta"]][li] <- pl2[["theta"]][li] + 1
    p2 <- outer_from_template(pl2, obj, frame)
    if (is.null(p2)) return(NULL)
    at <- which(p2 != p0)
    if (length(at) != length(li) || length(at) >= length(par)) return(NULL)
    f0 <- tryCatch(obj$fn(par), error = function(e) NA_real_)
    if (!isTRUE(is.finite(f0))) return(NULL)
    best <- list(value = f0, par = NULL)
    tol <- 1e-10 * max(1, abs(f0))
    st <- log(gp_profile_step)
    n_down <- max(0L, floor(room / st))
    for (dir in c(1, -1)) {
      p <- par
      for (k in seq_len(if (dir > 0) gp_profile_up else n_down)) {
        p[at] <- p[at] + dir * st
        nev <- 0L; first_above <- NA_integer_
        fn <- function(q) {
          pp <- p; pp[-at] <- q
          v <- tryCatch(obj$fn(pp), error = function(e) NaN)
          nev <<- nev + 1L
          if (is.finite(v) && f0 - v > tol && is.na(first_above)) {
            first_above <<- nev
            if (early) stop(structure(class = c("gp_above", "condition"),
                                      list(message = "above", call = NULL, q = q, v = v)))
          }
          if (is.finite(v)) v else NaN
        }
        gr <- function(q) {
          pp <- p; pp[-at] <- q
          g <- tryCatch(obj$gr(pp), error = function(e) NULL)
          if (is.null(g)) rep(NaN, length(q)) else as.numeric(g)[-at]
        }
        it <- if (k == 1L) 150L else gp_profile_iter
        ctl <- list(iter.max = it, eval.max = 2L * it)
        o <- tryCatch(suppressWarnings(stats::nlminb(p[-at], fn, gr, control = ctl)),
                      gp_above = function(c) list(par = c$q, objective = c$v, iterations = NA),
                      error = function(e) NULL)
        steplog <<- c(steplog, sprintf("%s%d:it%s/ev%d/ab%s", if (dir > 0) "u" else "d", k,
                                       if (is.null(o)) "NA" else o$iterations, nev,
                                       first_above))
        if (is.null(o) || !isTRUE(is.finite(o$objective))) break
        p[-at] <- o$par
        if (f0 - o$objective > tol) {
          if (o$objective < best$value) best <- list(value = o$objective, par = p)
          break
        }
      }
    }
    best$par
  }
  e <- new.env(parent = ns); e$early <- early
  environment(f) <- e
  f
}
proft <- 0
timed <- function(g) function(obj, frame, par) {
  t0 <- proc.time()[[3]]; on.exit(proft <<- proft + proc.time()[[3]] - t0)
  g(obj, frame, par)
}
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = w)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x), step = function(x) 2 * (x > 5) - 1)
arms0 <- c("real", "copy", "early", "off")
row <- 0L
for (seed in seeds) for (cn in names(curves)) for (n in nn) {
  if (!is.null(only) && !paste(cn, n, seed, sep = ":") %in% only) next
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  z <- rnorm(n); e <- 0.02 * rnorm(n); f <- curves[[cn]]
  if (cl == "gamma") {
    d <- data.frame(x = x, z = z, y = rgamma(n, 400, 400 / exp(f(x) / 2)))
    fo <- bf(y ~ gp(x), shape ~ z); fam <- Gamma(link = "log")
  } else {
    d <- data.frame(x = x, z = z, y = f(x) + e)
    fo <- if (cl == "sz") bf(y ~ gp(x), sigma ~ s(z, k = 5)) else bf(y ~ gp(x), sigma ~ z)
    fam <- gaussian()
  }
  row <- row + 1L
  arms <- arms0[(seq_along(arms0) + row - 2L) %% 4L + 1L]
  res <- list()
  for (a in arms) {
    put("gp_profile_relin", timed(switch(a, real = real_prof, copy = copy_prof(FALSE),
                                         early = copy_prof(TRUE), off = real_prof)))
    if (a == "off") put("gp_profile_applies", function(frame) FALSE)
    proft <- 0; steplog <- character(0)
    t0 <- proc.time()[[3]]
    q <- fitq(fo, data = d, family = fam)
    el <- proc.time()[[3]] - t0
    put("gp_profile_relin", real_prof); put("gp_profile_applies", real_app)
    res[[a]] <- list(q = q, el = el, prof = proft, steps = steplog)
  }
  ll <- vapply(arms0, function(a) {
    f <- res[[a]]$q$fit; if (inherits(f, "error")) NA_real_ else as.numeric(logLik(f))
  }, 0)
  cat(sprintf(paste("COST2 %s %s %d %d | ll real %.6f copy %.6f early %.6f off %.6f",
                    "| copy==real %d | wall real %.2f copy %.2f early %.2f off %.2f",
                    "| prof real %.2f early %.2f | w real [%s] early [%s] | steps %s | esteps %s\n"),
              cl, cn, n, seed, ll[1], ll[2], ll[3], ll[4],
              identical(res$copy$q$fit$opt$par, res$real$q$fit$opt$par),
              res$real$el, res$copy$el, res$early$el, res$off$el,
              res$real$prof, res$early$prof,
              paste(res$real$q$warn, collapse = ","), paste(res$early$q$warn, collapse = ","),
              paste(res$copy$steps, collapse = " "), paste(res$early$steps, collapse = " ")))
  flush.console()
}
cat("DONE\n")
