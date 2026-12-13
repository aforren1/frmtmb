# Lane dcert (design round d089), punch round 1: own reproductions of the
# three silencing cases before they are filed.
#
# R1  separation with a non-zero optimizer code: the boundary message of a
#     parameter the separation does not name is lost (se_explained is set
#     from any check_convergence() warning). Own data: the first seed of
#     2027 to 2046 whose default fit ends with the group sd at its
#     boundary. Arm "code 9" is the same nlminb run reported with nlminb's
#     code-9 message, as a BLAS-dependent stop would be.
# R2  nonlinear alias: the flat-direction warning removes the boundary
#     message of a group sd it does not name. Own data: the first seed of
#     77 to 96 whose control fit (no alias) gets the boundary message;
#     then 20 ulp draws of x for the alias model and its control.
# R3  frmtmb.latent::hmm_starts() refits under suppressWarnings() and
#     suppressMessages(): a condition the winning refit raises does not
#     reach the caller. Fixture: probe D4 of frmtmb.latent's
#     test-hmm-starts.R (a cold start that stops on a lower optimum),
#     with one grouping term of true variance 0 added to the first state
#     mean, so every fit of it can end with a group sd at its boundary.
#
# Run from the worktree root:  Rscript dev/dcert-repro.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.latent)
})
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
cat("frmtmb.latent", format(packageVersion("frmtmb.latent")),
    find.package("frmtmb.latent"), "\n")

grab <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(expr,
    warning = function(x) {
      w[[length(w) + 1L]] <<- x; invokeRestart("muffleWarning")
    },
    message = function(x) {
      m[[length(m) + 1L]] <<- x; invokeRestart("muffleMessage")
    })
  list(value = v, w = w, m = m)
}
cls <- function(L) paste(vapply(L, function(x) class(x)[1L], ""),
                         collapse = ",")
said <- function(r) paste0("w=[", cls(r$w), "] m=[", cls(r$m), "]")
lost_of <- function(f) {
  an <- f$cache$se_fit_an %||% f$cache$se_analysis
  l <- an$lost
  if (!length(l)) return("none")
  paste(sort(unique(unname(l))), collapse = "/")
}
code9 <- function(par, fn, gr, lower, upper, control) {
  o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper,
                     control = list(iter.max = 1000, eval.max = 2000))
  list(par = o$par, objective = o$objective, convergence = 1L,
       message = "function evaluation limit reached without convergence (9)")
}
has_boundary <- function(r) {
  any(vapply(r$m, inherits, NA, "frmtmb_boundary_fit"))
}

## ---- R1 -----------------------------------------------------------------
mk1 <- function(seed) {
  set.seed(seed)
  n <- 400
  d <- data.frame(x = rnorm(n), k = rbinom(n, 1, 0.25),
                  g = factor(sample(1:20, n, TRUE)))
  d$y <- ifelse(d$k == 1, 1L, rbinom(n, 1, plogis(0.2 + 0.6 * d$x)))
  d
}
f1 <- y ~ k + x + (1 | g)
cat("\n== R1 separation + group sd at 0\n")
seed1 <- NA
for (s in 2027:2046) {
  r <- grab(frm(f1, data = mk1(s), family = bernoulli()))
  cat("seed", s, said(r), "\n")
  if (has_boundary(r)) { seed1 <- s; break }
}
cat("R1 seed:", seed1, "\n")
if (!is.na(seed1)) {
  d1 <- mk1(seed1)
  for (arm in c("default", "code 9")) {
    ctl <- if (arm == "default") frmtmb_control(restarts = 0) else
      frmtmb_control(optimizer = code9, restarts = 0)
    r <- grab(frm(f1, data = d1, family = bernoulli(), control = ctl))
    f <- r$value
    cat(sprintf("%-8s code=%s obj=%.12g se_explained=%s %s lost=%s\n",
                arm, f$opt$convergence, f$opt$objective,
                format(f$cache$se_explained), said(r), lost_of(f)))
  }
  t1 <- character(0)
  t9 <- character(0)
  for (k in 1:20) {
    dk <- d1
    dk$x <- d1$x * (1 + 2e-15 * k)
    r <- grab(frm(f1, data = dk, family = bernoulli()))
    t1 <- c(t1, paste0("code=", r$value$opt$convergence, " ", said(r)))
    r9 <- grab(frm(f1, data = dk, family = bernoulli(),
                   control = frmtmb_control(optimizer = code9,
                                            restarts = 0)))
    t9 <- c(t9, paste0("code=", r9$value$opt$convergence, " ", said(r9)))
  }
  cat("R1 default optimizer, 20 ulp draws of x:\n"); print(table(t1))
  cat("R1 code-9 report of the same run, 20 ulp draws:\n"); print(table(t9))
}

## ---- R2 -----------------------------------------------------------------
mk2 <- function(seed) {
  set.seed(seed)
  n <- 240
  d <- data.frame(x = runif(n, -1, 1), g = factor(sample(1:15, n, TRUE)))
  d$y <- 2 - 0.7 * d$x + rnorm(n, 0, 0.4)
  d
}
fA <- bf(y ~ a + b + c * x, a ~ 1 + (1 | g), b + c ~ 1, nl = TRUE)
fC <- bf(y ~ a + c * x, a ~ 1 + (1 | g), c ~ 1, nl = TRUE)
cat("\n== R2 nonlinear alias + group sd at 0\n")
seed2 <- NA
for (s in 77:96) {
  r <- grab(frm(fC, data = mk2(s)))
  cat("seed", s, "control", said(r), "\n")
  if (has_boundary(r)) { seed2 <- s; break }
}
cat("R2 seed:", seed2, "\n")
if (!is.na(seed2)) {
  d2 <- mk2(seed2)
  tA <- tC <- character(0)
  for (k in 1:20) {
    dk <- d2
    dk$x <- d2$x * (1 + 2e-15 * k)
    rA <- grab(frm(fA, data = dk))
    rC <- grab(frm(fC, data = dk))
    tA <- c(tA, paste0(said(rA), " se_explained=",
                       format(rA$value$cache$se_explained), " lost=",
                       lost_of(rA$value)))
    tC <- c(tC, said(rC))
    if (k == 1L) {
      cat(sprintf("alias   obj=%.10g\ncontrol obj=%.10g\n",
                  rA$value$opt$objective, rC$value$opt$objective))
      if (length(rA$w)) {
        cat("alias warning class:", paste(class(rA$w[[1L]]), collapse = ","),
            "\n  text:", substr(conditionMessage(rA$w[[1L]]), 1L, 160L), "\n")
      }
    }
  }
  cat("alias model, 20 ulp draws:\n"); print(table(tA))
  cat("control model, 20 ulp draws:\n"); print(table(tC))
}

## ---- R3 -----------------------------------------------------------------
cat("\n== R3 hmm_starts() and the winning refit's conditions\n")
d4_data <- function() {
  # probe D4 of test-hmm-starts.R, as written there
  set.seed(2026)
  K <- 2L
  N <- 25L
  Tg <- 30L
  G <- matrix(c(0.85, 0.15, 0.20, 0.80), 2, 2, byrow = TRUE)
  mu <- c(0, 3)
  sg <- c(0.6, 0.6)
  sd_b <- c(0.7, 0.5)
  stat <- local({
    A <- rbind(t(diag(K) - G), 1)
    drop(qr.solve(A, c(rep(0, K), 1)))
  })
  b <- cbind(stats::rnorm(N, 0, sd_b[1L]), stats::rnorm(N, 0, sd_b[2L]))
  d <- do.call(rbind, lapply(seq_len(N), function(g) {
    s <- integer(Tg)
    s[1L] <- sample.int(K, 1L, prob = stat)
    for (t in seq_len(Tg - 1L)) {
      s[t + 1L] <- sample.int(K, 1L, prob = G[s[t], ])
    }
    data.frame(ID = g, t = seq_len(Tg),
               y = stats::rnorm(Tg, mu[s] + b[g, s], sg[s]))
  }))
  d$gf <- factor(d$ID)
  d
}
d3 <- d4_data()
set.seed(99)
d3$h <- factor(sample(1:12, nrow(d3), TRUE))
fam3 <- hmm(K = 2, gaussian(), time = t, group = ID, init = "stationary")
for (form in c("d4", "d4 + (1 | h)")) {
  fo <- if (form == "d4") {
    bf(y ~ 1 + (1 | gf), mu2 ~ 1 + (1 | gf))
  } else {
    bf(y ~ 1 + (1 | gf) + (1 | h), mu2 ~ 1 + (1 | gf))
  }
  r0 <- grab(frm(fo, family = fam3, data = d3))
  fit3 <- r0$value
  cat("\n--", form, "\noriginal fit:", said(r0), " logLik",
      format(as.numeric(logLik(fit3)), digits = 10), "\n")
  rs <- grab(hmm_starts(fit3, n = 6, jitter = 2, seed = 4101))
  ms <- rs$value
  cat("hmm_starts() call:", said(rs), "\n")
  print(ms$table[, c("start", "logLik", "grad_rel", "status")])
  won <- !identical(ms$best, fit3)
  cat("a refit won:", won, " best logLik",
      format(as.numeric(logLik(ms$best)), digits = 10), "\n")
  if (won) {
    # the winning call carries its start by value; evaluated again where
    # its conditions can be seen
    rb <- grab(eval(ms$best$call, envir = environment()))
    cat("the winning call evaluated again:", said(rb), " logLik",
        format(as.numeric(logLik(rb$value)), digits = 10), "\n")
    for (x in c(rb$w, rb$m)) {
      cat("  ", class(x)[1L], ":", substr(conditionMessage(x), 1L, 140L),
          "\n")
    }
  }
}
cat("done\n")
