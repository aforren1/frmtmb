# Reviewer of lane hmmst: adversarial probes of hmm_starts()'s condition
# handling and its $best rule. REV_LIB, when set, goes ahead of rellib-r29
# (the lane build); unset, the base build.
#   Rscript dev/hmmst-rev-probe.R
.libPaths(c(if (nzchar(Sys.getenv("REV_LIB"))) Sys.getenv("REV_LIB"),
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.latent)
})
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
cat("frmtmb.latent", format(packageVersion("frmtmb.latent")),
    find.package("frmtmb.latent"), "\n")
lane <- !is.null(body(frmtmb.latent::hmm_starts)) &&
  exists("hmm_starts_reraise", asNamespace("frmtmb.latent"))
cat("lane build:", lane, "\n")

grab <- function(expr) {
  box <- new.env()
  box$c <- list()
  box$inside <- 0L
  v <- withCallingHandlers(expr,
    warning = function(x) {
      box$c[[length(box$c) + 1L]] <- x
      invokeRestart("muffleWarning")
    },
    message = function(x) {
      box$c[[length(box$c) + 1L]] <- x
      invokeRestart("muffleMessage")
    })
  list(value = v, c = box$c)
}
cls1 <- function(L) paste(vapply(L, function(x) class(x)[1L], ""),
                          collapse = ",")

d4_data <- function() {
  set.seed(2026)
  K <- 2L; N <- 25L; Tg <- 30L
  G <- matrix(c(0.85, 0.15, 0.20, 0.80), 2, 2, byrow = TRUE)
  mu <- c(0, 3); sg <- c(0.6, 0.6); sd_b <- c(0.7, 0.5)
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
small_data <- function(seed = 4501L, N = 10L, Tl = 20L) {
  set.seed(seed)
  G <- matrix(c(0.9, 0.1, 0.2, 0.8), 2, 2, byrow = TRUE)
  do.call(rbind, lapply(seq_len(N), function(id) {
    s <- integer(Tl)
    s[1L] <- 1L
    for (t in seq_len(Tl)[-1L]) {
      s[t] <- sample.int(2L, 1L, prob = G[s[t - 1L], ])
    }
    data.frame(id = id, t = seq_len(Tl),
               y = stats::rnorm(Tl, c(0, 3)[s], 0.6))
  }))
}
fam4 <- hmm(K = 2, gaussian(), time = t, group = ID, init = "stationary")
show_ms <- function(ms) {
  tb <- ms$table
  cat("   ll0", format(ms$original_logLik, digits = 10),
      " best", format(as.numeric(logLik_penalized(ms$best)), digits = 10),
      " best_start", if (is.null(ms$best_start)) "absent" else ms$best_start,
      " mode_tol", format(ms$mode_tol, digits = 3), "\n")
  cat("   logLik:", paste(format(tb$logLik[-1L], digits = 10),
                          collapse = " "), "\n")
  cat("   status:", paste(tb$status[-1L], collapse = ","), "\n")
}

d4 <- d4_data()

## ---- P1: the brief's own arm, "tight", over seeds --------------------
# A refit at the better optimum that frm() warned on, with no clean refit
# there: the lane returns the original (which frm() ALSO warned on).
cat("\n== P1 tight arm (frmtmb_control(grad_tol = 1e-9)), n = 3, jitter 2\n")
r0 <- grab(frm(bf(y ~ 1 + (1 | gf), mu2 ~ 1 + (1 | gf)), family = fam4,
               data = d4, control = frmtmb_control(grad_tol = 1e-9)))
fitT <- r0$value
cat("original raised: [", cls1(r0$c), "] logLik",
    format(as.numeric(logLik(fitT)), digits = 10), "\n")
for (sd in 1:12) {
  rs <- grab(hmm_starts(fitT, n = 3, jitter = 2, seed = sd))
  ms <- rs$value
  tb <- ms$table
  fin <- tb$status %in% c("converged", "warned")
  better <- fin & tb$logLik > ms$original_logLik + ms$mode_tol
  lost <- isTRUE(ms$best_start == 0L) && any(better)
  cat(sprintf("seed %2d raised=[%s] best_gain=%.6f better_refits=%d %s\n",
              sd, cls1(rs$c),
              as.numeric(logLik_penalized(ms$best)) - ms$original_logLik,
              sum(better), if (lost) "LOST-BETTER-MODE" else ""))
  show_ms(ms)
  if (lost && lane) {
    cat("   print() of that result:\n")
    print(ms)
  }
}

## ---- P2: a warning that every fit of the model raises ------------------
# A fixed design whose raw polynomial columns are capped: frm() raises
# frmtmb_design_capped on every fit of the model, whatever the start.
cat("\n== P2 D4 at the default control, plus a capped raw polynomial\n")
set.seed(77)
d4$x <- runif(nrow(d4), 1000, 1010)
r2 <- grab(frm(bf(y ~ 1 + poly(x, 5, raw = TRUE) + (1 | gf),
                  mu2 ~ 1 + (1 | gf)),
               family = fam4, data = d4))
fitP <- r2$value
cat("original raised: [", cls1(r2$c), "] logLik",
    format(as.numeric(logLik(fitP)), digits = 10), "\n")
rs <- grab(hmm_starts(fitP, n = 6, jitter = 2, seed = 4101))
cat("call raised: [", cls1(rs$c), "]\n")
for (x in rs$c) cat("   ", substr(conditionMessage(x), 1, 160), "\n")
show_ms(rs$value)
r2b <- grab(frm(bf(y ~ 1 + (1 | gf), mu2 ~ 1 + (1 | gf)),
                family = fam4, data = d4))
rsb <- grab(hmm_starts(r2b$value, n = 6, jitter = 2, seed = 4101))
cat("same model without the polynomial: call raised [", cls1(rsb$c), "]\n")
show_ms(rsb$value)

if (!lane) {
  cat("done\n")
  quit(save = "no")
}

## ---- P3: the caller's handlers ---------------------------------------
cat("\n== P3 the caller's handlers (small chain, grad_tol 1e-12, n = 3)\n")
ds <- small_data()
famS <- hmm(K = 2, gaussian(), time = t, group = id)
fitS <- suppressWarnings(frm(bf(y ~ 1), family = famS, data = ds,
                             control = frmtmb_control(grad_tol = 1e-12)))
# where does each condition reach the caller: inside the reraise, or
# during a refit (a leak of the muffle)?
box <- new.env(); box$where <- character()
on_stack <- function() {
  any(vapply(sys.calls(), function(cl) {
    is.call(cl) && any(grepl("hmm_starts_reraise", deparse(cl[[1L]])))
  }, NA))
}
ms3 <- withCallingHandlers(
  hmm_starts(fitS, n = 3, jitter = 1, seed = 11L),
  warning = function(w) {
    box$where <- c(box$where, paste0(class(w)[1L], "@",
                                     if (on_stack()) "reraise" else "LEAK"))
    invokeRestart("muffleWarning")
  },
  message = function(m) {
    box$where <- c(box$where, paste0(class(m)[1L], "@",
                                     if (on_stack()) "reraise" else "LEAK"))
    invokeRestart("muffleMessage")
  })
cat("conditions seen by the caller:", paste(box$where, collapse = " "), "\n")
cat("held per refit:", paste(lengths(ms3$conditions), collapse = ","), "\n")
show_ms(ms3)
a <- grab(suppressWarnings(hmm_starts(fitS, n = 3, jitter = 1, seed = 11L)))
cat("suppressWarnings(): escaped", length(a$c), " result class",
    class(a$value)[1L], "\n")
b <- grab(withCallingHandlers(
  hmm_starts(fitS, n = 3, jitter = 1, seed = 11L),
  frmtmb_conv_gradient = function(w) invokeRestart("muffleWarning")))
cat("withCallingHandlers(frmtmb_conv_gradient = muffle): escaped",
    length(b$c), " result class", class(b$value)[1L], "\n")
t0 <- proc.time()[["elapsed"]]
cc <- tryCatch(hmm_starts(fitS, n = 3, jitter = 1, seed = 11L),
               frmtmb_conv_gradient = function(w) w)
cat("tryCatch(frmtmb_conv_gradient = ): value class",
    paste(class(cc), collapse = ","), " after",
    format(proc.time()[["elapsed"]] - t0, digits = 3), "s\n")
old <- options(warn = 2)
dd2 <- tryCatch(hmm_starts(fitS, n = 3, jitter = 1, seed = 11L),
                error = function(e) e)
options(old)
cat("options(warn = 2): value class", paste(class(dd2), collapse = ","),
    "\n   ", substr(conditionMessage(dd2), 1, 160), "\n")

## ---- P4: what the held conditions cost --------------------------------
cat("\n== P4 size of the held conditions\n")
sz <- function(x) length(serialize(x, NULL))
cat("small chain n = 3: serialize(ms$conditions)", sz(ms3$conditions),
    "bytes; serialize(ms$best)", sz(ms3$best), "bytes\n")
c1 <- ms3$conditions[[1L]][[1L]]
cat("   one condition's fields:", paste(names(unclass(c1)), collapse = ","),
    "; call:", substr(paste(deparse(conditionCall(c1)), collapse = " "),
                      1, 120), "\n")
rsT <- grab(hmm_starts(fitT, n = 6, jitter = 2, seed = 4101))
msT <- rsT$value
cat("D4 tight n = 6: serialize(ms$conditions)", sz(msT$conditions),
    "bytes; serialize(ms$best)", sz(msT$best), "bytes; the raised",
    "condition", sz(rsT$c), "bytes\n")

## ---- P5: a warning signalled without a muffle restart -----------------
cat("\n== P5 hmm_starts_capture() on a condition with no muffle restart\n")
cap <- getFromNamespace("hmm_starts_capture", "frmtmb.latent")
seen <- character()
v <- withCallingHandlers(
  cap(quote({
    signalCondition(simpleWarning("signalled, no restart"))
    warning("raised by warning()")
    1
  }), environment()),
  warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    tryInvokeRestart("muffleWarning")
  })
cat("seen by the outer handler during the capture:",
    paste0("[", seen, "]", collapse = " "), "\n")
cat("held:", paste0("[", vapply(v$conditions, conditionMessage, ""), "]",
                    collapse = " "), "\n")

## ---- P6: messages, errors and the table -------------------------------
cat("\n== P6 jitter 1e4 on the small chain (refits that error)\n")
fitS0 <- frm(bf(y ~ 1), family = famS, data = ds)
r6 <- grab(hmm_starts(fitS0, n = 4, jitter = 1e4, seed = 3L))
for (x in r6$c) {
  cat("   raised", paste(class(x), collapse = ","), " refits",
      paste(x$refits, collapse = ","), "\n     ",
      substr(conditionMessage(x), 1, 200), "\n")
}
print(r6$value$table[, c("start", "status", "conditions")])
cat("done\n")
