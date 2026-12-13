# Lane hmmst: how many conditions do hmm_starts()'s refits raise, and how
# many does each reporting rule raise for them? Run against the lane's
# build (HMMST_LIB ahead of rellib-r29). For each case: the conditions
# per refit (from $conditions), the count one-per-refit would raise (one
# per condition), the count one-per-class raises (what the call raised,
# caught here), and the distinct classes.
# Part 2: the candidate test constructions over 20 ulp draws of y.
#   Rscript dev/hmmst-measure.R
.libPaths(c(if (nzchar(Sys.getenv("HMMST_LIB"))) Sys.getenv("HMMST_LIB"),
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.latent)
})
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
cat("frmtmb.latent", format(packageVersion("frmtmb.latent")),
    find.package("frmtmb.latent"), "\n")

grab <- function(expr) {
  box <- new.env()
  box$c <- list()
  v <- withCallingHandlers(expr,
    warning = function(x) {
      box$c[[length(box$c) + 1L]] <- x; invokeRestart("muffleWarning")
    },
    message = function(x) {
      box$c[[length(box$c) + 1L]] <- x; invokeRestart("muffleMessage")
    })
  list(value = v, c = box$c)
}
first_cls <- function(L) vapply(L, function(x) class(x)[1L], "")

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
    for (t in seq_len(Tg - 1L)) s[t + 1L] <- sample.int(K, 1L, prob = G[s[t], ])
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
    for (t in seq_len(Tl)[-1L]) s[t] <- sample.int(2L, 1L, prob = G[s[t - 1L], ])
    data.frame(id = id, t = seq_len(Tl), y = stats::rnorm(Tl, c(0, 3)[s], 0.6))
  }))
}
fam_s <- hmm(K = 2, gaussian(), time = t, group = id)
fam_d4 <- hmm(K = 2, gaussian(), time = t, group = ID, init = "stationary")
fo_d4 <- bf(y ~ 1 + (1 | gf), mu2 ~ 1 + (1 | gf))

report <- function(label, fit_expr, starts_args) {
  r0 <- grab(fit_expr)
  t0 <- proc.time()[["elapsed"]]
  rs <- grab(do.call(hmm_starts, c(list(r0$value), starts_args)))
  secs <- proc.time()[["elapsed"]] - t0
  ms <- rs$value
  per <- lengths(ms$conditions)
  allc <- unlist(lapply(ms$conditions, first_cls))
  cat(sprintf(
    "CASE %-28s n=%2d original=[%s] per_refit=[%s] one_per_refit=%d one_per_class=%d classes=[%s] raised=[%s] status=[%s] secs=%.1f\n",
    label, ms$n, paste(first_cls(r0$c), collapse = ","),
    paste(per, collapse = ","), sum(per), length(rs$c),
    paste(unique(allc), collapse = ","),
    paste(first_cls(rs$c), collapse = ","),
    paste(table(ms$table$status[-1L])[c("converged", "warned",
      "not converged", "error")], collapse = "/"), secs))
  for (x in rs$c) {
    cat("   text:", substr(gsub("\n", " ", conditionMessage(x)), 1L, 220L), "\n")
  }
  invisible(ms)
}

cat("\n== Part 1: conditions per call, by reporting rule\n")
cat("status = converged/warned/not converged/error counts\n")
d4 <- d4_data()
report("d4 default", frm(fo_d4, family = fam_d4, data = d4),
       list(n = 6, jitter = 2, seed = 4101))
report("d4 grad_tol 1e-9", frm(fo_d4, family = fam_d4, data = d4,
                               control = frmtmb_control(grad_tol = 1e-9)),
       list(n = 6, jitter = 2, seed = 4101))
report("d4 grad_tol 1e-9 n=16", frm(fo_d4, family = fam_d4, data = d4,
                                    control = frmtmb_control(grad_tol = 1e-9)),
       list(n = 16, jitter = 2, seed = 4101))
ds <- small_data()
report("small iter.max 2", frm(bf(y ~ 1), family = fam_s, data = ds,
  control = frmtmb_control(optCtrl = list(iter.max = 2L, eval.max = 4L))),
  list(n = 4, jitter = 2, seed = 7L))
report("small jitter 1e4", frm(bf(y ~ 1), family = fam_s, data = ds),
       list(n = 4, jitter = 1e4, seed = 3L))
dna <- ds
dna$y[c(3L, 47L)] <- NA
report("small 2 NA rows", frm(bf(y ~ 1), family = fam_s, data = dna),
       list(n = 4, jitter = 2, seed = 5L))
for (k in 1:6) {
  dk <- small_data(seed = 4500L + k)
  report(paste0("small unimodal ", k), frm(bf(y ~ 1), family = fam_s, data = dk),
         list(n = 8, jitter = 2, seed = 8800L + k))
}

cat("\n== Part 2: candidate test constructions, 20 ulp draws of y\n")
ctls <- list(
  default = list(ctl = frmtmb_control(), gt = 1e-3),
  gt1e12 = list(ctl = frmtmb_control(grad_tol = 1e-12), gt = 1e-3),
  gt1e14 = list(ctl = frmtmb_control(grad_tol = 1e-14), gt = 1e-3),
  iter2 = list(ctl = frmtmb_control(optCtrl = list(iter.max = 2L, eval.max = 4L)),
               gt = 1))
for (nm in names(ctls)) {
  t0 <- proc.time()[["elapsed"]]
  tab <- character(0)
  for (k in 0:19) {
    dk <- ds
    dk$y <- dk$y * (1 + 2e-15 * k)
    r0 <- grab(frm(bf(y ~ 1), family = fam_s, data = dk, control = ctls[[nm]]$ctl))
    rs <- grab(hmm_starts(r0$value, n = 3, jitter = 1, seed = 11L,
                          grad_tol = ctls[[nm]]$gt))
    ms <- rs$value
    named <- sort(unique(unlist(lapply(rs$c, function(x) x$refits))))
    has <- which(vapply(ms$conditions, function(L) length(L) > 0L, NA))
    best_is_orig <- identical(ms$best, r0$value)
    tab <- c(tab, sprintf("orig=[%s] raised=[%s] named=[%s] held=[%s] status=[%s] best_orig=%s named==held:%s",
      paste(first_cls(r0$c), collapse = ","),
      paste(first_cls(rs$c), collapse = ","),
      paste(named, collapse = ","), paste(has, collapse = ","),
      paste(ms$table$status[-1L], collapse = ","), best_is_orig,
      identical(as.integer(named), as.integer(has))))
  }
  secs <- proc.time()[["elapsed"]] - t0
  cat("\n--", nm, sprintf("(%.1f s for 20 draws)", secs), "\n")
  print(table(tab))
}
cat("done\n")
