# rel085 key-table copy (lane smoothsd) of dev/smoothsd-nomove.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/smoothsd-common.R and dev/smoothsd-designs.R -> their dev/rel085-kt/smoothsd-* copies
# ----- original script follows -----
# Lane smoothsd: no-move evidence and cost of smooth_sd_refit(), in ONE
# process on the lane's build. Each design of dev/smoothsd-designs.R and
# seed is fitted with the refit switched off (smooth_sd_refit() replaced
# by a function returning NULL) and on, in alternating order. A fit the
# refit did not move must be identical: estimates, objective, standard
# errors and warning classes. A moved fit prints its gain.
# Usage: Rscript dev/smoothsd-nomove.R "<ids>" <seeds> [reps]
source("dev/rel085-kt/smoothsd-smoothsd-common.R")
source("dev/rel085-kt/smoothsd-smoothsd-designs.R")
ns <- asNamespace("frmtmb")
a <- commandArgs(TRUE)
ids <- strsplit(a[1], " ")[[1]]
seeds <- eval(parse(text = a[2]))
on_fn <- ns$smooth_sd_refit
stopifnot(is.function(on_fn))
off_fn <- function(...) NULL
set_arm <- function(on) {
  utils::assignInNamespace("smooth_sd_refit", if (on) on_fn else off_fn,
                           "frmtmb")
}
run <- function(ds, on) {
  set_arm(on)
  t0 <- proc.time()[["elapsed"]]
  f <- tt(smoothsd_fit(ds))
  t <- proc.time()[["elapsed"]] - t0
  se <- if (iserr(f)) NULL else tryCatch(suppressWarnings(
    sqrt(diag(vcov(f)))), error = function(e) conditionMessage(e))
  list(f = f, t = t, se = se)
}
for (id in ids) for (seed in seeds) {
  ds <- smoothsd_design(id, seed)
  if (seed %% 2) {
    r0 <- run(ds, FALSE); r1 <- run(ds, TRUE)
  } else {
    r1 <- run(ds, TRUE); r0 <- run(ds, FALSE)
  }
  f0 <- r0$f; f1 <- r1$f
  if (iserr(f0) || iserr(f1)) {
    cat(sprintf("%s seed %d ERROR off %s on %s\n", id, seed,
                if (iserr(f0)) f0$msg else "-",
                if (iserr(f1)) f1$msg else "-"))
    next
  }
  ssr <- f1$opt$smooth_sd_refit
  same <- identical(f0$opt$par, f1$opt$par) &&
    identical(f0$opt$objective, f1$opt$objective) &&
    identical(f0$estimates, f1$estimates) &&
    identical(r0$se, r1$se) &&
    identical(attr(f0, "wc"), attr(f1, "wc"))
  cat(sprintf(paste0("%s seed %d off %.6f on %.6f diff %.3g code %s/%s ",
                     "t_off %.3f t_on %.3f warn %s/%s identical %s ",
                     "moved %s\n"),
              id, seed, llv(f0), llv(f1), llv(f1) - llv(f0),
              f0$opt$convergence, f1$opt$convergence, r0$t, r1$t,
              wsum(f0), wsum(f1), same,
              if (is.null(ssr)) "-" else
                sprintf("%.6f[%s]", ssr$gain, paste(ssr$sds, collapse = ";"))))
}
