# Short review 2 of lane smoothsd: is the direction the rule picks the one
# that gains? For each smooth sd of each stop the refit is handed: the
# rule's df (objective at the run-down start minus the stop's), its
# direction, and a run from BOTH starts (down: log(scale) - 10, not above
# the stop; up: log(scale), or the stop + 10 when that is not above it).
# "SKIP" marks a sd where the rule's run gains <= grad_tol and the other
# run gains more. Lane build. Usage: Rscript <this> design seeds [design seeds ...]
source("dev/reviews/smoothsd-short2-common.R")
source("dev/smoothsd-designs.R")
src <- readLines("dev/reviews/smoothsd-review-designs2.R")
i0 <- grep("^rv_design <- function", src)
i1 <- grep("^for \\(seed in seeds\\)", src) - 1L
eval(parse(text = src[i0:i1]))
a <- commandArgs(TRUE)
# pairs of arguments: design seeds [design seeds ...]
specs <- split(a, rep(seq_len(length(a) / 2), each = 2))
mk <- function(id, seed) {
  if (id %in% smoothsd_ids) {
    ds <- smoothsd_design(id, seed)
    return(function() smoothsd_fit(ds))
  }
  if (id == "nlexp1000") {
    d <- f11_data(seed)
    d$y <- 1000 * exp(1 + 0.15 * (d$y - mean(d$y)) / stats::sd(d$y)) *
      exp(stats::rnorm(nrow(d), 0, 0.05))
    return(function() frm(bf(y ~ exp(B), B ~ s(x1) + s(x2), nl = TRUE),
                          data = d))
  }
  ds <- rv_design(id, seed)
  function() do.call(frm, c(list(ds$fo, data = ds$d), ds$args))
}
for (sp in specs) for (seed in eval(parse(text = sp[2]))) {
  id <- sp[1]
  g <- capture_stop(mk(id, seed))
  if (is.null(g$fit)) {
    cat(sprintf("%s seed %d no refit call (%s)\n", id, seed,
                if (iserr(g$final)) g$final$msg else "gated"))
    next
  }
  tol <- g$control$grad_tol %||% 1e-3
  lower <- rep_len(g$bounds$lower %||% -Inf, length(g$p))
  upper <- rep_len(g$bounds$upper %||% Inf, length(g$p))
  for (i in seq_along(g$ks)) {
    j <- g$thpos[g$ks[i]]
    p <- g$p
    sc <- g$sc[i]
    qd <- p; qd[j] <- max(min(p[j], log(sc) - ns$se_sd_far), lower[j])
    fq <- tryCatch(ns$se_quiet(g$fit$obj$fn(qd)), error = function(e) NA_real_)
    df <- fq - g$f0
    rule <- if (isTRUE(abs(df) > tol)) "down" else "up"
    qu <- p
    qu[j] <- min(if (log(sc) > p[j]) log(sc) else p[j] + ns$se_sd_far,
                 upper[j])
    rd <- run_from(g, qd)
    ru <- run_from(g, qu)
    gr <- if (rule == "down") rd$gain else ru$gain
    go <- if (rule == "down") ru$gain else rd$gain
    flag <- if (!isTRUE(gr > tol) && isTRUE(go > tol)) "SKIP" else "-"
    cat(sprintf(paste0("%s seed %d theta %d logsd %.3f logscale %.3f df %.4g ",
                       "rule %s gain_down %.6f (%.2fs) gain_up %.6f (%.2fs) ",
                       "%s final_ll %.6f\n"),
                id, seed, g$ks[i], p[j], log(sc), df, rule, rd$gain, rd$t,
                ru$gain, ru$t, flag, llv(g$final)))
  }
}
