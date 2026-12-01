# rel085 key-table copy (lane smoothsd) of dev/reviews/smoothsd-review-common.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/smoothsd-common.R -> dev/rel085-kt/smoothsd-smoothsd-common.R
# ----- original script follows -----
# Review of lane smoothsd (2026-11-24): shared setup.
# SMOOTHSD_ARM = before (rellib-r23) or after (lane lib first).
source("dev/rel085-kt/smoothsd-smoothsd-common.R")
# best log-likelihood over many starts of theta: each subset of thetas
# at -10, plus nr random draws of theta in [-4, 2] (seeded), the rest
# at the default start
ref_ll <- function(fo, d, args, th, nr = 6, seed = 1) {
  best <- -Inf
  arg_best <- NA_character_
  k <- length(th)
  subs <- unlist(lapply(seq_len(k), function(m) {
    utils::combn(k, m, simplify = FALSE)
  }), recursive = FALSE)
  set.seed(seed + 1000)
  rnd <- replicate(nr, stats::runif(k, -4, 2), simplify = FALSE)
  starts <- c(lapply(subs, function(s) { st <- rep(0, k); st[s] <- -10; st }),
              rnd)
  lbls <- c(vapply(subs, function(s) paste0("lo", paste(s, collapse = ".")),
                   ""), paste0("r", seq_len(nr)))
  for (i in seq_along(starts)) {
    r <- tt(do.call(frm, c(list(fo, data = d), args,
                           list(start = list(theta = starts[[i]])))))
    v <- llv(r)
    if (isTRUE(v > best)) { best <- v; arg_best <- lbls[i] }
  }
  structure(best, from = arg_best)
}
