# Read-only: which reference SEs are lost (Inf) only because of
# fc_pinv()'s flat test, which compares raw Hessian diagonals (a
# parameter whose diagonal is at most 1e-10 of the largest is flat). For
# every case whose stored reference has an Inf se_ref or se_fn, rebuild
# route A's Hessian at the stored reference point, as reference.R does,
# and read the lost set twice: as stored (the flat test, then the
# eigenvalue rule at unit diagonal) and with the flat test limited to a
# diagonal that is not positive. A key lost the first way and not the
# second is lost by scale alone. Writes nothing under data/.
#   Rscript dev/r2cases-selost.R <library> <out.tsv>
# Run from the worktree root. Last line: "SELOST DONE ...".
a <- commandArgs(TRUE)
lib <- a[1]
out <- a[2]
source("dev/fitcorpus/lib.R")
fc_setup(lib)
refdir <- file.path(fc_root(), "data", "refs")
fl <- list.files(refdir, pattern = "\\.tsv$")
fl <- fl[!grepl("\\.(meta|bnd)\\.tsv$", fl)]
ids <- character(0)
for (f in fl) {
  t <- fc_read_tsv(file.path(refdir, f))
  if (any(grepl("Inf", c(t$se_ref, t$se_fn)))) ids <- c(ids, t$id[1])
}
ids <- sort(unique(ids))
cat(sprintf("cases with an Inf reference SE: %d\n", length(ids)))

pinv_stored <- fc_pinv
# the same rule with the flat test limited to a diagonal that is not
# positive: the eigenvalue rule at unit diagonal decides the rest
pinv_unit <- function(H, null_eig = fc_thr$null_eig,
                      bound = rep(FALSE, nrow(H))) {
  n <- nrow(H)
  V <- matrix(0, n, n)
  N <- matrix(0, n, 0)
  free <- which(!bound)
  dg <- diag(H)[free]
  flat <- free[!(is.finite(dg) & dg > 0)]
  act <- setdiff(free, flat)
  for (j in flat) N <- cbind(N, replace(numeric(n), j, 1))
  min_rel <- NA_real_
  if (length(act)) {
    s <- 1 / sqrt(diag(H)[act])
    Hs <- H[act, act, drop = FALSE] * outer(s, s)
    ev <- eigen(Hs, symmetric = TRUE)
    rel <- ev$values / max(abs(ev$values))
    min_rel <- min(rel)
    good <- which(rel >= null_eig)
    bad <- which(rel < null_eig)
    if (length(good)) {
      U <- ev$vectors[, good, drop = FALSE] * s
      V[act, act] <- U %*% (t(U) / ev$values[good])
    }
    if (length(bad)) {
      Nb <- matrix(0, n, length(bad))
      Nb[act, ] <- ev$vectors[, bad, drop = FALSE] * s
      N <- cbind(N, Nb)
    }
  }
  list(V = V, N = N, min_rel = min_rel)
}

se_with <- function(pinv, H, p, keys, bound, cen) {
  fc_pinv <<- pinv
  on.exit(fc_pinv <<- pinv_stored)
  if (is.null(cen)) fc_se_from_H(H, keys, bound = bound)$se else
    fc_se_centered(H, p, cen$to_u, keys)$se
}

cases <- fc_load_cases(paste(ids, collapse = ","))
rows <- list()
for (cs in cases) {
  t0 <- proc.time()[["elapsed"]]
  r <- tryCatch({
    for (pk in cs$packages) suppressPackageStartupMessages(
      library(pk, character.only = TRUE))
    tab <- fc_read_tsv(file.path(refdir, paste0(cs$id, ".tsv")))
    meta <- fc_read_tsv(file.path(refdir, paste0(cs$id, ".meta.tsv")))
    tab <- tab[tab$outer %in% c(TRUE, "TRUE"), ]
    d0 <- cs$data(cs$seed)
    fit <- fc_capture(cs$fit(d0))$value
    if (inherits(fit, "error")) {
      fit <- fc_capture(cs$fit(d0, dry_run = "objective"))$value
    }
    if (inherits(fit, "error")) stop(conditionMessage(fit))
    cen <- NULL
    obj <- fit$obj
    if (identical(meta$tape, "centered")) {
      cen <- fc_centered(fit)
      obj <- cen$obj
    }
    p <- as.numeric(tab$p_ref_t)
    keys <- tab$key
    bound <- tab$at_bound %in% c(TRUE, "TRUE")
    H <- fc_hess_ad(obj, p)
    s0 <- se_with(pinv_stored, H, p, keys, bound, cen)
    s1 <- se_with(pinv_unit, H, p, keys, bound, cen)
    dg <- diag(H)
    big <- max(abs(dg[!bound]), 0)
    stored_inf <- grepl("Inf", tab$se_ref)
    data.frame(id = cs$id, key = keys, tape = meta$tape,
               se_ref_stored = tab$se_ref, se_now = signif(s0, 6),
               se_unit = signif(s1, 6),
               diag = signif(dg, 4),
               diag_ratio = signif(big / pmax(abs(dg), .Machine$double.xmin), 4),
               flat_raw = !bound & !(dg > 1e-10 * big),
               lost_stored = stored_inf, lost_now = is.infinite(s0),
               lost_unit = is.infinite(s1),
               by_scale = is.infinite(s0) & !is.infinite(s1))
  }, error = function(e) {
    data.frame(id = cs$id, key = NA, tape = NA, se_ref_stored = NA,
               se_now = NA, se_unit = NA, diag = NA, diag_ratio = NA,
               flat_raw = NA, lost_stored = NA, lost_now = NA,
               lost_unit = NA, by_scale = NA,
               error = conditionMessage(e))
  })
  if (is.null(r$error)) r$error <- ""
  rows[[cs$id]] <- r
  cat(sprintf("%-32s lost stored %d now %d unit %d by scale %d | %.1f s %s\n",
              cs$id, sum(r$lost_stored, na.rm = TRUE),
              sum(r$lost_now, na.rm = TRUE), sum(r$lost_unit, na.rm = TRUE),
              sum(r$by_scale, na.rm = TRUE),
              proc.time()[["elapsed"]] - t0, r$error[1]))
}
res <- do.call(rbind, rows)
utils::write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE,
                   na = "NA")
cat(sprintf(paste("SELOST DONE %d cases; keys lost stored %d, recomputed %d,",
                  "at unit diagonal %d; by scale alone %d in %d cases;",
                  "errors %d\n"),
            length(rows), sum(res$lost_stored, na.rm = TRUE),
            sum(res$lost_now, na.rm = TRUE), sum(res$lost_unit, na.rm = TRUE),
            sum(res$by_scale, na.rm = TRUE),
            length(unique(res$id[res$by_scale %in% TRUE])),
            sum(nzchar(res$error))))
