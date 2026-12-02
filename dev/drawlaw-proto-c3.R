# Lane drawlaw, 5478 option (c) prototype with variant modes
# (DRAWLAW_CMODE: seq, top, par as in dev/drawlaw-proto-c2.R; iter =
# each firing direction in turn, largest first, each READ under the law
# the earlier ones narrowed). Otherwise as dev/drawlaw-proto-c.R. On a
# fit where only variance components' directions fire the per-direction
# reading, narrow each firing direction's steep side through a side law
# read ALONG that direction (the others moved by their regression on the
# parameter), instead of keeping the normal law's draws.
# Per id: every firing direction with its drop profile against the law's
# t^2 / 2, the reach distances (where the drop is z^2 / 2, z = 1..4), the
# cosines between firing directions; then predict() at 20000 draws, seed
# 1, as the base build gives it (norm: warn only, the normal law's draws)
# and with the prototype map (dirc): in-sample MAE against the true mean,
# and the new level's 90% and 98% coverage (known-parameter law) and
# widths.
# Usage: Rscript dev/drawlaw-proto-c.R <lib or "base"> <id> [...]
args <- commandArgs(TRUE)
lib <- args[1]
ids <- args[-1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
source("dev/drawlaw-cases.R")
ndr <- as.integer(Sys.getenv("DRAWLAW_NDRAWS", "20000"))
dirs_all <- local({
  f <- ns$draw_check_dirs
  b <- body(f)
  at <- which(vapply(as.list(b), function(e) {
    identical(deparse(e)[1], "i <- which.max(stat)")
  }, TRUE))
  b <- as.call(c(as.list(b)[seq_len(at - 1L)],
                 quote(list(stat = stat, R = R, k = k, eA = eA))))
  body(f) <- b
  f
})
real <- ns$draw_reweight
cap <- new.env()
grab <- function(object, dw) {
  dw$off <- length(dw$v0) - length(object$opt$par)
  cap$dw <- dw
  dw$D
}
dev_of <- function(dw, Z) {
  D <- dw$v0 + if (is.null(dw$law)) crossprod(dw$L, Z) else
    ns$draw_edge_apply(dw$law, dw$L, Z)
  if (length(dw$held)) D[dw$held, ] <- dw$v0[dw$held]
  D
}
q <- function(expr) suppressMessages(suppressWarnings(expr))
build_c <- function(fit, dw) {
  a <- dirs_all(fit, dw)
  if (is.null(a)) return(NULL)
  Lf <- dw$law$Lc %||% dw$L
  sv <- colSums(Lf^2)
  U <- Lf[, a$R, drop = FALSE] / rep(sqrt(sv[a$R]), each = nrow(Lf))
  fire <- which(a$stat > ns$draw_dir_tol)
  fire <- fire[order(-a$stat[fire])]
  obj <- fit$obj
  p <- fit$opt$par
  saved <- ns$obj_state_save(obj)
  on.exit(ns$obj_state_restore(obj, saved), add = TRUE)
  f0 <- obj$fn(p)
  pos <- dw$off + seq_along(p)
  maps <- list()
  for (i in fire) {
    j <- (i - 1L) %% a$k + 1L
    sd <- if (i > a$k) -1 else 1
    u <- U[, j]
    at <- function(t) {
      ns$obj_state_restore(obj, saved)
      zt <- matrix(t * sd * u)
      if (mode == "iter") zt <- apply_c(maps, zt)
      D <- dev_of(dw, zt)
      f1 <- tryCatch(suppressWarnings(obj$fn(D[pos, 1])),
                     error = function(e) NA_real_)
      if (is.finite(f1)) f1 - f0 else Inf
    }
    prof <- vapply(c(0.5, 1, 1.5, 2, 3), at, 0)
    v <- cummax(vapply(1:4, function(z) ns$draw_edge_reach(at, z^2 / 2, z),
                       0))
    cat(sprintf("  fires %s%s stat %.2f eA %.2f | drop at t 0.5 1 1.5 2 3: %s (law %s) | reach %s blend %.3f\n",
                if (sd < 0) "-" else "+", dw$labels[a$R[j]], a$stat[i],
                a$eA[i], paste(format(prof, digits = 3), collapse = " "),
                paste(c(0.5, 1, 1.5, 2, 3)^2 / 2, collapse = " "),
                paste(format(v, digits = 3), collapse = " "),
                ns$draw_edge_blend(v)))
    maps[[length(maps) + 1L]] <- list(u = u, side = sd, v = v)
  }
  if (length(maps) > 1L) {
    Um <- vapply(maps, function(m) m$u * m$side, numeric(nrow(U)))
    cat("  cosines of the firing directions (signed by side):\n")
    print(round(crossprod(Um), 3))
  }
  maps
}
mode <- Sys.getenv("DRAWLAW_CMODE", "seq")
cat("mode:", mode, "\n")
apply_c <- function(maps, Z) {
  if (mode == "top") maps <- maps[1L]
  Z0 <- Z
  for (m in maps) {
    w <- drop(crossprod(m$u, if (mode == "par") Z0 else Z))
    on <- sign(w) == m$side
    if (!any(on)) next
    g <- ns$draw_edge_map(abs(w[on]), 1, m$v) * m$side
    Z[, on] <- Z[, on] + outer(m$u, g - w[on])
  }
  Z
}
for (id in ids) {
  cs <- dl_case(id)
  fit <- cs$fit
  cat("==", id, "\n")
  cap$dw <- NULL
  assignInNamespace("draw_reweight", grab, ns = "frmtmb")
  set.seed(1)
  q(ns$predict_par_drawer(fit, TRUE, 2L))
  assignInNamespace("draw_reweight", real, ns = "frmtmb")
  maps <- build_c(fit, cap$dw)
  arm <- function(lab) {
    set.seed(1)
    s <- said_of(predict(fit, ndraws = ndr, summary = FALSE))
    line <- sprintf("  %-5s mae %.4f | %s", lab,
                    mean(abs(colMeans(s$val) - cs$mu)), s$said)
    if (!is.null(cs$oracle)) {
      set.seed(1)
      pn <- q(predict(fit, newdata = cs$nd, allow_new_levels = TRUE,
                      ndraws = ndr, summary = FALSE))[, 1]
      line <- paste(line, "| new", dl_cover(pn, cs$oracle))
      saveRDS(pn, sprintf("dev/drawlaw-out/proto-%s-%s-%s.rds", lab, mode,
                          gsub(":", "_", id)))
    }
    chk <- fit$cache[["draw_check"]]
    cat(line, sprintf("| fire %s warn_only %s dir %s (%s)\n", chk$fire,
                      chk$warn_only, format(chk$dir, digits = 4),
                      chk$dir_par))
  }
  arm("norm")
  chk <- fit$cache[["draw_check"]]
  if (isTRUE(chk$warn_only) && length(maps)) {
    assignInNamespace("draw_reweight", function(object, dw) {
      dw$off <- length(dw$v0) - length(object$opt$par)
      ch <- ns$draw_check(object, dw)
      if (!isTRUE(ch$warn_only)) return(real(object, dw))
      dev_of(dw, apply_c(maps, dw$Z))
    }, ns = "frmtmb")
    arm("dirc")
    assignInNamespace("draw_reweight", real, ns = "frmtmb")
  }
}
cat("DONE\n")
