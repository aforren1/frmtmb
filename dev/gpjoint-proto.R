# Lane gpjoint: prototype of the start changes, injected into the base
# namespace (sourced after library(frmtmb)). proto_on() installs them,
# proto_off() restores the base's functions.
ns <- asNamespace("frmtmb")
proto_put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
proto_real <- list(gp_marginal_joint = ns$gp_marginal_joint,
                   gp_marginal_cov = ns$gp_marginal_cov)

# the hsgp field's covariance on the marginal's rows, tape-safe
proto_cov <- function(s, theta) {
  "[<-" <- RTMB::ADoverload("[<-")
  V <- 0
  for (b in s$blocks) {
    if (identical(b$kind, "scale")) {
      V <- V + exp(2 * theta[b$idx]) * b$ZZ
    } else if (identical(b$kind, "gp")) {
      C <- cs_entry("gp")$vcov(theta[b$bk[["theta_idx"]]], b$bk)
      V <- V + C[b$pos, b$pos, drop = FALSE] * b$mm
    } else if (identical(b$bk[["covstruct"]], "hsgp")) {
      bk <- b$bk
      sd <- hsgp_sds(theta[bk[["theta_idx"]]], bk[["aux_omega"]],
                     bk[["gp_iso"]], gp_cov_of(bk))
      Zs <- b$Zb %*% RTMB::diag(sd)
      V <- V + Zs %*% t(Zs)
    } else {
      bk <- b$bk
      C <- cs_entry(bk[["covstruct"]])$vcov(theta[bk[["theta_idx"]]], bk)
      C <- RTMB::matrix(C, bk[["dim"]], bk[["dim"]])
      for (l in seq_len(bk[["n_levels"]])) {
        ii <- (l - 1L) * bk[["dim"]] + seq_len(bk[["dim"]])
        Zl <- b$Zb[, ii, drop = FALSE]
        V <- V + Zl %*% C %*% t(Zl)
      }
    }
  }
  V
}
environment(proto_cov) <- ns

# The joint sweep (every block at one share of its largest distance),
# then a coordinate sweep over units from its best step: each written
# term's dimension (the levels of a by-term together), then each block's
# dimension, each over the 11 shares with the others held.
proto_joint <- function(s, gpi, phis, prs, scales, lrs) {
  frame <- s$frame
  blocks <- frame[["re_blocks"]]
  # per block, the largest distance along each length scale it has
  dd <- lapply(gpi, function(i) {
    bk <- blocks[[i]]
    nl <- length(bk[["theta_idx"]]) - 1L
    if (nl > 1L) {
      vapply(bk[["aux_D2"]], function(D) sqrt(max(D)), 0)
    } else sqrt(max(Reduce(`+`, bk[["aux_D2"]])))
  })
  ok <- vapply(dd, function(v) all(is.finite(v) & v > 0), NA)
  gpi <- gpi[ok]
  dd <- dd[ok]
  nunit <- sum(lengths(dd))
  if (nunit < 2L) return(list())
  eval_k <- function(K) {
    # K: list of share vectors, one per block
    rho <- stats::setNames(lapply(seq_along(gpi), function(b) {
      dd[[b]] / 2^K[[b]]
    }), as.character(gpi))
    cell <- NULL
    for (ip in seq_along(phis)) {
      s$pr <- prs[[ip]]
      for (s0 in scales) {
        lsd <- if (is.null(s0)) 0 else log(s0)
        th <- gp_marginal_theta(frame, lsd, rho)
        for (lr in lrs) {
          cv <- gp_marginal_cell(s, th, lr, s0)
          if (!is.finite(cv$value)) next
          if (is.null(cell) || cv$value < cell$value) {
            cell <- list(value = cv$value, rho = rho, lr = lr,
                         beta = cv$beta, s = cv$s, phi = phis[[ip]])
          }
        }
      }
    }
    cell
  }
  best <- list()
  vals <- numeric(0)
  for (k in 0:10) {
    cell <- eval_k(lapply(dd, function(v) rep(k, length(v))))
    if (!is.null(cell)) {
      best[[length(best) + 1L]] <- cell
      vals <- c(vals, k)
    }
  }
  if (!length(best)) return(list())
  v <- vapply(best, `[[`, 0, "value")
  out <- best[order(v)][seq_len(min(gp_joint_steps, length(v)))]
  # the coordinate sweep from the best step
  K <- lapply(dd, function(x) rep(vals[which.min(v)], length(x)))
  cur <- best[[which.min(v)]]
  terms <- vapply(gpi, function(i) {
    blocks[[i]][["gp_brms"]][["term"]] %||% as.character(i)
  }, "")
  units <- list()
  for (tm in unique(terms)) {
    bb <- which(terms == tm)
    for (j in seq_along(dd[[bb[1L]]])) {
      units[[length(units) + 1L]] <- list(b = bb, j = j)
    }
  }
  if (length(units) > 1L || any(lengths(lapply(units, `[[`, "b")) > 1L)) {
    for (b in seq_along(gpi)) for (j in seq_along(dd[[b]])) {
      units[[length(units) + 1L]] <- list(b = b, j = j)
    }
  }
  for (u in units) {
    for (k in 0:10) {
      K2 <- K
      for (b in u$b) K2[[b]][u$j] <- k
      cell <- eval_k(K2)
      if (!is.null(cell) && cell$value < cur$value) {
        cur <- cell
        K <- K2
      }
    }
  }
  if (!any(vapply(out, function(cc) identical(cc$rho, cur$rho), NA))) {
    out <- c(out, list(cur))
  }
  out
}
environment(proto_joint) <- ns

proto_on <- function(cov = TRUE, joint = TRUE) {
  if (cov) proto_put("gp_marginal_cov", proto_cov)
  if (joint) proto_put("gp_marginal_joint", proto_joint)
}
proto_off <- function() {
  for (nm in names(proto_real)) proto_put(nm, proto_real[[nm]])
}

# the worktree's own definitions of the start's functions, for a run on
# the base build before an install
proto_src_names <- c("gp_marginal_cov", "gp_marginal_joint",
                     "gp_marginal_joint_max")
proto_real[proto_src_names] <- mget(proto_src_names, envir = ns)
proto_src <- local({
  e <- new.env()
  sys.source("R/gp-start.R", envir = e, keep.source = FALSE)
  lapply(stats::setNames(proto_src_names, proto_src_names), function(nm) {
    f <- e[[nm]]
    environment(f) <- ns
    f
  })
})
proto_src_on <- function() {
  for (nm in names(proto_src)) proto_put(nm, proto_src[[nm]])
}
