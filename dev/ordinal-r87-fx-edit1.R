# Lane ordinal, fix round 1: remove the unreachable plain-difference
# branches of the sequential and acat densities (review finding 6), as
# exact text replacements on R/families.R. Each replacement must match
# once.
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/families.R"
s <- paste(readLines(f), collapse = "\n")
rep1 <- function(s, old, new) {
  hits <- gregexpr(old, s, fixed = TRUE)[[1]]
  if (length(hits) != 1L || hits[1] < 0) stop("not exactly one match: ", substr(old, 1, 60))
  sub(old, new, s, fixed = TRUE)
}
s <- rep1(s, '  q <- lk[["logit_eta"]]
  if (!is.null(q)) {
    K1 <- length(xs)
    E <- vector("list", K1 + 1L)
    E[[1L]] <- 0 * xs[[1L]]
    for (k in 2:(K1 + 1L)) {
      qk <- q(xs[[k - 1L]])
      if (!is.null(live)) qk <- qk * live[[k - 1L]]
      E[[k]] <- E[[k - 1L]] + qk
    }
    return(E)
  }
  lg <- ord_log_cdf_pair(lk)
  if (is.null(lg)) {
    Fcdf <- lk$linkinv
    lg <- list(lF = function(v) log(Fcdf(v)),
               l1mF = function(v) log(1 - Fcdf(v)))
  }
  K1 <- length(xs)
  lF <- lapply(xs, lg$lF)
  l1 <- lapply(xs, lg$l1mF)
  if (!is.null(live)) {
    lF <- Map(`*`, lF, live)
    l1 <- Map(`*`, l1, live)
  }
  E <- vector("list", K1 + 1L)
  E1 <- l1[[1L]]
  if (K1 > 1L) for (j in 2:K1) E1 <- E1 + l1[[j]]
  E[[1L]] <- E1
  for (k in 2:(K1 + 1L)) {
    E[[k]] <- E[[k - 1L]] + lF[[k - 1L]] - l1[[k - 1L]]
  }
  E
}', '  q <- ord_q(lk)
  K1 <- length(xs)
  E <- vector("list", K1 + 1L)
  E[[1L]] <- 0 * xs[[1L]]
  for (k in 2:(K1 + 1L)) {
    qk <- q(xs[[k - 1L]])
    if (!is.null(live)) qk <- qk * live[[k - 1L]]
    E[[k]] <- E[[k - 1L]] + qk
  }
  E
}')
s <- rep1(s, 'ord_log_cdf_pair <- function(lk) {
  q <- lk[["logit_eta"]]
  if (is.null(q)) return(NULL)
  list(', 'ord_log_cdf_pair <- function(lk) {
  q <- ord_q(lk)
  list(')
s <- rep1(s, '  lk_disc <- dpar_link(link_disc, "disc", name, dpar_links_positive)
  Fcdf <- lk$linkinv
  lgm <- ord_log_cdf_pair(lk)', '  lk_disc <- dpar_link(link_disc, "disc", name, dpar_links_positive)
  lgm <- ord_log_cdf_pair(lk)')
s <- rep1(s, '  lg <- if (is.null(lgm) || stopping) lgm else {', '  lg <- if (stopping) lgm else {')
s <- rep1(s, '        return(ord_seq_lpdf_ad(ov$y, dpars[["mu"]], tau, K1,
                               dpars[[".cs"]], Fcdf, stopping = stopping,
                               disc = disc, lg = lg) * ov$keep)', '        return(ord_seq_lpdf_ad(ov$y, dpars[["mu"]], tau, K1,
                               dpars[[".cs"]], lg, disc = disc) * ov$keep)')
s <- rep1(s, '      ind <- ord_indicators(y, K1)
      if (!is.null(lg)) {
        # log F and log(1 - F) straight out of logspace_add: the naive
        # pair is -Inf on whichever side the CDF saturated, which for
        # sratio is the negative eta tail and for cratio its mirror
        return(ord_log_hazard_sum(M, ind, K1, lg$lF, lg$l1mF))
      }
      ones <- rep(1, K1)   # rowSums strips the advector class
      if (stopping) {
        P <- Fcdf(M)
        return(as.vector((log(P) * ind$sel) %*% ones) +
                 as.vector((log(1 - P) * ind$below) %*% ones))
      }
      P <- Fcdf(-M)                            # F(disc (eta + cs - tau))
      as.vector((log(1 - P) * ind$sel) %*% ones) +
        as.vector((log(P) * ind$below) %*% ones)
    }', '      ind <- ord_indicators(y, K1)
      # log F and log(1 - F) straight out of logspace_add: the naive pair
      # is -Inf on whichever side the CDF saturated, which for sratio is
      # the negative eta tail and for cratio its mirror
      ord_log_hazard_sum(M, ind, K1, lg$lF, lg$l1mF)
    }')
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT1 DONE\n")
