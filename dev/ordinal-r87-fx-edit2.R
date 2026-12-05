# Lane ordinal, fix round 1: acat_general_lpdf() and the grouped
# densities without the unreachable plain-difference branches (review
# finding 6), as exact text replacements.
rep1 <- function(s, old, new) {
  hits <- gregexpr(old, s, fixed = TRUE)[[1]]
  if (length(hits) != 1L || hits[1] < 0) {
    stop("not exactly one match: ", substr(old, 1, 60))
  }
  sub(old, new, s, fixed = TRUE)
}
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/families.R"
s <- paste(readLines(f), collapse = "\n")
s <- rep1(s, '  force(tmap)
  q <- lk[["logit_eta"]]
  function(y, dpars, aterms, extra) {', '  force(tmap)
  q <- ord_q(lk)
  function(y, dpars, aterms, extra) {')
s <- rep1(s, '    ov <- osa_unwrap(y)
    if (!is.null(q)) {
      n <- length(if (is.null(ov)) y else ov$y)
      qs <- lapply(xs, function(x) q(x + numeric(n)))
      if (!is.null(ov)) {
        sel <- ord_cat_sel(ov$y, K1 + 1L)
        out <- 0
        for (k in seq_len(K1 + 1L)) {
          out <- out + sel[[k]] * acat_general_lp(qs, k)
        }
        return(out * ov$keep)
      }
      "[<-" <- RTMB::ADoverload("[<-")
      out <- 0 * qs[[1L]]
      for (k in seq_len(K1 + 1L)) {
        rows <- which(y == k)
        if (!length(rows)) next
        out[rows] <- acat_general_lp(lapply(qs, function(v) v[rows]), k)
      }
      return(out)
    }
    E <- acat_general_E(xs, lk)
    sel <- if (is.null(ov)) {
      lapply(seq_len(K1 + 1L), function(k) as.numeric(y == k))
    } else {
      ord_cat_sel(ov$y, K1 + 1L)
    }
    num <- 0
    den <- NULL
    for (k in seq_len(K1 + 1L)) {
      num <- num + sel[[k]] * E[[k]]
      den <- if (is.null(den)) E[[k]] else RTMB::logspace_add(den, E[[k]])
    }
    out <- num - den
    if (is.null(ov)) out else out * ov$keep
  }
}', '    ov <- osa_unwrap(y)
    n <- length(if (is.null(ov)) y else ov$y)
    qs <- lapply(xs, function(x) q(x + numeric(n)))
    if (!is.null(ov)) {
      sel <- ord_cat_sel(ov$y, K1 + 1L)
      out <- 0
      for (k in seq_len(K1 + 1L)) {
        out <- out + sel[[k]] * acat_general_lp(qs, k)
      }
      return(out * ov$keep)
    }
    "[<-" <- RTMB::ADoverload("[<-")
    out <- 0 * qs[[1L]]
    for (k in seq_len(K1 + 1L)) {
      rows <- which(y == k)
      if (!length(rows)) next
      out[rows] <- acat_general_lp(lapply(qs, function(v) v[rows]), k)
    }
    out
  }
}')
writeLines(strsplit(s, "\n")[[1]], f)

f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/thres.R"
s <- paste(readLines(f), collapse = "\n")
s <- rep1(s, '  Fcdf <- link$linkinv
  q <- link[["logit_eta"]]
  lg <- ord_log_cdf_pair(link)
  # the stopping and continuing log-probabilities as functions of the
  # `tau_j - eta` column, exactly as fam_sratio() and fam_cratio() form
  # them: log space where the link has a log-odds form
  hz <- switch(family,
    sratio = if (!is.null(lg)) {
      list(stop = lg$lF, go = lg$l1mF)
    } else {
      list(stop = function(x) log(Fcdf(x)),
           go = function(x) log(1 - Fcdf(x)))
    },
    cratio = if (!is.null(lg)) {
      list(stop = function(x) lg$l1mF(-x), go = function(x) lg$lF(-x))
    } else {
      list(stop = function(x) log(1 - Fcdf(-x)),
           go = function(x) log(Fcdf(-x)))
    },
    NULL)', '  q <- ord_q(link)
  lg <- ord_log_cdf_pair(link)
  # the stopping and continuing log-probabilities as functions of the
  # `tau_j - eta` column, exactly as fam_sratio() and fam_cratio() form
  # them, in log space
  hz <- switch(family,
    sratio = list(stop = lg$lF, go = lg$l1mF),
    cratio = list(stop = function(x) lg$l1mF(-x),
                  go = function(x) lg$lF(-x)),
    NULL)')
s <- rep1(s, '      cumulative = thres_lpdf_cumulative(y, eta, tau, s, nk, Fcdf, q,
                                         disc,', '      cumulative = thres_lpdf_cumulative(y, eta, tau, s, nk, q, disc,')
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT2 DONE\n")
