# rel085 key-table copy (lane aldglobal) of dev/aldglobal-common.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - lane_lib: rellib-r24 (was wt-aldglobal-lib); lane .libPaths = c(rellib-r24, user lib) (was lane, rellib-r23, user lib); base unchanged
# ----- original script follows -----
# Lane aldglobal: shared setup for the lane's probe scripts.
#   source("dev/aldglobal-common.R") after setting `lib_arg` to "base"
#   (rellib-r23, frmtmb 0.84.0) or "lane" (wt-aldglobal-lib before it).
base_lib <- "C:/Users/adf44/source/r/rellib-r23"
user_lib <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
lane_lib <- "C:/Users/adf44/source/r/rellib-r24"
if (!exists("lib_arg")) lib_arg <- commandArgs(TRUE)[1]
.libPaths(if (identical(lib_arg, "base")) c(base_lib, user_lib) else
  c(lane_lib, user_lib))
suppressMessages(library(frmtmb))
suppressMessages(library(quantreg))
options(frmtmb.notices = FALSE, width = 140)
cat("lib:", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
`%||%` <- function(a, b) if (is.null(a)) b else a

# Run expr, keeping every warning and message with its class.
cap <- function(expr) {
  w <- character(); wc <- character(); m <- character(); mc <- character()
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(z) {
      w <<- c(w, gsub("\\s+", " ", conditionMessage(z)))
      wc <<- c(wc, class(z)[1])
      invokeRestart("muffleWarning")
    },
    message = function(z) {
      m <<- c(m, gsub("\\s+", " ", conditionMessage(z)))
      mc <<- c(mc, class(z)[1])
      invokeRestart("muffleMessage")
    })
  list(v = v, w = w, wc = wc, m = m, mc = mc)
}

# The asymmetric Laplace log likelihood, with weights.
ald_ll <- function(y, mu, s, p, w = 1) {
  r <- y - mu
  sum(w * (log(p) + log1p(-p) - log(s) - r * (p - (r < 0)) / s))
}

# Location coefficients of a weighted check-function fit with a quantile
# per row (the per-row form by the augmented-row trick of the alapse
# review).
rq_b <- function(y, X, w, p) {
  if (length(unique(p)) == 1L) {
    return(suppressWarnings(quantreg::rq.wfit(X, y, tau = p[1], weights = w,
                                              method = "br"))$coefficients)
  }
  cc <- colSums(w * (2 * p - 1) * X)
  M <- 1e4 * (1 + max(abs(y)))
  suppressWarnings(quantreg::rq.wfit(rbind(X, cc), c(y, M), tau = 0.5,
                                     weights = c(w, 1),
                                     method = "br"))$coefficients
}

# Alternating maximization from one start: rq at the current scale and
# quantile, then BFGS on the scale and quantile coefficients. `fq` is a
# fixed quantile (NULL when Xq's coefficients are estimated).
alt_max <- function(y, X, Xs, Xq, bs, bq, fq = NULL) {
  qof <- function(bq) if (is.null(fq)) plogis(drop(Xq %*% bq)) else
    rep(fq, length(y))
  ll_of <- function(b, bs, bq) {
    ald_ll(y, drop(X %*% b), exp(drop(Xs %*% bs)), qof(bq))
  }
  ks <- length(bs)
  cur <- -Inf
  b <- NULL
  for (it in 1:300) {
    b <- rq_b(y, X, 1 / exp(drop(Xs %*% bs)), qof(bq))
    o <- optim(c(bs, bq), function(t) -ll_of(b, t[seq_len(ks)],
                                             t[-seq_len(ks)]),
               method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
    bs <- o$par[seq_len(ks)]
    bq <- o$par[-seq_len(ks)]
    new <- ll_of(b, bs, bq)
    if (abs(new - cur) < 1e-11) { cur <- new; break }
    cur <- new
  }
  list(ll = cur, b = b, bs = bs, bq = bq)
}
