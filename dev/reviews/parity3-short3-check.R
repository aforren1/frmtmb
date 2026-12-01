# Third short check of lane parity3 (fix round 3, T1).
# (1) 3990 levels, whitened REML (the parity3-short2-bigwhite.R design):
#     time of sdr_of(), then ranef() and coef() on the formed sdreport,
#     peak R heap, and how many times joint_cov_whole() runs.
# (3) whitened REML fits that lost an SE, hold a factor, or carry
#     cov_fixed_prop: the route, and coef()/ranef() against fitted()
#     (the repaired get_joint_cov() path).
# (4) the new structural test's logic on the fix-round-2 re_cov_ctx()
#     (its text, injected into this process's namespace) and on the
#     lane's: joint_cov_whole() replaced by a stop.
#   Rscript dev/reviews/parity3-short3-check.R > \
#     dev/reviews/parity3-short3-check.txt 2>&1
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
`%||%` <- function(a, b) if (is.null(a)) b else a
put <- function(name, f) {
  unlockBinding(name, ns)
  assign(name, f, envir = ns)
  lockBinding(name, ns)
}
cap <- function(e) {
  ws <- character()
  v <- withCallingHandlers(tryCatch(e, error = function(c) c),
    warning = function(w) {
      ws <<- c(ws, class(w)[1])
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, ws = unique(ws))
}
peak_mb <- function() sum(gc()[, 6L])
timed <- function(label, expr) {
  invisible(gc(reset = TRUE))
  t <- system.time(val <- suppressWarnings(expr))[["elapsed"]]
  cat(sprintf("  %-22s %7.2f s   peak heap %6.0f MB\n", label, t, peak_mb()))
  invisible(val)
}
orig_jcw <- get("joint_cov_whole", ns)
n_jcw <- 0L
put("joint_cov_whole", function(...) {
  n_jcw <<- n_jcw + 1L
  orig_jcw(...)
})

# ---- (1)
cat("## (1) 3990 levels, REML, poly(x, 7, raw = TRUE) + (1 | g)\n")
set.seed(7)
L <- 3990L
n <- 3L * L
g <- factor(rep(seq_len(L), each = 3L))
x <- runif(n, 0, 10)
y <- 1 + 0.3 * x - 0.02 * x^2 + rnorm(L, 0, 0.7)[g] + rnorm(n)
dd <- data.frame(y, x, g)
fit <- timed("frm()", suppressMessages(
  frm(bf(y ~ poly(x, 7, raw = TRUE) + (1 | g)), family = gaussian(),
      data = dd, REML = TRUE)))
sdr <- timed("sdr_of() (first)", get("sdr_of", ns)(fit))
cat("  route", get("re_cov_ctx", ns)(fit)$route, " joint_root",
    !is.null(sdr$joint_root), " rows attr",
    length(attr(sdr$joint_root, "rows")), "\n")
n_jcw <- 0L
re <- timed("ranef()", ranef(fit))
cf <- timed("coef()", coef(fit))
re2 <- timed("ranef() again", ranef(fit))
cat("  joint_cov_whole() calls during the three:", n_jcw, "\n")
nd <- data.frame(x = 0, g = factor(levels(g)[1:50], levels(g)))
fv <- suppressWarnings(fitted(fit, newdata = nd, scale = "linear"))
cat(sprintf("  coef Intercept / fitted - 1 over 50 levels: %.2e; NA cells %d\n",
            max(abs(cf$g[1:50, "Est.Error", "Intercept"] /
                      fv[, "Est.Error"] - 1)),
            sum(is.na(cf$g[, "Est.Error", ]))))
rm(fit, sdr, re, cf, re2)
invisible(gc())

# ---- (3)
cat("\n## (3) whitened REML fits with a repair\n")
probe <- function(label, fit) {
  if (inherits(fit, "error")) {
    cat(label, "FIT ERROR", conditionMessage(fit), "\n")
    return(invisible())
  }
  s <- get("sdr_of", ns)(fit)
  n_jcw <<- 0L
  route <- get("re_cov_ctx", ns)(fit)$route %||% "NULL"
  cf <- cap(coef(fit))
  re <- cap(ranef(fit))
  gl <- levels(fit$data$g %||% d3$g)
  nd <- data.frame(x = 0, x2 = 0, g = factor(gl, gl))
  fv <- cap(fitted(fit, newdata = nd, scale = "linear"))
  a <- cf$v$g[, "Est.Error", "Intercept"]
  b <- fv$v[, "Est.Error"]
  ok <- is.finite(a) & is.finite(b)
  cat(sprintf(paste0("%-26s whiten %s joint_root %s se_lost [%s] prop %s ",
                     "root %s -> route %s, joint_cov_whole() %d\n"),
              label, !is.null(fit$beta_whiten), !is.null(s$joint_root),
              paste(names(s$se_lost), collapse = ","),
              !is.null(s$cov_fixed_prop), !is.null(s$cov_fixed_root),
              route, n_jcw))
  cat(sprintf(paste0("    coef Intercept vs fitted: NaN %d/%d vs %d/%d; ",
                     "max |ratio - 1| %s; ranef NaN %d; warnings %s\n"),
              sum(is.nan(a)), length(a), sum(is.nan(b)), length(b),
              if (any(ok)) format(max(abs(a[ok] / b[ok] - 1)), digits = 3)
              else "-", sum(is.nan(re$v$g[, "Est.Error", ])),
              paste(unique(c(cf$ws, re$ws, fv$ws)), collapse = ",")))
}
mkd <- function(seed, sdg, het = 0) {
  set.seed(seed)
  n <- 240
  g <- factor(rep(1:24, each = 10))
  x <- runif(n, 0, 30)
  x2 <- runif(n, 0, 30)
  y <- 1 + 0.3 * x / 30 - 0.2 * (x / 30)^2 + rnorm(24, 0, sdg)[g] +
    rnorm(n, 0, 0.4 * exp(het * (x2 / 30 - 0.5)))
  data.frame(x, x2, y, g)
}
d3 <- mkd(81, 0)          # no group variance: the sd goes to its edge
probe("lost sd (sd_g = 0)", cap(frm(bf(y ~ poly(x, 7, raw = TRUE) +
                                         (1 | g)), family = gaussian(),
                                      data = d3, REML = TRUE))$v)
d3 <- mkd(82, 0.5, het = 1)
probe("sigma ~ poly(x2, 6) (factor?)",
      cap(frm(bf(y ~ poly(x, 7, raw = TRUE) + (1 | g),
                 sigma ~ poly(x2, 6, raw = TRUE)), family = gaussian(),
              data = d3, REML = TRUE))$v)
d3 <- mkd(83, 0.5)
probe("profile, sd_g = 0.5", cap(frm(bf(y ~ poly(x, 8, raw = TRUE) +
                                          (1 | g)), family = gaussian(),
                                       data = d3,
                                       control = frmtmb_control(
                                         profile = TRUE)))$v)
d3 <- mkd(84, 0)
probe("profile, lost sd", cap(frm(bf(y ~ poly(x, 7, raw = TRUE) + (1 | g)),
                                  family = gaussian(), data = d3,
                                  control = frmtmb_control(
                                    profile = TRUE)))$v)

# ---- (4)
cat("\n## (4) the structural test on the fix-round-2 re_cov_ctx()\n")
put("joint_cov_whole", orig_jcw)
cur_ctx <- get("re_cov_ctx", ns)
fr2_ctx <- function(object) {
  sdr <- tryCatch(sdr_of(object), error = keep_missing(NULL))
  if (is.null(sdr)) return(NULL)
  held <- length(frame_latres(object$frame)) > 0L ||
    isTRUE(jcs_white_wanted(object))
  other <- length(sdr$se_lost) > 0L || !is.null(sdr$cov_fixed_root) ||
    !is.null(sdr$cov_fixed_prop) || !is.null(sdr$joint_root) ||
    !is.null(object$beta_whiten)
  if (!held && !other) {
    Q <- tryCatch(joint_precision(object), error = keep_missing(NULL))
    if (is.null(Q) || !any(rownames(Q) == "b")) {
      return(list(route = "nob", names = character(0)))
    }
    Q <- methods::as(Q, "CsparseMatrix")
    L <- tryCatch(Matrix::Cholesky(Q, LDL = FALSE),
                  error = function(e) NULL)
    if (!is.null(L)) {
      nm <- rownames(Q)
      dv <- rep(NA_real_, length(nm))
      bq <- which(nm == "b")
      br <- which(names(sdr$par.random) == "b")
      if (length(bq) == length(br)) {
        dv[bq] <- pmax(sdr$diag.cov.random[br], 0)
      }
      return(list(route = "sparse", names = nm, L = L, dvar = dv))
    }
  }
  if (!held && length(object$obj$env$par) > re_dense_max()) {
    frm_warning("dense limit", call. = FALSE, class = "frmtmb_ranef_dense")
    return(NULL)
  }
  jc <- re_joint_cov(object)
  if (is.null(jc)) return(NULL)
  if (!any(jc$names == "b")) return(list(route = "nob", names = character(0)))
  c(list(route = "jc"), jc)
}
environment(fr2_ctx) <- ns
set.seed(77)
n <- 200
g <- factor(rep(1:20, each = 10))
x <- runif(n, 0, 100)
y <- 1 + 0.3 * x / 100 - 0.2 * (x / 100)^2 + rnorm(20, 0, 0.5)[g] +
  rnorm(n, 0, 0.4)
d <- data.frame(x, y, g)
fit <- suppressMessages(frm(y ~ poly(x, 9, raw = TRUE) + (1 | g), data = d,
                            REML = TRUE))
invisible(get("sdr_of", ns)(fit))
nd <- data.frame(x = 0, g = factor(levels(g), levels(g)))
fv <- fitted(fit, newdata = nd, scale = "linear")
for (arm in c("fix round 2", "lane (fix round 3)")) {
  put("re_cov_ctx", if (arm == "fix round 2") fr2_ctx else cur_ctx)
  fit$cache$Vjoint <- NULL
  put("joint_cov_whole", function(...) stop("joint_cov_whole() was reached"))
  re <- cap(ranef(fit))$v$g
  cf <- cap(coef(fit))$v$g
  put("joint_cov_whole", orig_jcw)
  fin <- all(is.finite(re[, "Est.Error", ]))
  eq <- isTRUE(all.equal(unname(cf[, "Est.Error", "Intercept"]),
                         unname(fv[, "Est.Error"]), tolerance = 1e-10))
  cat(sprintf("  %-20s ranef finite: %s; coef = fitted at 1e-10: %s\n",
              arm, fin, eq))
}
put("re_cov_ctx", cur_ctx)
cat("done\n")
