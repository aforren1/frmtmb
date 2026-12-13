# Review of the flat-rule defect fixes (A gp term hold, B mixture record
# pars, C SE first) and the quadrature settle fix (D), on rellib-r30.
#   Rscript dev/rel089-flatfix/review/probe11.R <sections, e.g. A,B,C,D>
a <- commandArgs(TRUE)
secs <- strsplit(if (length(a)) a[1] else "A,B,C,D", ",")[[1]]
.libPaths(c(Sys.getenv("PROBE_LIB", "C:/Users/adf44/source/r/rellib-r30"), "C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    format(file.mtime(system.file("R", "frmtmb.rdb", package = "frmtmb"))),
    "| BLAS:", extSoftVersion()[["BLAS"]], "| La:", La_library(), "\n")
`%||%` <- function(x, y) if (is.null(x)) y else x
cap <- function(expr) {
  w <- character(0); m <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
    message = function(x) { m <<- c(m, conditionMessage(x)); invokeRestart("muffleMessage") })
  list(value = v, warn = w, msg = m)
}
short <- function(x, n = 160) substr(gsub("[[:space:]]+", " ", x), 1, n)
show_cert <- function(fit, lab) {
  ce <- fit$cert
  fl <- ce$evidence$flat
  cat(sprintf("  [%s] level %s; se state %s; flat run %s flat %s ratio %.3g coords %s se_first %s\n",
              lab, ce$level, ce$evidence$se, fl$run, fl$flat, fl$ratio %||% NA,
              fl$coords %||% NA, format(fl$se_first %||% NA)))
  for (r in names(ce$reasons)) {
    cat("    record", r, ce$reasons[[r]]$level, "pars:",
        paste(ce$reasons[[r]]$pars, collapse = ", "), "\n")
  }
}
show_w <- function(r, lab) {
  for (x in r$warn) cat("   ", lab, "WARN:", short(x), "\n")
  for (x in r$msg) cat("   ", lab, "MSG:", short(x), "\n")
}
# natural reading over `free` (positions)
nat <- function(fit, free) {
  H <- ns$cert_flat_hessian(fit$obj, fit$opt$par)$H
  ns$cert_flat_read(H[free, free, drop = FALSE])
}
loads <- function(fit, H, k = 4) {
  on <- ns$cert_flat_names(fit)
  ok <- is.finite(diag(H)) & abs(diag(H)) > 0 & apply(is.finite(H), 1, all)
  if (any(!ok)) cat("    rows with zero or non-finite curvature:", paste(on[!ok], signif(diag(H)[!ok], 3), collapse = "; "), "\n")
  H <- H[ok, ok]; on <- on[ok]
  Hs <- (H + t(H)) / 2
  D <- sqrt(abs(diag(Hs)))
  e <- eigen(Hs / outer(D, D), symmetric = TRUE)
  r <- e$values / max(abs(e$values))
  for (j in which(r < 1e-5)) {
    v <- e$vectors[, j]
    o <- order(-abs(v))[1:min(8, length(v))]
    cat(sprintf("    eigen %d ratio %.3g: %s\n", j, r[j],
                paste(sprintf("%s %.3f", on[o], v[o]), collapse = "; ")))
  }
  invisible(e)
}

## A: a gp() record holds every block whose label matches
if ("A" %in% secs) {
  cat("\n######## A: gp term label hold\n")
  set.seed(5)
  d <- data.frame(x = round(stats::runif(60, 0, 6), 1),
                  f = factor(rep(c("a", "b", "c"), length.out = 60)))
  d$y <- 0.5 + ifelse(d$f == "a", sin(d$x),
                      ifelse(d$f == "b", cos(d$x), 0.2 * d$x)) +
    stats::rnorm(60, 0, 0.3)
  set.seed(31)
  d$y2 <- 1 + cos(d$x) * (d$f == "a") + stats::rnorm(60, 0, 0.4)
  set.seed(32)
  d$z <- 1
  d$yn <- exp(0.4) * (1.5 + 0.6 * sin(d$x)) + stats::rnorm(60, 0, 0.3)
  set.seed(33)
  d$ys <- 1 + 1.5 * sin(d$x) + stats::rnorm(60, 0, 0.3)
  forms <- list(
    # ys's own gp is not white; y2's is, and shares the label
    A3 = mvbf(bf(ys ~ gp(x, k = 6)), bf(y2 ~ gp(x, k = 6))) + set_rescor(FALSE),
    # two fields of one label, identical basis and kernel (c written two
    # ways, which the label leaves out): their sds trade exactly
    A4solo = bf(ys ~ gp(x, k = 6, c = 5/4) + gp(x, k = 6, c = 1.25)),
    A4 = mvbf(bf(ys ~ gp(x, k = 6, c = 5/4) + gp(x, k = 6, c = 1.25)),
              bf(y2 ~ gp(x, k = 6))) + set_rescor(FALSE),
    A0 = NULL,
    A1 = mvbf(bf(yn ~ a * exp(b * z), a ~ gp(x, k = 6), b ~ 1, nl = TRUE),
              bf(y2 ~ gp(x, k = 6))) + set_rescor(FALSE),
    A1solo = bf(yn ~ a * exp(b * z), a ~ gp(x, k = 6), b ~ 1, nl = TRUE),
    A2 = mvbf(bf(yn ~ a * exp(b * z), a ~ gp(x, k = 6), b ~ 1, nl = TRUE),
              bf(y2 ~ gp(x, k = 6), sigma ~ gp(x, k = 6))) + set_rescor(FALSE))
  for (nm in names(forms)) {
    cat("\n== ", nm, ":", deparse1(forms[[nm]]$formula %||% "")[1], "\n")
    r <- cap(frm(forms[[nm]], data = d, family = gaussian()))
    if (inherits(r$value, "error")) { cat("  ERROR", short(conditionMessage(r$value), 300), "\n"); next }
    fit <- r$value
    show_w(r, "fit")
    show_cert(fit, nm)
    on <- ns$outer_par_names(fit)
    lab <- ns$cert_flat_names(fit)
    np <- length(on)
    ex <- ns$cert_flat_explained(fit)
    cat("  held:", paste(lab[ex], collapse = ", "), "\n")
    for (bk in fit$frame$re_blocks) {
      if (!bk$covstruct %in% c("gp", "hsgp")) next
      cat(sprintf("  block %s (resp %s dpar %s) group_name '%s'\n", bk$label %||% "?",
                  bk$resp %||% "?", bk$dpar %||% "?", bk$group_name %||% ""))
    }
    # the reading without any gp term hold (what the rule read before A)
    gpp <- tryCatch(ns$cert_flat_gp_terms(fit, unique(vapply(fit$frame$re_blocks, function(b) b$group_name %||% "", ""))), error = function(e) integer(0))
    cache <- fit$cache
    an <- cache$se_fit_an %||% cache$se_analysis
    nms0 <- c(cache$cert_named, names(an$lost), names(cache$sdr$se_lost),
              tryCatch(ns$se_explained_pars(fit)$pars, error = function(e) character(0)))
    hit0 <- on %in% nms0 | lab %in% nms0
    free0 <- which(!hit0)
    free1 <- setdiff(seq_len(np), ex)
    H <- ns$cert_flat_hessian(fit$obj, fit$opt$par)$H
    r0 <- ns$cert_flat_read(H[free0, free0, drop = FALSE])
    r1 <- ns$cert_flat_read(H[free1, free1, drop = FALSE])
    cat(sprintf("  natural reading without the gp hold: %.3g (flat %s, %d free); with it: %.3g (%d free)\n",
                r0$ratio, r0$flat, length(free0), r1$ratio, length(free1)))
    if (isTRUE(r0$flat)) {
      N <- r0$vec / r0$scale
      Hs <- (H + t(H)) / 2; D <- sqrt(abs(diag(Hs)))[free0]
      Q <- qr.Q(qr(N * D)); ld <- sqrt(rowSums(Q^2))
      cat("    loads >0.1 without the hold:", paste(lab[free0][ld > 0.1], signif(ld[ld > 0.1], 3), collapse = "; "), "\n")
    }
    se <- tryCatch(suppressWarnings(sqrt(diag(vcov(fit, full = TRUE)))), error = function(e) NULL)
    if (!is.null(se)) cat("  vcov(full) SE:", paste(names(se), signif(se, 4), collapse = "  "), "\n")
    gp <- tryCatch(suppressWarnings(summary(fit)$gp), error = function(e) NULL)
    if (!is.null(gp)) cat("  summary gp Est.Error:", paste(rownames(gp), signif(gp[, "Est.Error"], 4), collapse = "  "), "\n")
    if (nm %in% c("A4solo", "A4")) {
      p <- fit$opt$par
      isd <- grep("^sdgp\\(", lab); isd <- isd[!grepl("y2", lab[isd])][1:2]
      il <- grep("^lscale\\(", lab); il <- il[!grepl("y2", lab[il])][1:2]
      cat("  trade pars:", lab[isd], "| sds", signif(exp(p[isd]), 5), "| lscales", signif(exp(p[il]), 5), "\n")
      T2 <- sum(exp(2 * p[isd]))
      f0 <- as.numeric(fit$obj$fn(p))
      dv <- vapply(c(0.1, 0.3, 0.5, 0.7, 0.9), function(w) {
        q <- p; q[isd[1]] <- 0.5 * log(w * T2); q[isd[2]] <- 0.5 * log((1 - w) * T2)
        as.numeric(fit$obj$fn(q)) - f0
      }, 0)
      cat("  objective along the sd circle, w = 0.1 .. 0.9:", paste(signif(dv, 3), collapse = " "), "\n")
    }
    # an exact symmetry of the nl response: a -> c a (intercept and field),
    # b -> b - log c (z = 1)
    if (nm %in% c("A1", "A1solo", "A2")) {
      p <- fit$opt$par
      ia <- grep("^a_", lab)
      ib <- grep("^b_", lab)
      isd <- grep("^sdgp\\(.*_a?gpx\\)$|^sdgp\\(a", lab)
      isd <- isd[grepl("yn|_a_|a_gp|^sdgp\\(a", lab[isd])]
      cat("  path pars:", lab[ia], "|", lab[ib], "|", lab[isd], "\n")
      f0 <- as.numeric(fit$obj$fn(p))
      dv <- vapply(c(0.5, 0.9, 1.1, 2), function(cc) {
        q <- p
        q[ia] <- p[ia] * cc
        q[ib] <- p[ib] - log(cc)
        q[isd] <- p[isd] + log(cc)
        as.numeric(fit$obj$fn(q)) - f0
      }, 0)
      cat("  objective along (a * c, b - log c, sdgp(a) * c), c = 0.5 0.9 1.1 2:",
          paste(signif(dv, 3), collapse = " "), "\n")
    }
  }
}

## B: the mixture pin
if ("B" %in% secs) {
  cat("\n######## B: mixture\n")
  set.seed(20261005 + 31)
  n <- 400
  x <- rnorm(n)
  invisible(list(rnorm(n), sample(c("a", "b"), n, TRUE), rbinom(n, 1, 0.4),
                 rlogis(n), runif(n), runif(n, 0.5, 2)))
  cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
  lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
  d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
  r <- cap(frm(bf(y ~ x), family = mixture(cumulative("probit"),
                                         sratio("cloglog"), acat()), data = d))
  fit <- r$value
  show_w(r, "fit")
  cat("  code", fit$opt$convergence, fit$opt$message, "objective", format(fit$opt$objective, digits = 12), "\n")
  show_cert(fit, "B")
  on <- ns$outer_par_names(fit)
  lab <- ns$cert_flat_names(fit)
  cat("  outer:", paste(seq_along(lab), lab, sprintf("%.4g", fit$opt$par), collapse = "; "), "\n")
  an <- fit$cache$se_fit_an %||% fit$cache$se_analysis
  cat("  SE check tier", an$tier, "lost", paste(names(an$lost), an$lost, sep = ":", collapse = ","), "\n")
  H <- ns$cert_flat_hessian(fit$obj, fit$opt$par)$H
  cat("  full natural Hessian, flat eigenvectors:\n")
  e <- loads(fit, H)
  # what the rule read before B: the record without pars
  held <- fit$cert$reasons$ord_unplaced$pars
  cn <- fit$cache$cert_named
  heldo <- on[on %in% held | lab %in% held]
  cat("  ord_unplaced holds (outer):", paste(lab[on %in% heldo], collapse = ", "), "\n")
  fit$cache$cert_named <- setdiff(cn, c(held, heldo, lab[on %in% heldo]))
  pre <- ns$cert_flat_check(fit)
  fit$cache$cert_named <- cn
  cat(sprintf("  pre-B rule: flat %s ratio %.3g coords %s pars %s\n", pre$flat, pre$ratio,
              pre$coords, paste(pre$pars, collapse = ", ")))
  sdr <- suppressWarnings(ns$sdr_of(fit))
  V0 <- sdr$cov.fixed
  cat("  shown now: sqrt diag cov.fixed:", paste(lab, signif(sqrt(pmax(diag(V0), 0)), 4),
                                                ifelse(diag(V0) < 0, "(neg)", ""), collapse = "  "), "\n")
  if (isTRUE(pre$flat)) {
    N <- attr(pre$pars, "null"); Hh <- attr(pre$pars, "hess")
    outer_named <- attr(pre$pars, "outer")
    lost <- names(sdr$se_lost)
    s2 <- sdr; s2$se_lost <- s2$se_lost[!s2$se_lost %in% "flat"]
    s2 <- ns$sdr_flat_lost(fit, s2, outer_named, N, Hh)
    v <- diag(s2$cov.fixed)
    cat("  pre-B shown (sdr_flat_lost): ", paste(lab, signif(v, 4), collapse = "  "), "\n")
    keep <- setdiff(seq_along(on), match(names(sdr$se_lost), on))
    kc <- ns$flat_kept_cov(Hh, N, keep)
    if (!is.null(kc)) cat("  flat_kept_cov diag (kept):", paste(lab[keep], signif(diag(kc$V), 4), collapse = "  "), "\n")
    else cat("  flat_kept_cov: NULL\n")
  }
  # mu2's variance from the full Hessian: plain inverse, and with the
  # component-1 flat directions removed (all eigenvalues < 1e-5)
  okr <- is.finite(diag(H)) & abs(diag(H)) > 0
  Hs <- (H + t(H)) / 2; Hs <- Hs[okr, okr]; D <- sqrt(abs(diag(Hs)))
  ee <- eigen(Hs / outer(D, D), symmetric = TRUE)
  rr <- ee$values / max(abs(ee$values))
  keepv <- rr >= 1e-5
  Vp <- (ee$vectors[, keepv, drop = FALSE] %*% diag(1 / ee$values[keepv], sum(keepv)) %*% t(ee$vectors[, keepv, drop = FALSE])) / outer(D, D)
  Vi <- tryCatch(solve(Hs), error = function(e) NULL)
  cat("  SE from pseudo-inverse without eigen < 1e-5:", paste(lab[okr], signif(sqrt(pmax(diag(Vp), 0)), 4), collapse = "  "), "\n")
  if (!is.null(Vi)) cat("  SE from plain inverse:", paste(lab[okr], signif(sqrt(abs(diag(Vi))), 4), ifelse(diag(Vi) < 0, "(neg)", ""), collapse = "  "), "\n")
  for (x in r$warn) cat("  FULL WARN:", gsub("[[:space:]]+", " ", x), "\n")
  om <- ns$outer_par_map(fit)
  cat("  outer map comp:", paste(om$names, om$comp, sep = "=", collapse = " "), "\n")
  # with component 1 alone held (its mu, disc and thresholds), and with
  # the record's set: the reading of the rest
  c1 <- which(grepl("^mu1_", lab) | grepl("mu1_Intercept", lab))
  for (hs in list(list("component 1 alone", c1), list("record's set", which(on %in% heldo)),
                  list("record's set + SE lost", unique(c(which(on %in% heldo), match(names(an$lost), on)))))) {
    free <- setdiff(seq_along(on), hs[[2]])
    rd <- ns$cert_flat_read(H[free, free, drop = FALSE])
    cat(sprintf("  held %s (%s): ratio %.3g flat %s; free: %s\n", hs[[1]], paste(lab[hs[[2]]], collapse = ","),
                rd$ratio, rd$flat, paste(lab[free], collapse = ",")))
    if (isTRUE(rd$flat)) {
      Hs2 <- (H + t(H)) / 2; D2 <- sqrt(abs(diag(Hs2)))[free]
      Q <- qr.Q(qr((rd$vec / rd$scale) * D2)); ld <- sqrt(rowSums(Q^2))
      cat("    loads:", paste(lab[free], signif(ld, 3), collapse = "; "), "\n")
    }
  }
  vv <- suppressWarnings(vcov(fit))
  cat("  vcov() SE:", paste(rownames(vv), signif(sqrt(diag(vv)), 4), collapse = "  "), "\n")
}

## C: SE first
if ("C" %in% secs) {
  cat("\n######## C: SE first\n")
  real_at_fit <- get("se_check_at_fit", ns)
  wait <- function(on) {
    assignInNamespace("se_check_at_fit", if (on) function(fit) FALSE else real_at_fit, ns)
  }
  report <- function(lab, expr, extra = NULL) {
    cat("\n== ", lab, "\n")
    r <- cap(expr)
    if (inherits(r$value, "error")) { cat("  ERROR", short(conditionMessage(r$value), 300), "\n"); return(invisible(NULL)) }
    fit <- r$value
    show_w(r, "fit")
    show_cert(fit, "at fit")
    po <- capture.output(print(fit))
    cat("  print line:", grep("ertif|level|undeterm|edge", po, value = TRUE)[1] %||% "(none)", "\n")
    v <- cap(vcov(fit, full = TRUE))
    show_w(v, "vcov")
    se <- sqrt(abs(diag(v$value)))
    cat("  vcov(full) SE:", paste(names(se), signif(se, 4), collapse = "  "), "\n")
    fc <- ns$fit_cert(fit)
    cat("  after first use: level", fc$level, "records", paste(names(fc$reasons), collapse = ","), "\n")
    if (is.function(extra)) extra(fit)
    invisible(fit)
  }
  # C1: the test's degree-8 polynomial with (1 | g), waiting
  set.seed(1)
  d <- data.frame(x = stats::runif(300, 1, 2), g = factor(rep(1:20, length.out = 300)))
  d$y <- sin(3 * d$x) + stats::rnorm(300, 0, 0.3)
  for (j in 1:8) d[[paste0("x", j)]] <- d$x^j
  wait(TRUE)
  report("C1 poly8 + (1|g), waiting", frm(y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + (1 | g), data = d))
  # C2-C4: an exact alias of two group sds (g2 relabels g), eight
  # independent covariates so the fit has 12 outer parameters
  alias_data <- function(seed, sdg) {
    set.seed(seed)
    n <- 300L
    d <- data.frame(g = factor(rep(1:30, length.out = n)))
    for (j in 1:8) d[[paste0("x", j)]] <- stats::rnorm(n)
    d$g2 <- factor(paste0("h", as.integer(d$g)))
    d$y <- 1 + 0.5 * d$x1 + stats::rnorm(30L, 0, sdg)[d$g] + stats::rnorm(n, 0, 0.5)
    d
  }
  fo <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + (1 | g) + (1 | g2)
  walk <- function(fit) {
    p <- fit$opt$par; it <- which(names(p) == "theta")[1:2]
    T2 <- sum(exp(2 * p[it]))
    f0 <- fit$opt$objective
    nll <- vapply(c(0.1, 0.5, 0.9), function(w) {
      q <- p; q[it[1]] <- 0.5 * log(w * T2); q[it[2]] <- 0.5 * log((1 - w) * T2)
      as.numeric(fit$obj$fn(q))
    }, 0)
    cat("  sds", paste(signif(exp(p[it]), 4), collapse = ", "),
        "; objective at split w = 0.1 0.5 0.9 minus fit's:", paste(signif(nll - f0, 3), collapse = " "), "\n")
    an <- fit$cache$se_fit_an %||% fit$cache$se_analysis
    cat("  SE analysis tier", an$tier %||% NA, "lost", paste(names(an$lost), an$lost, sep = ":", collapse = ","), "\n")
  }
  for (seed in c(3, 4)) for (sdg in c(0.7, 0)) for (w in c(TRUE, FALSE)) {
    wait(w)
    report(sprintf("C2 alias seed %d sd_g %.1f %s", seed, sdg, if (w) "WAITING" else "at fit"),
           frm(fo, data = alias_data(seed, sdg)), walk)
  }
  # C5: the nonlinear ridge of probe7 (seed 77, kt 40), waiting and not
  source("dev/fitcorpus/lib.R")
  cs <- fc_load_cases("d-nl-ridge-weakprior")[[1]]
  form <- bf(y ~ c0 + exp(a)^k, c0 ~ 1 + x, a ~ 1 + (1 | g), k ~ 1, nl = TRUE)
  pr <- set_prior("normal(0.5, 1000)", nlpar = "k")
  fit_kt <- function(d, kt) {
    opt <- function(par, fn, gr, lower, upper, control) {
      o <- stats::nlminb(par, fn, gr, control = list(iter.max = 1000, eval.max = 2000))
      p <- o$par; ia <- 3L; ik <- 4L; it <- length(p)
      s <- p[ik] / kt
      p[ia] <- p[ia] * s; p[ik] <- kt; p[it] <- p[it] + log(abs(s))
      list(par = p, objective = fn(p), convergence = 0L, message = "relative convergence (4)")
    }
    f0 <- suppressWarnings(suppressMessages(frm(form, data = d, prior = pr,
              control = frmtmb_control(optimizer = opt, restarts = 0))))
    est <- f0$estimates[c("beta", "betad", "theta")]
    frm(form, data = d, prior = pr, start = est, control = frmtmb_control(restarts = 0))
  }
  for (seed in c(77, 81)) for (w in c(TRUE, FALSE)) {
    wait(FALSE)
    dd <- cs$data(seed)
    wait(w)
    report(sprintf("C5 ridge seed %d kt 40 %s", seed, if (w) "WAITING" else "at fit"), fit_kt(dd, 40))
  }
  wait(FALSE)
}

## D: quadrature settle
if ("D" %in% secs) {
  cat("\n######## D: quadrature settle\n")
  set.seed(6)
  n <- 200
  xs <- -abs(rnorm(n)) * 3
  y <- xs + (abs(rnorm(n)) - sqrt(2 / pi)) * 1.5 + rnorm(n, 0, 0.3)
  dd <- data.frame(y = y, xs = xs, g = factor(rep(1:20, length.out = n)))
  m3 <- mean((y - mean(y))^3) / stats::sd(y)^3
  bad <- list(betad = c(log(stats::sd(y)), 2 * sign(m3) + 0.5 * m3))
  fo <- bf(y ~ xs + (1 | g), sigma ~ 1, alpha ~ 1)
  for (lab in c("f0", "f1")) {
    r <- cap(if (lab == "f0") frm(fo, family = skew_normal(), data = dd, quadrature = TRUE)
             else frm(fo, family = skew_normal(), data = dd, quadrature = TRUE, start = bad))
    fit <- r$value
    cat("\n== sn", lab, "\n")
    show_w(r, "fit")
    cat(sprintf("  code %s (%s); logLik %.10f; quad_settle %s; sd_escape %s\n",
                fit$opt$convergence, fit$opt$message, as.numeric(logLik(fit)),
                paste(names(fit$opt$quad_settle), signif(fit$opt$quad_settle, 3), collapse = " "),
                paste(names(unlist(fit$opt$sd_escape)), format(unlist(fit$opt$sd_escape), digits = 3), collapse = " ")))
    show_cert(fit, lab)
    ev <- fit$cert$evidence
    cat(sprintf("  evidence: code %s max_grad %.3g newton_gain %.3g at_max %s\n",
                ev$code, ev$max_grad, ev$newton_gain, ev$at_max))
    po <- capture.output(print(fit)); cat("  print:", paste(head(po, 3), collapse = " / "), "\n")
    so <- cap(capture.output(summary(fit))); show_w(so, "summary")
    cat("  summary lines with conv/cert:", paste(grep("onverg|ertif|level", so$value, value = TRUE), collapse = " / "), "\n")
    dg <- cap(capture.output(diagnose(fit))); show_w(dg, "diagnose")
    cat("  diagnose:", paste(head(dg$value, 6), collapse = " / "), "\n")
  }
}
cat("\nPROBE11 DONE\n")
