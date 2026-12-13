# Reviewer of lane cert: what a user sees per level, contradictions between
# conditions and fit$cert$level, tiers, and the certificate's cost.
#   Rscript dev/cert-rev-probe.R lane|base [part]
a <- commandArgs(TRUE)
arm <- a[1]
part <- if (length(a) > 1) a[2] else "all"
libs <- c("C:/Users/adf44/source/r/rellib-r29",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "lane")) libs <- c("C:/Users/adf44/source/r/wt-cert-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
has_cert <- exists("cert_reason", ns)
lab <- function(x) {
  r <- if (has_cert) ns$cert_reason(x) else character(0)
  paste0(class(x)[1L], if (length(r)) paste0("{", paste(r, collapse = "+"), "}"))
}
grab <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(expr, warning = function(x) {
    w[[length(w) + 1L]] <<- x; invokeRestart("muffleWarning")
  }, message = function(x) {
    m[[length(m) + 1L]] <<- x; invokeRestart("muffleMessage")
  })
  list(value = v, w = w, m = m)
}
show <- function(tag, r) {
  cat("\n=====", tag, "\n")
  cat("warnings:", paste(vapply(r$w, lab, ""), collapse = " "), "\n")
  cat("messages:", paste(vapply(r$m, lab, ""), collapse = " "), "\n")
  for (x in c(r$w, r$m)) {
    cat("--- text of", lab(x), ":\n", conditionMessage(x), "\n")
  }
  f <- r$value
  if (!is.null(f$cert)) {
    cat("level:", f$cert$level, " tier:", f$cert$scope$tier, "\n")
  }
}
userview <- function(f) {
  cat("--- print(fit) lines with Certificate:\n")
  out <- utils::capture.output(print(f))
  cat(grep("Certif", out, value = TRUE), sep = "\n")
  s <- grab(utils::capture.output(summary(f)))
  cat("--- summary() lines with Certificate:\n")
  cat(grep("Certif", s$value, value = TRUE), sep = "\n")
  cat("summary() conditions:", paste(vapply(c(s$w, s$m), lab, ""),
                                     collapse = " "), "\n")
  d <- grab(utils::capture.output(diagnose(f)))
  cat("--- diagnose() tail:\n")
  i <- grep("Certificate|No convergence", d$value)
  if (length(i)) cat(d$value[i[1]:length(d$value)], sep = "\n")
  if (!is.null(f$cert)) {
    cat("fit$cert$level after summary/diagnose:", f$cert$level, "\n")
  }
}

if (part %in% c("all", "levels")) {
  # certified
  set.seed(3)
  d <- data.frame(x = rnorm(60)); d$y <- rnorm(60, 1 + d$x)
  r <- grab(frm(y ~ x, data = d)); show("certified glm", r); userview(r$value)
  # edge: a group sd at 0
  set.seed(1)
  d <- data.frame(x = rnorm(80), g = factor(rep(1:8, 10)))
  d$y <- rnorm(80, 1 + d$x)
  r <- grab(frm(y ~ x + (1 | g), data = d)); show("edge sd0", r)
  userview(r$value)
  # short: three iterations
  r <- grab(frm(y ~ x + (1 | g), data = d, control = frmtmb_control(
    optCtrl = list(iter.max = 3, eval.max = 5))))
  show("short iter3", r); userview(r$value)
  # undetermined: the nonlinear alias a + b with shared terms
  set.seed(7)
  dn <- data.frame(x = rnorm(100)); dn$y <- rnorm(100, 1 + 0.5 * dn$x)
  r <- grab(frm(bf(y ~ a + b, a ~ 1 + x, b ~ 1 + x, nl = TRUE), data = dn))
  show("undetermined nl alias", r); userview(r$value)
  # se: poisson quasi-separation (a level whose rows are all 0)
  set.seed(11)
  dp <- data.frame(f = factor(rep(c("a", "b", "c"), each = 30)),
                   x = rnorm(90))
  dp$y <- rpois(90, exp(0.5 + 0.3 * dp$x)); dp$y[dp$f == "c"] <- 0
  r <- grab(frm(y ~ f + x, family = poisson(), data = dp))
  show("se poisson zero level", r); userview(r$value)
}

if (part %in% c("all", "deferred")) {
  # a fit whose standard-error check waits (more than 10 parameters, few
  # evaluations), with a group sd at 0
  set.seed(21)
  n <- 2000
  X <- matrix(rnorm(n * 120), n, 120)
  colnames(X) <- paste0("x", 1:120)
  dd <- data.frame(X, g = factor(rep(1:20, 100)))
  dd$y <- rnorm(n, 1 + X[, 1])
  fo <- stats::as.formula(paste("y ~", paste(colnames(X), collapse = " + "),
                                "+ (1 | g)"))
  r <- grab(frm(fo, data = dd)); show("deferred sd0", r)
  f <- r$value
  cat("evidence$se at fit:", f$cert$evidence$se, " level:", f$cert$level, "\n")
  userview(f)
  cat("fit$cert$level now:", f$cert$level, " fit_cert level:",
      if (has_cert) ns$fit_cert(f)$level, "\n")
}

if (part %in% c("all", "quad")) {
  quad_nest_mk <- function(seed, n_s, ncl, nr, sd_a, sd_i, gen) {
    set.seed(seed)
    d <- do.call(rbind, lapply(seq_len(n_s), function(s) {
      do.call(rbind, lapply(seq_len(ncl[(s - 1) %% length(ncl) + 1]),
                            function(c) {
        k <- nr[sample.int(length(nr), 1)]
        data.frame(school = s, cls = c, x = rnorm(k))
      }))
    }))
    d$school <- factor(d$school)
    d$cls_uni <- factor(paste0(d$school, "_", d$cls))
    ua <- rnorm(nlevels(d$school), 0, sd_a)
    ui <- rnorm(nlevels(d$cls_uni), 0, sd_i)
    d$ua <- ua[d$school]
    d$ui <- ui[d$cls_uni]
    gen(d)
  }
  d <- quad_nest_mk(20261106, 10, c(2, 3), c(2, 3), 0.5, 0.5, function(d) {
    d$w <- 1
    d$y <- as.integer(4 * d$x + d$ua + d$ui +
                        stats::rlogis(nrow(d), scale = 0.3) > 0)
    d
  })
  r <- grab(frm(bf(y ~ x + (1 | school/cls_uni)) + bernoulli(), data = d,
                quadrature = TRUE))
  show("nested quadrature, near-separable", r)
  cat("settled:", format(r$value$quad_nested$settled), "\n")
  if (!is.null(r$value$cert)) userview(r$value)
  # the runaway of test-quadrature-defects.R
  set.seed(20261111)
  n <- 80
  d <- data.frame(obs = factor(seq_len(n)), x = rnorm(n))
  d$y <- 1 + 0.5 * d$x + rnorm(n)
  d$y[c(5, 17, 33)] <- NA
  d$w <- 1.5
  r <- grab(frm(bf(y | weights(w) + mi() ~ x + (1 | obs)), family = gaussian(),
                data = d, quadrature = TRUE))
  show("quadrature runaway", r)
}

if (part %in% c("all", "tier") && has_cert) {
  set.seed(5)
  d <- data.frame(x = rnorm(200), m = sample(1:4, 200, TRUE),
                  z = rnorm(200))
  d$y <- 1 + 0.5 * d$m + rnorm(200)
  d$o <- cut(d$y, c(-Inf, 1, 2, 3, Inf), ordered_result = TRUE)
  tt <- function(lbl, expr) {
    f <- tryCatch(suppressWarnings(suppressMessages(expr)),
                  error = function(e) e)
    cat(sprintf("%-40s %s\n", lbl, if (inherits(f, "error"))
      paste("error:", conditionMessage(f)) else
        paste(f$cert$scope$tier, f$cert$scope$means, f$cert$level)))
  }
  tt("gaussian y ~ mo(m)", frm(y ~ mo(m), data = d))
  tt("cumulative o ~ cs(x)", frm(o ~ cs(x), family = cumulative(),
                                  data = d))
  tt("gaussian y ~ x, b ~ cauchy(0,1)",
     frm(y ~ x, data = d, prior = set_prior("cauchy(0, 1)", class = "b")))
  tt("bernoulli logit y ~ x offset",
     frm(I(y > 1) ~ x + offset(z), family = bernoulli(), data = d))
  tt("gaussian y ~ s(x)", frm(y ~ s(x), data = d))
}

if (part %in% c("all", "cost") && has_cert) {
  med <- function(f, k) {
    t <- numeric(k)
    for (i in seq_len(k)) {
      t0 <- proc.time()[["elapsed"]]; f(); t[i] <- proc.time()[["elapsed"]] - t0
    }
    stats::median(t)
  }
  hi <- function(f, k) {  # many calls per timing, for small costs
    t0 <- proc.time()[["elapsed"]]; for (i in seq_len(k)) f()
    (proc.time()[["elapsed"]] - t0) / k
  }
  cost <- function(lbl, mk) {
    f <- suppressWarnings(suppressMessages(mk()))
    tf <- med(function() suppressWarnings(suppressMessages(mk())), 3)
    tb <- hi(function() ns$cert_build(f, list()), 50)
    te <- hi(function() ns$cert_emit(list()), 2000)
    tr <- hi(function() ns$cert_tier(f), 50)
    tv <- hi(function() ns$cert_evidence(f, NULL), 50)
    cat(sprintf("%-28s npar %4d  frm %.4f s  cert_build %.6f s (%.3f%%)  tier %.6f  evidence %.6f\n",
                lbl, length(f$opt$par), tf, tb, 100 * tb / tf, tr, tv))
  }
  set.seed(2)
  d <- data.frame(x = rnorm(60)); d$y <- rnorm(60, 1 + d$x)
  cost("small gaussian n=60", function() frm(y ~ x, data = d))
  n <- 3000
  X <- matrix(rnorm(n * 200), n, 200); colnames(X) <- paste0("x", 1:200)
  dw <- data.frame(X); dw$y <- rnorm(n, 1 + X[, 1])
  fo <- stats::as.formula(paste("y ~", paste(colnames(X), collapse = " + ")))
  cost("wide gaussian 200 cols", function() frm(fo, data = dw))
  set.seed(4)
  dg <- data.frame(x = rnorm(4000), g = factor(rep(1:400, 10)))
  dg$y <- rnorm(4000, 1 + dg$x + rnorm(400)[dg$g] + rnorm(400, 0, 0.3)[dg$g] * dg$x)
  cost("mixed slope 400 groups", function() frm(y ~ x + (1 + x | g), data = dg))
  # wide outer with lost SEs (cert_par_display on many names)
  dz <- data.frame(f = factor(rep(1:150, each = 4)), x = rnorm(600))
  dz$y <- rpois(600, exp(0.2 + 0.3 * dz$x)); dz$y[as.integer(dz$f) > 100] <- 0
  cost("poisson 150-level factor, 50 lost", function()
    frm(y ~ f + x, family = poisson(), data = dz))
}
cat("\nDONE\n")
