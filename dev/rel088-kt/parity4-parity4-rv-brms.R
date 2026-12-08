# Reviewer of lane parity4: brms 2.24.0 against the lane on bf() repeats,
# conditional_effects() default displays, rhat() dots, xbeta mixture cens.
#   Rscript dev/reviews/parity4-rv-brms.R <lane|base>
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "lane"
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/rellib-r28" else
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(brms); library(frmtmb)})
cat("arm:", arm, "lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")

desc <- function(r) {
  if (inherits(r, "error")) return(paste("ERROR:", conditionMessage(r)))
  if (inherits(r, "mvbrmsformula") || !is.null(r$forms)) {
    return(paste(vapply(r$forms, desc, ""), collapse = " || "))
  }
  pf <- vapply(r$pforms, function(f) deparse1(f), "")
  pf <- paste0(names(r$pforms), "=", pf)
  nf <- if (length(r$nlforms)) paste0("nl:", names(r$nlforms), "=",
                                      vapply(r$nlforms, deparse1, ""))
  fx <- if (length(r$pfix)) paste0("fix:", names(r$pfix), "=",
                                   vapply(r$pfix, deparse1, ""))
  paste(c(sort(pf), sort(nf), sort(fx)), collapse = "; ")
}
run_in <- function(txt, ns) {
  env <- new.env(parent = globalenv())
  for (f in c("bf", "lf", "nlf", "mvbf", "set_nl")) {
    if (exists(f, envir = asNamespace(ns), inherits = FALSE) ||
        f %in% getNamespaceExports(ns)) {
      assign(f, getExportedValue(ns, f), envir = env)
    }
  }
  msgs <- character(0)
  r <- tryCatch(withCallingHandlers(eval(parse(text = txt), env),
                                    message = function(m) {
    msgs <<- c(msgs, trimws(conditionMessage(m)))
    invokeRestart("muffleMessage")
  }), error = function(e) e)
  list(desc = desc(r), msg = paste(msgs, collapse = " | "))
}
cases <- c(
  "bf(y ~ x, sigma ~ z, sigma ~ w)",
  "bf(y ~ x, sigma ~ z, sigma ~ w, sigma ~ v)",
  "bf(y ~ x, sigma ~ z, nu ~ 1, sigma ~ w, nu ~ z)",
  "bf(y ~ x, sigma ~ z, sigma ~ z)",
  "bf(y ~ x, sigma = 1, sigma = 2)",
  "bf(y ~ x, sigma ~ z, sigma = 'nu')",
  "bf(y ~ x, sigma + sigma ~ x)",
  "bf(y ~ x, sigma + nu ~ x, sigma ~ z)",
  "bf(y ~ x, sigma ~ z, sigma + nu ~ w)",
  "bf(y ~ x, mu ~ z)",
  "bf(bf(y ~ x, sigma ~ z), sigma ~ w, sigma ~ v)",
  "bf(bf(y ~ x, sigma ~ z), sigma = 2)",
  "bf(y ~ a * x, a ~ 1, a ~ z, nl = TRUE)",
  "bf(bf(y ~ a * x, a ~ 1, nl = TRUE), a ~ z)",
  "bf(y ~ a * x, a ~ 1, nl = TRUE) + lf(a ~ z)",
  "bf(y ~ a * x, a ~ 1, nl = TRUE) + nlf(a ~ exp(b)) + lf(b ~ 1)",
  "bf(bf(y ~ a, a ~ 1, nl = TRUE) + nlf(b ~ exp(a)), b ~ 1)",
  "bf(y ~ a, a ~ 1, nlf(b ~ exp(a)), b ~ 1, nl = TRUE)",
  "bf(y ~ a * x, nlf(sigma ~ c0), c0 ~ 1, a ~ 1, sigma ~ z, nl = TRUE)",
  "bf(y ~ x, sigma ~ z) + lf(sigma ~ w)",
  "bf(y ~ x, sigma ~ z) + lf(sigma ~ w) + lf(sigma ~ v)",
  "mvbf(bf(y1 ~ x, sigma ~ z, sigma ~ w), bf(y2 ~ x))",
  "bf(y ~ x, sigma ~ z, sigma ~ w, family = gaussian())",
  "bf(y ~ x, sigma1 ~ z, sigma1 ~ w)",
  "bf(y ~ x, y ~ z)"
)
cat("\n== bf() repeats: brms | lane\n")
for (cs in cases) {
  b <- run_in(cs, "brms")
  f <- run_in(cs, "frmtmb")
  same_d <- identical(b$desc, f$desc)
  same_m <- identical(b$msg, f$msg)
  cat(sprintf("CASE %s\n  brms : %s\n  brmsM: %s\n  frm  : %s\n  frmM : %s\n  same def %s, same msg %s\n",
              cs, b$desc, b$msg, f$desc, f$msg, same_d, same_m))
}

cat("\n== conditional_effects() default displays: brms get_all_effects | lane\n")
set.seed(11)
n <- 240
dd <- data.frame(x = runif(n), z = runif(n),
                 g = factor(sample(c("a", "b", "c"), n, TRUE)),
                 h = factor(sample(letters[1:6], n, TRUE)))
dd$y <- sin(2 * pi * dd$x) + c(a = -0.5, b = 0, c = 0.6)[as.character(dd$g)] +
  0.4 * dd$z + c(rnorm(6, 0, 0.5))[dd$h] + rnorm(n, 0, 0.3)
forms <- c("y ~ s(x, g, bs = 'fs', k = 5)",
           "y ~ s(x) + s(g, bs = 're')",
           "y ~ g + s(x, g, bs = 'fs', k = 5)",
           "y ~ s(x, z, g, bs = 'fs', k = 5)",
           "y ~ s(x, by = g) + g",
           "y ~ z + s(x, h, bs = 'fs', k = 4) + (1 | g)",
           "y ~ t2(x, g, bs = c('tp', 're'))")
for (fo in forms) {
  bt <- brms:::brmsterms(brms::bf(as.formula(fo)))
  be <- brms:::get_all_effects(bt)
  bn <- vapply(be, paste, "", collapse = ":")
  fn <- tryCatch({
    fit <- suppressWarnings(frm(frmtmb::bf(as.formula(fo)),
                                family = gaussian(), data = dd))
    names(conditional_effects(fit, resolution = 5))
  }, error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(sprintf("FORM %s\n  brms: %s\n  frm : %s\n  same: %s\n", fo,
              paste(bn, collapse = " "), paste(fn, collapse = " "),
              identical(sort(bn), sort(fn))))
}

cat("\n== s(g, bs = 're'): does each level of g read its own value?\n")
fr <- frm(frmtmb::bf(y ~ s(x) + s(g, bs = "re")), family = gaussian(), data = dd)
ce <- conditional_effects(fr, resolution = 5)
if ("g" %in% names(ce)) {
  print(ce[["g"]][, c("g", "x", "estimate__", "se__")])
}

cat("\n== the lane's 7701 brms fit: rerun brms's conditional_effects\n")
rds <- "C:/Users/adf44/source/r/frmtmb-wt-parity4/dev/parity4-out/fsce-brms.rds"
if (file.exists(rds)) {
  bfit <- readRDS(rds)
  d <- bfit$data
  ceb <- brms::conditional_effects(bfit)
  cat("brms displays:", names(ceb), "\n")
  ffit <- frm(frmtmb::bf(y ~ s(x, g, bs = "fs", k = 5)), family = gaussian(),
              data = d)
  cef <- conditional_effects(ffit)
  cat("lane displays:", names(cef), "\n")
  for (nm in intersect(names(ceb), names(cef))) {
    b <- ceb[[nm]]
    f <- cef[[nm]]
    cat(nm, ": brms rows", nrow(b), "lane rows", nrow(f), "\n")
    if (nm == "g") {
      cat("  brms g at x =", unique(b$x), ":", sprintf("%.4f", b$estimate__),
          "se", sprintf("%.4f", b$se__), "\n")
      cat("  lane g at x =", unique(f$x), ":", sprintf("%.4f", f$estimate__),
          "se", sprintf("%.4f", f$se__), "\n")
      cat("  |diff| / brms se:", sprintf("%.2f",
          abs(b$estimate__ - f$estimate__) / b$se__), "\n")
    } else {
      # same x grid? compare at matching x and g
      key_b <- paste(signif(b$x, 8), b$g)
      key_f <- paste(signif(f$x, 8), f$g)
      m <- match(key_b, key_f)
      cat("  matched rows", sum(!is.na(m)), "of", nrow(b), "\n")
      ok <- !is.na(m)
      r <- abs(b$estimate__[ok] - f$estimate__[m[ok]]) / b$se__[ok]
      cat("  max |diff| / brms se", sprintf("%.3f", max(r)),
          "median", sprintf("%.3f", median(r)), "\n")
      cat("  g held (brms / lane):", unique(as.character(b$g)), "/",
          unique(as.character(f$g)), "\n")
    }
  }
  cat("\n== brms rhat() dots on the same fit\n")
  r1 <- tryCatch(brms::rhat(bfit, variable = "b_Intercept"), error = function(e) e)
  cat("rhat(variable =):", if (inherits(r1, "error")) paste("ERROR:", conditionMessage(r1)) else paste(length(r1), "values"), "\n")
  r2 <- tryCatch(brms::rhat(bfit, nosuch = 1), error = function(e) e)
  cat("rhat(nosuch = 1):", if (inherits(r2, "error")) paste("ERROR:", conditionMessage(r2)) else paste(length(r2), "values"), "\n")
  r3 <- tryCatch(brms::neff_ratio(bfit, nosuch = 1), error = function(e) e)
  cat("neff_ratio(nosuch = 1):", if (inherits(r3, "error")) paste("ERROR:", conditionMessage(r3)) else paste(length(r3), "values"), "\n")
  r4 <- tryCatch(brms::neff_ratio(bfit, variable = "b_Intercept"), error = function(e) e)
  cat("neff_ratio(variable =):", if (inherits(r4, "error")) paste("ERROR:", conditionMessage(r4)) else paste(length(r4), "values"), "\n")
  r5 <- tryCatch(brms::conditional_effects(bfit, conditions = NULL, int_conditions = NULL), error = function(e) e)
  cat("brms ce(conditions = NULL):", if (inherits(r5, "error")) conditionMessage(r5) else names(r5), "\n")
}

cat("\n== brms on mixture(xbeta, Beta) with cens()\n")
set.seed(41)
k <- runif(300) < 0.5
yy <- ifelse(k, rbeta(300, 5, 15), rbeta(300, 15, 5))
dm <- data.frame(y = yy, cc = sample(c("none", "left", "right"), 300, TRUE,
                                     prob = c(0.7, 0.1, 0.2)))
sc <- tryCatch(brms::stancode(brms::bf(y | cens(cc) ~ 1, kappa1 = 0.05),
                              family = brms::mixture(brms::xbeta(), brms::Beta()),
                              data = dm), error = function(e) e)
if (inherits(sc, "error")) {
  cat("brms stancode ERROR:", conditionMessage(sc), "\n")
} else {
  l <- grep("xbeta_l|beta_l", strsplit(sc, "\n")[[1]], value = TRUE)
  cat("brms stancode lines:\n", paste(l, collapse = "\n"), "\n")
  cat("defines xbeta_lcdf:", grepl("real xbeta_lcdf", sc), "\n")
}
sc2 <- tryCatch(brms::stancode(brms::bf(y | cens(cc) ~ 1),
                               family = brms::xbeta(), data = dm),
                error = function(e) e)
cat("brms xbeta alone cens:", if (inherits(sc2, "error")) conditionMessage(sc2) else "code built", "\n")
sc3 <- tryCatch(brms::stancode(brms::bf(y | cens(cc) ~ 1),
                               family = brms::zero_one_inflated_beta(), data = dm),
                error = function(e) e)
cat("brms zoib alone cens:", if (inherits(sc3, "error")) conditionMessage(sc3) else "code built", "\n")
cat("DONE\n")
