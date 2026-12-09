# Writes the core CONTROL cases (cases/c-<family>-<structure>-<v>.R) from
# the table below, and the table itself to data/controls.tsv, so a
# reviewer can rebuild the list. The extension controls (c-ext-*) and the
# hand-written cores (c-gau-sleep-*) are not written here.
#   Rscript dev/fitcorpus/build-controls.R
# Run from the worktree root.
#
# Each row is one family on one random-effect structure and one design
# size. The data are simulated as the field's designs are: a unit-scale
# covariate, a second covariate for a distributional term, groups of
# 8 to 15 rows. Variant a: 30 groups (200 rows for a GLM); variant b:
# 12 groups of 15 (100 rows for a GLM). A family whose fit takes longer
# runs on fewer structures.

# ------------------------------------------------------------ designs
# Each design defines n, x, z, g (and h) and `re`, the group part of the
# linear predictor; `eta` is 0.3 + 0.5 x + re.
design_code <- function(st, v) {
  ng <- if (v == "a") 30 else 12
  m <- if (v == "a") 8 else 15
  n_glm <- if (v == "a") 200 else 100
  switch(st,
    glm = sprintf(paste(
      "n <- %d; x <- stats::rnorm(n); z <- stats::rnorm(n)",
      "g <- factor(rep(1:10, length.out = n)); re <- 0", sep = "\n    "),
      n_glm),
    ri = sprintf(paste(
      "ng <- %d; m <- %d; n <- ng * m",
      "g <- factor(rep(seq_len(ng), each = m))",
      "x <- stats::rnorm(n); z <- stats::rnorm(n)",
      "u0 <- stats::rnorm(ng, 0, 0.5); re <- u0[g]", sep = "\n    "), ng, m),
    rs = , uncorr = sprintf(paste(
      "ng <- %d; m <- %d; n <- ng * m",
      "g <- factor(rep(seq_len(ng), each = m))",
      "x <- stats::rnorm(n); z <- stats::rnorm(n)",
      "u0 <- stats::rnorm(ng, 0, 0.5)",
      "u1 <- 0.3 * (0.4 * u0 / 0.5 + sqrt(1 - 0.16) * stats::rnorm(ng))",
      "re <- u0[g] + u1[g] * x", sep = "\n    "), ng, m + 2),
    crossed = sprintf(paste(
      "n <- %d; g <- factor(sample(rep(1:%d, length.out = n)))",
      "h <- factor(sample(rep(1:%d, length.out = n)))",
      "x <- stats::rnorm(n); z <- stats::rnorm(n)",
      "a <- stats::rnorm(nlevels(g), 0, 0.5)",
      "b <- stats::rnorm(nlevels(h), 0, 0.3)",
      "re <- a[g] + b[h]", sep = "\n    "),
      ng * m, if (v == "a") 20 else 10, if (v == "a") 12 else 8),
    nested = sprintf(paste(
      "ng <- %d; n <- ng * 4 * 5",
      "g <- factor(rep(seq_len(ng), each = 20))",
      "h <- factor(rep(seq_len(ng * 4), each = 5))",
      "x <- stats::rnorm(n); z <- stats::rnorm(n)",
      "a <- stats::rnorm(ng, 0, 0.5); b <- stats::rnorm(ng * 4, 0, 0.3)",
      "re <- a[g] + b[h]", sep = "\n    "), if (v == "a") 12 else 6),
    smooth = sprintf(paste(
      "n <- %d; x <- stats::runif(n, 0, 3); z <- stats::rnorm(n)",
      "g <- factor(rep(1:10, length.out = n))",
      "re <- sin(2 * x) - 0.5 * x", sep = "\n    "), n_glm),
    smooth_ri = sprintf(paste(
      "ng <- %d; m <- %d; n <- ng * m",
      "g <- factor(rep(seq_len(ng), each = m))",
      "x <- stats::runif(n, 0, 3); z <- stats::rnorm(n)",
      "u0 <- stats::rnorm(ng, 0, 0.5)",
      "re <- sin(2 * x) - 0.5 * x + u0[g]", sep = "\n    "), ng, m),
    stop("no design ", st))
}

rhs_of <- function(st) {
  switch(st, glm = "x", ri = "x + (1 | g)", rs = "x + (x | g)",
         uncorr = "x + (x || g)", crossed = "x + (1 | g) + (1 | h)",
         nested = "x + (1 | g / h)", smooth = "s(x)",
         smooth_ri = "s(x) + (1 | g)")
}
re_of <- function(st) {
  switch(st, glm = "none", ri = "intercept", rs = "intercept+slope, correlated",
         uncorr = "intercept+slope, uncorrelated", crossed = "crossed intercepts",
         nested = "nested intercepts", smooth = "smooth",
         smooth_ri = "smooth + intercept")
}

# ------------------------------------------------------------ families
# resp: the response from eta; fam: the frm() family; lhs: the response
# side; ulp: the column the ulp draws perturb; gt: the glmmTMB family
# (NULL: no independent route); gse: whether glmmTMB's coefficient SEs
# are on the package's scale (the same mean parametrization).
fams <- list(
  gau = list(group = "gaussian", fam = "gaussian()",
             resp = "y <- eta + stats::rnorm(n, 0, 0.8)",
             gt = "gaussian()", gse = TRUE, ulp = "y"),
  gausig = list(group = "gaussian", fam = "gaussian()", dpar = "sigma ~ z",
             resp = "y <- eta + stats::rnorm(n, 0, exp(-0.3 + 0.4 * z))",
             gt = "gaussian()", gdisp = "~ z", gse = TRUE, ulp = "y"),
  poi = list(group = "count", fam = "poisson()",
             resp = "y <- stats::rpois(n, exp(eta))",
             gt = "poisson()", gse = TRUE, ulp = "x"),
  ber = list(group = "binary", fam = "bernoulli()",
             resp = "y <- stats::rbinom(n, 1, stats::plogis(eta))",
             gt = "binomial()", gse = TRUE, ulp = "x"),
  bin = list(group = "binary", fam = "binomial()", lhs = "y | trials(tr)",
             resp = paste("tr <- rep(10L, n);",
                          "y <- stats::rbinom(n, 10, stats::plogis(eta))"),
             gt = "binomial()", glhs = "cbind(y, tr - y)", gse = TRUE,
             ulp = "x"),
  nb = list(group = "count", fam = "negbinomial()",
            resp = "y <- stats::rnbinom(n, mu = exp(eta), size = 3)",
            gt = "glmmTMB::nbinom2()", gse = TRUE, ulp = "x"),
  gam = list(group = "positive", fam = "Gamma(link = \"log\")",
             resp = "y <- stats::rgamma(n, shape = 4, rate = 4 / exp(eta))",
             gt = "Gamma(link = \"log\")", gse = TRUE, ulp = "y"),
  logn = list(group = "positive", fam = "lognormal()",
              resp = "y <- exp(eta + stats::rnorm(n, 0, 0.5))",
              gt = "gaussian()", glhs = "log(y)", gconst = "sum(log(d$y))",
              gse = TRUE, ulp = "y"),
  beta = list(group = "unit", fam = "Beta()",
              resp = paste("mu <- stats::plogis(eta);",
                           "y <- stats::rbeta(n, mu * 10, (1 - mu) * 10)"),
              gt = "glmmTMB::beta_family()", gse = TRUE, ulp = "y"),
  stu = list(group = "robust", fam = "student()",
             resp = "y <- eta + 0.7 * stats::rt(n, 5)", ulp = "y"),
  skew = list(group = "gaussian", fam = "skew_normal()",
              resp = paste("e <- 0.8 * abs(stats::rnorm(n)) +",
                           "0.6 * stats::rnorm(n); y <- eta + e - mean(e)"),
              ulp = "y"),
  cum = list(group = "ordinal", fam = "cumulative()",
             resp = paste("lat <- eta + stats::rlogis(n);",
                          "y <- cut(lat, c(-Inf, -0.5, 0.7, 1.8, Inf),",
                          "labels = FALSE)"),
             clm = TRUE, ulp = "x"),
  srat = list(group = "ordinal", fam = "sratio()",
              resp = paste("lat <- eta + stats::rlogis(n);",
                           "y <- cut(lat, c(-Inf, -0.5, 0.7, 1.8, Inf),",
                           "labels = FALSE)"), ulp = "x"),
  acat = list(group = "ordinal", fam = "acat()",
              resp = paste("lat <- eta + stats::rlogis(n);",
                           "y <- cut(lat, c(-Inf, -0.5, 0.7, 1.8, Inf),",
                           "labels = FALSE)"), ulp = "x"),
  zip = list(group = "count", fam = "zero_inflated_poisson()",
             resp = paste("y <- stats::rbinom(n, 1, 0.8) *",
                          "stats::rpois(n, exp(eta))"),
             gt = "poisson()", gzi = "~ 1", gse = TRUE, ulp = "x"),
  hup = list(group = "count", fam = "hurdle_poisson()",
             resp = paste("l <- exp(eta); u <- stats::runif(n,",
                          "stats::dpois(0, l), 1);",
                          "y <- stats::qpois(u, l) * stats::rbinom(n, 1, 0.75)"),
             gt = "glmmTMB::truncated_poisson()", gzi = "~ 1", gse = TRUE,
             ulp = "x"),
  exg = list(group = "positive", fam = "exgaussian()",
             resp = "y <- eta + stats::rnorm(n, 0, 0.5) + stats::rexp(n, 2)",
             ulp = "y"),
  weib = list(group = "survival", fam = "weibull()",
              resp = paste("y <- stats::rweibull(n, shape = 2,",
                           "scale = exp(eta) / gamma(1.5))"), ulp = "y"),
  expo = list(group = "survival", fam = "exponential()",
              resp = "y <- stats::rexp(n, 1 / exp(eta))", ulp = "y"),
  bb = list(group = "binary", fam = "beta_binomial()", lhs = "y | trials(tr)",
            resp = paste("tr <- rep(12L, n); p <- stats::rbeta(n,",
                         "stats::plogis(eta) * 8, (1 - stats::plogis(eta)) * 8);",
                         "y <- stats::rbinom(n, 12, p)"),
            gt = "glmmTMB::betabinomial()", glhs = "cbind(y, tr - y)",
            gse = TRUE, ulp = "x"),
  cat = list(group = "categorical", fam = "categorical()",
             resp = paste("p2 <- exp(0.2 + 0.6 * x); p3 <- exp(-0.3 - 0.5 * x);",
                          "s <- 1 + p2 + p3;",
                          "y <- vapply(seq_len(n), function(i) sample(1:3, 1,",
                          "prob = c(1, p2[i], p3[i]) / s[i]), 1L)"),
             ulp = "x"),
  cmp = list(group = "count", fam = "compois()",
             resp = "y <- stats::rpois(n, exp(eta))", ulp = "x"),
  mix = list(group = "mixture", fam = "mixture(gaussian(), gaussian())",
             resp = paste("k <- stats::rbinom(n, 1, 0.4);",
                          "y <- ifelse(k == 1, -2, 2) + 0.5 * x +",
                          "stats::rnorm(n, 0, 0.7)"),
             ulp = "y"),
  ordb = list(group = "unit", fam = "ordbeta()",
              resp = paste("mu <- stats::plogis(eta);",
                           "y <- stats::rbeta(n, mu * 6, (1 - mu) * 6);",
                           "y[y < 0.05] <- 0; y[y > 0.95] <- 1"),
              ulp = "x"),
  ald50 = list(group = "quantile", fam = "asym_laplace()",
               dpar = "quantile = 0.5",
               resp = "y <- eta + stats::rnorm(n)", ald = 0.5, ulp = "y"),
  ald80 = list(group = "quantile", fam = "asym_laplace()",
               dpar = "quantile = 0.8",
               resp = "y <- eta + stats::rt(n, 4)", ald = 0.8, ulp = "y")
)

# family x structure x variant, and which run under REML
grid <- list(
  gau = c("glm", "ri", "rs", "uncorr", "crossed", "nested", "smooth",
          "smooth_ri"),
  gausig = c("glm", "ri"),
  poi = c("glm", "ri", "rs", "crossed", "nested", "smooth"),
  ber = c("glm", "ri", "rs", "crossed"),
  bin = c("glm", "ri", "rs"),
  nb = c("glm", "ri", "rs"),
  gam = c("glm", "ri", "rs"),
  logn = c("glm", "ri"),
  beta = c("glm", "ri"),
  stu = c("glm", "ri"),
  skew = c("glm", "ri"),
  cum = c("glm", "ri", "rs"),
  srat = "glm", acat = "glm",
  zip = c("glm", "ri"),
  hup = c("glm", "ri"),
  exg = "glm",
  weib = c("glm", "ri"),
  expo = "glm", bb = c("glm", "ri"), cat = "glm", cmp = "glm",
  mix = "glm", ordb = "glm", ald50 = "glm", ald80 = "glm"
)
reml_grid <- list(gau = c("ri", "rs", "crossed", "nested", "smooth"),
                  gausig = "ri")
# variant b only where the fit is cheap and the family common
two_variants <- c("gau", "poi", "ber", "bin", "nb", "gam", "cum", "beta")

rows <- list()
add <- function(fk, st, v, reml) {
  rows[[length(rows) + 1L]] <<- list(fk = fk, st = st, v = v, reml = reml)
}
for (fk in names(grid)) for (st in grid[[fk]]) {
  for (v in if (fk %in% two_variants) c("a", "b") else "a") {
    add(fk, st, v, FALSE)
  }
}
for (fk in names(reml_grid)) for (st in reml_grid[[fk]]) add(fk, st, "a", TRUE)

# ------------------------------------------------------------ writing
quote_str <- function(s) paste0("\"", gsub("\"", "\\\\\"", s), "\"")

case_text <- function(r, seed) {
  f <- fams[[r$fk]]
  id <- paste0("c-", r$fk, "-", gsub("_", "", r$st), "-", r$v,
               if (r$reml) "-reml" else "")
  lhs <- f$lhs %||% "y"
  rhs <- rhs_of(r$st)
  form <- if (!is.null(f$dpar)) {
    sprintf("bf(%s ~ %s, %s)", lhs, rhs, f$dpar)
  } else sprintf("bf(%s ~ %s)", lhs, rhs)
  reml_arg <- if (r$reml) ", REML = TRUE" else ""
  # independent route
  indep <- NULL
  why <- NULL
  if (!is.null(f$gt) && !r$st %in% c("smooth", "smooth_ri")) {
    glhs <- f$glhs %||% "y"
    gform <- sprintf("%s ~ %s", glhs, rhs)
    extra <- c(if (!is.null(f$gzi)) sprintf("ziformula = %s", f$gzi),
               if (!is.null(f$gdisp)) sprintf("dispformula = %s", f$gdisp))
    extra <- if (length(extra)) paste0(", ", paste(extra, collapse = ", ")) else ""
    indep <- sprintf(paste0(
      "function(d) {\n",
      "      r <- fc_indep_glmmTMB(%s, %s, d%s%s)\n",
      "%s%s",
      "      r\n    }"),
      gform, f$gt, if (r$reml) ", REML = TRUE" else "", extra,
      if (isTRUE(f$gse)) "" else "      r$se <- NULL\n",
      if (is.null(f$gconst)) "" else
        sprintf("      r$const <- %s\n", f$gconst))
    why <- paste(
      "glmmTMB fits the same likelihood (the same Laplace approximation",
      "where there are random effects; REML integrates the coefficients",
      "out in both), so the values are compared",
      if (is.null(f$gconst)) "with no constant." else paste0(
        "with the constant ", f$gconst, ": a lognormal is a gaussian on",
        " log(y), and the density of y carries the Jacobian 1 / y."),
      if (isTRUE(f$gse)) "The coefficients' SEs are on the same scale." else
        "Its mean parametrization differs, so only the value is compared.")
  } else if (isTRUE(f$clm)) {
    if (r$st == "glm") {
      indep <- paste0(
        "function(d) {\n",
        "      m <- ordinal::clm(factor(y, ordered = TRUE) ~ x, data = d)\n",
        "      list(nll = -as.numeric(stats::logLik(m)),\n",
        "           se = c(\"beta:x\" = sqrt(diag(stats::vcov(m)))[[\"x\"]]),\n",
        "           how = \"ordinal::clm\")\n    }")
    } else if (r$st == "ri") {
      indep <- paste0(
        "function(d) {\n",
        "      m <- ordinal::clmm(factor(y, ordered = TRUE) ~ x + (1 | g),\n",
        "                         data = d, control = ordinal::clmm.control(\n",
        "                           method = \"nlminb\", gradTol = 1e-10))\n",
        "      list(nll = -as.numeric(stats::logLik(m)),\n",
        "           se = c(\"beta:x\" = sqrt(diag(stats::vcov(m)))[[\"x\"]]),\n",
        "           how = \"ordinal::clmm (Laplace)\")\n    }")
    }
    if (!is.null(indep)) {
      why <- paste(
        "ordinal's clm()/clmm() fit the same cumulative logit likelihood",
        "(P(y <= j) = F(tau_j - eta), the Laplace approximation in clmm,",
        "whose default gradient tolerance stopped 1.3e-3 short on c-cum-ri-a",
        "and is tightened to 1e-10),",
        "so the values are compared with no constant; the slope's sign",
        "convention is the same.")
    }
  } else if (!is.null(f$ald) && r$st == "glm") {
    indep <- sprintf(paste0(
      "function(d) {\n",
      "      p <- %s\n",
      "      m <- quantreg::rq(y ~ x, tau = p, data = d)\n",
      "      r <- stats::residuals(m)\n",
      "      s <- mean(r * (p - (r < 0)))\n",
      "      n <- nrow(d)\n",
      "      list(nll = -(n * log(p * (1 - p)) - n * log(s) - n),\n",
      "           how = \"quantreg::rq and the closed-form scale\")\n    }"),
      f$ald)
    why <- paste(
      "At a fixed quantile p the asymmetric Laplace likelihood is",
      "maximized in the coefficients by the quantile regression solution",
      "and in sigma by the mean check loss, so its maximum is",
      "n log(p (1 - p)) - n log(s) - n.")
  }
  ulp <- if (f$ulp == "y") "fc_ulp_response" else
    sprintf("fc_ulp_col(%s)", quote_str(f$ulp))
  if (r$st %in% c("smooth", "smooth_ri") && f$ulp == "x") {
    ulp <- "fc_ulp_alt(\"x\")"
  }
  # a smooth rescales nothing by x's spread, but its basis is built from
  # x's values, so a uniform ulp on x moves the knots with the data and
  # cancels; a smooth case perturbs the response or z
  if (r$st %in% c("smooth", "smooth_ri") && f$ulp == "y") ulp <- "fc_ulp_response"
  # each element carries its comment lines in front of it
  ref_items <- c(
    if (!is.null(indep)) paste0(
      paste0("    # ", strwrap(why, 70), collapse = "\n"), "\n",
      "    indep = ", indep),
    if (!is.null(f$ald)) paste0(
      "    # asym_laplace() fits report no Hessian SEs by design\n",
      "    se_scored = FALSE"))
  ref_txt <- if (length(ref_items)) {
    paste0("list(\n", paste(ref_items, collapse = ",\n"), "\n  )")
  } else "list()"
  txt <- paste0(
    "# Generated by dev/fitcorpus/build-controls.R; edit that file.\n",
    "# ", f$fam, " on ", re_of(r$st), ", variant ", r$v,
    if (r$reml) ", REML" else "", ".\n",
    "case <- list(\n",
    "  id = ", quote_str(id), ",\n",
    "  kind = \"CONTROL\",\n",
    "  source = ", quote_str(paste0(
      "simulated design ", r$st, " (variant ", r$v, ") of ",
      "dev/fitcorpus/build-controls.R; the family's documented use")), ",\n",
    "  mechanism = \"none\",\n",
    "  family_group = ", quote_str(f$group), ",\n",
    "  extension = \"core\",\n",
    "  re = ", quote_str(re_of(r$st)), ",\n",
    "  method = ", quote_str(if (r$reml) "REML" else "ML"), ",\n",
    "  packages = character(0),\n",
    "  seed = ", seed, "L,\n",
    "  data = function(seed) {\n",
    "    set.seed(seed)\n",
    "    ", design_code(r$st, r$v), "\n",
    "    eta <- 0.3 + 0.5 * x + re\n",
    "    ", f$resp, "\n",
    "    d <- data.frame(y = y, x = x, z = z, g = g",
    if (r$st %in% c("crossed", "nested")) ", h = h" else "",
    if (grepl("tr", f$lhs %||% "")) ", tr = tr" else "", ")\n",
    "    d\n",
    "  },\n",
    "  fit = function(d, ...) frm(", form, ", family = ", f$fam,
    ", data = d", reml_arg, ", ...),\n",
    "  ulp = ", ulp, ",\n",
    "  ref = ", ref_txt, "\n",
    ")\n")
  list(id = id, txt = txt, form = form, indep = !is.null(indep))
}

`%||%` <- function(a, b) if (is.null(a)) b else a
out <- file.path("dev", "fitcorpus", "cases")
tab <- list()
for (i in seq_along(rows)) {
  r <- rows[[i]]
  seed <- 1000L + i
  ct <- case_text(r, seed)
  writeLines(ct$txt, file.path(out, paste0(ct$id, ".R")), useBytes = TRUE)
  tab[[i]] <- data.frame(id = ct$id, family = fams[[r$fk]]$fam,
                         family_group = fams[[r$fk]]$group,
                         structure = r$st, variant = r$v,
                         method = if (r$reml) "REML" else "ML", seed = seed,
                         formula = ct$form, independent_route = ct$indep)
}
tab <- do.call(rbind, tab)
utils::write.table(tab, file.path("dev", "fitcorpus", "data", "controls.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", nrow(tab), "control cases\n")
