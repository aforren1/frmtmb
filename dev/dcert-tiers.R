# Lane dcert (design round d089): support tiers, first draft. Lists every
# family of core and of every extension and gives each the tier its
# likelihood has with no structure added (no random effects, no nonlinear
# body, no distributional submodel, no autocorrelation), and lists the
# structures that move a model to another tier.
#
# Run from the worktree root:
#   Rscript dev/dcert-tiers.R
# Writes dev/design-d089/dcert-tiers.tsv and dev/dcert-out/tiers.txt.
#
# Completeness: core's families are frmtmb:::family_registry plus
# mixture(); an extension's families are its exports that return a
# frmtmb_family when called with their defaults, and the exports that
# need arguments are listed so a reviewer can check them by hand.
#
# The tier of each family is a READING of the likelihood (a theorem or a
# known property), not a measurement; phase 1b joins it to the corpus.

.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
root <- normalizePath(".", winslash = "/")
od <- file.path(root, "dev", "dcert-out")

exts <- c("frmtmb.coupling", "frmtmb.eam", "frmtmb.latent", "frmtmb.learn",
          "frmtmb.ode", "frmtmb.sample", "frmtmb.spatial", "frmtmb.survival")
for (e in exts) {
  suppressPackageStartupMessages(library(e, character.only = TRUE))
  cat(e, format(packageVersion(e)), find.package(e), "\n")
}

core <- names(frmtmb:::family_registry)
fam_rows <- data.frame(family = c(core, "mixture"), package = "frmtmb",
                       how = c(rep("family_registry", length(core)),
                               "export"),
                       stringsAsFactors = FALSE)
needs_args <- character()
for (e in setdiff(exts, "frmtmb.sample")) {
  ns <- asNamespace(e)
  for (nm in getNamespaceExports(e)) {
    f <- get(nm, envir = ns)
    if (!is.function(f)) next
    fm <- formals(f)
    req <- names(fm)[vapply(fm, function(a) identical(a, quote(expr = )),
                            NA) & names(fm) != "..."]
    if (length(req)) {
      needs_args <- c(needs_args, paste0(e, "::", nm, "(",
                                         paste(req, collapse = ", "), ")"))
      next
    }
    out <- tryCatch(suppressWarnings(suppressMessages(f())),
                    error = function(err) err)
    if (inherits(out, "frmtmb_family")) {
      fam_rows <- rbind(fam_rows, data.frame(family = nm, package = e,
                                             how = "export, no args"))
    }
  }
}

# constructors among the exports that need arguments, called with a
# minimal argument (chosen from each export's signature above)
by_hand <- list(
  "frmtmb.eam::lba" = function() frmtmb.eam::lba(2),
  "frmtmb.eam::rdm" = function() frmtmb.eam::rdm(2),
  "frmtmb.latent::hmm" = function() frmtmb.latent::hmm(2),
  "frmtmb.latent::lca" = function() frmtmb.latent::lca(2),
  "frmtmb.latent::mixture_mvn" = function() frmtmb.latent::mixture_mvn(2, 2),
  "frmtmb.learn::rlddm" = function() frmtmb.learn::rlddm("s"),
  "frmtmb.learn::bandit2arm_delta" =
    function() frmtmb.learn::bandit2arm_delta("s"),
  "frmtmb.learn::bandit2arm_dual" =
    function() frmtmb.learn::bandit2arm_dual("s"),
  "frmtmb.learn::bandit4arm2_kalman_filter" =
    function() frmtmb.learn::bandit4arm2_kalman_filter("s"),
  "frmtmb.learn::igt_orl" = function() frmtmb.learn::igt_orl("s"),
  "frmtmb.learn::igt_pvl_delta" = function() frmtmb.learn::igt_pvl_delta("s"),
  "frmtmb.learn::prl_fictitious" =
    function() frmtmb.learn::prl_fictitious("s"),
  "frmtmb.learn::ts_par7" = function() frmtmb.learn::ts_par7("s"))
for (nm in names(by_hand)) {
  out <- tryCatch(suppressWarnings(suppressMessages(by_hand[[nm]]())),
                  error = function(err) err)
  ok <- inherits(out, "frmtmb_family")
  cat("by hand:", nm, if (ok) "frmtmb_family" else
    paste("not a family:", class(out)[1L],
          if (inherits(out, "error")) conditionMessage(out)), "\n")
  if (ok) {
    fam_rows <- rbind(fam_rows, data.frame(
      family = sub("^.*::", "", nm), package = sub("::.*$", "", nm),
      how = "export, minimal args"))
  }
}


# custom families have no fixed likelihood (punch round 1)
fam_rows <- rbind(fam_rows, data.frame(family = "custom_family()",
                                       package = "frmtmb", how = "export"))

# tier with no structure added; a reading of the likelihood
# T1 unique maximum by a known theorem, for the (family, link) pairs the
#    theorem covers (the `t1_links` below): concave in the linear
#    predictor, or a closed-form profile. The theorem also needs a
#    full-rank design, which frame assembly checks (rank-deficient columns
#    are dropped), and no separation, which only some families check
#    (see the findings: S9 for binomial, bernoulli and beta_binomial; for
#    cumulative, categorical and poisson only the S8 limit certificate's
#    unclassed lost-SE warning). Any other link a T1 family accepts is T2.
# T2 no uniqueness theorem known to this lane; a maximum is checked by the
#    package's local tests only (gradient, Newton headroom, SE tiers)
# T3 known to have several maxima or a nonregular edge, with a search or
#    a certificate the package states (multistart, scan, proof)
# T4 known to have several maxima, and the package states no search
# NC no convergence criterion applies (a different axis from T1 to T4)
# U  not settled by this lane
t1_links <- list(
  gaussian = c("identity"),
  lognormal = c("identity"),
  poisson = c("log"),
  binomial = c("logit", "probit", "cloglog", "loglog"),
  bernoulli = c("logit", "probit", "cloglog", "loglog"),
  exponential = c("log"),
  geometric = c("log"),
  multinomial = c("logit"),
  categorical = c("logit"),
  cumulative = c("logit", "probit", "cloglog", "loglog"),
  sratio = c("logit", "probit", "cloglog", "loglog"),
  cratio = c("logit", "probit", "cloglog", "loglog"),
  acat = c("logit"),
  hurdle_poisson = c("log"))
t1_why <- c(
  gaussian = "OLS and a closed-form sigma",
  lognormal = "a gaussian on log(y)",
  poisson = "canonical log link: concave in eta",
  binomial = "log-concave F and 1 - F: concave in eta (cauchit is not log-concave)",
  bernoulli = "as binomial",
  exponential = "log link: -eta - y exp(-eta) is concave",
  geometric = "log link: y eta - (y + 1) log(1 + exp(eta)) is concave",
  multinomial = "baseline-category logit: concave",
  categorical = "baseline-category logit: concave",
  cumulative = "log-concave latent density: concave in (beta, thresholds) (Pratt 1981); frmtmb's threshold coordinates are a reparameterization",
  sratio = "a sequence of binary GLMs with a log-concave link",
  cratio = "as sratio",
  acat = "adjacent-category logit: concave",
  hurdle_poisson = "factorizes: a logit for hu and a zero-truncated poisson, an exponential family in log(mu); both parts concave (a reading; link of mu only)")
# the links each T1 family's constructor accepts, by a run
link_try <- c("identity", "log", "logit", "probit", "cloglog", "loglog",
              "cauchit", "inverse", "sqrt", "softplus", "squareplus",
              "1/mu^2", "probit_approx")
ns <- asNamespace("frmtmb")
ctor <- function(f) {
  if (exists(f, envir = ns, inherits = FALSE)) get(f, envir = ns) else
    frmtmb:::family_registry[[f]]
}
fl <- list()
for (f in names(t1_links)) {
  for (l in link_try) {
    ok <- tryCatch({
      fo <- suppressWarnings(suppressMessages(do.call(ctor(f), list(link = l))))
      inherits(fo, "frmtmb_family")
    }, error = function(e) FALSE)
    if (ok) {
      in1 <- l %in% t1_links[[f]]
      fl[[length(fl) + 1L]] <- data.frame(
        family = f, link = l, tier = if (in1) "T1" else "T2",
        reason = if (in1) t1_why[[f]] else
          paste0("link outside the theorem cited for ", f, " (", t1_why[[f]],
                 ")"))
    }
  }
}
fl <- do.call(rbind, fl)

tier <- c(
  huber = "T2|convex in beta for fixed sigma; joint not shown",
  negbinomial = "T2|concave in beta for fixed shape; shape may run to the poisson limit (limit certificate)",
  nbinom2 = "T2|as negbinomial",
  negbinomial2 = "T2|as negbinomial",
  nbinom1 = "T2|variance mean-linear; not shown",
  Gamma = "T2|concave in beta for fixed shape (log link); joint not shown",
  weibull = "T2|shape estimated; not shown",
  inverse.gaussian = "T2|not shown",
  beta = "T2|precision estimated; not shown",
  Beta = "T2|as beta",
  beta_binomial = "T2|precision may run to the binomial limit (limit certificate)",
  tweedie = "T2|power and dispersion estimated; series numerics",
  compois = "T2|truncated sums; numerics limit (cmp_limit_warning)",
  com_poisson = "T2|as compois",
  hurdle_negbinomial = "T2|as hurdle_poisson with a shape",
  hurdle_gamma = "T2|factorizes; the Gamma part has a shape",
  hurdle_lognormal = "T2|factorizes; the lognormal part has a sigma",
  hurdle_cumulative = "T2|factorizes",
  exgaussian = "T2|not shown",
  discrete_weibull = "T2|not shown",
  dirichlet = "T2|not shown",
  dirichlet2 = "T2|not shown",
  dirichlet_multinomial = "T2|not shown",
  logistic_normal = "T2|not shown",
  xbeta = "T2|kappa can be unplaced (xbeta_fit_check)",
  ordbeta = "T2|cutpoints can have no maximum (ordbeta_fit_check)",
  zero_one_inflated_beta = "T2|zoi_beta_fit_check",
  student = "T4|t location likelihood can be multimodal; nu can run to the gaussian or the Cauchy limit (diagnose unbounded_dpar)",
  skew_normal = "T3|alpha = 0 is a stationary point; a stationary escape restarts off it",
  von_mises = "T4|periodic location: several maxima",
  shifted_lognormal = "T4|the shift is a nonregular edge (a threshold parameter)",
  frechet = "T3|nu edge at 1 checked (frechet_fit_check)",
  gen_extreme_value = "T3|xi below -0.5 nonregular, edge at -1 checked (gev_fit_check)",
  asym_laplace = "T3|exact LP solution and a proof of the maximum (ald_polish): global by ald_global_case() with a fixed quantile and a constant sigma (the T1 subclass row), else by a global search, else local only",
  zero_inflated_asym_laplace = "T3|as asym_laplace plus a mixture weight",
  quantile_elf = "T3|Laplace sawtooth, scanned (elf_sawtooth_mark)",
  zero_inflated_poisson = "T4|a two-component mixture: several maxima possible",
  zero_inflated_negbinomial = "T4|as zero_inflated_poisson",
  zero_inflated_binomial = "T4|as zero_inflated_poisson",
  zero_inflated_beta = "T4|as zero_inflated_poisson",
  zero_inflated_beta_binomial = "T4|as zero_inflated_poisson",
  mixture = "T3|label symmetry; mixture starts (step starts, swaps) stated",
  "custom_family()" = "U|the user's likelihood: nothing can be said",
  # extensions
  wiener = "U|frmtmb.eam: diffusion likelihood, no statement",
  wiener_gng = "U|frmtmb.eam",
  lba = "U|frmtmb.eam",
  rdm = "U|frmtmb.eam",
  gddm = "U|frmtmb.eam",
  hmm = "T3|frmtmb.latent: label symmetry; hmm_starts() stated (its own relative-gradient verdict; refits' conditions muffled)",
  lca = "T3|frmtmb.latent: label symmetry; lca starts",
  mixture_mvn = "T4|frmtmb.latent: label symmetry",
  cox = "T2|frmtmb.survival: spline baseline on a simplex",
  royston_parmar = "T2|frmtmb.survival: hazard can be floored (rp checks)",
  cross_wishart = "U|frmtmb.coupling",
  rlddm = "U|frmtmb.learn: learning model, non-convex in the learning rate",
  bandit2arm_delta = "U|frmtmb.learn", bandit2arm_dual = "U|frmtmb.learn",
  bandit4arm2_kalman_filter = "U|frmtmb.learn", igt_orl = "U|frmtmb.learn",
  igt_pvl_delta = "U|frmtmb.learn", prl_fictitious = "U|frmtmb.learn",
  ts_par7 = "U|frmtmb.learn")

# a T1 family's own row carries the tier at its default link
# the default of the constructor's `link` argument (the first choice of a
# vector), which is what a call without `link =` gets
default_link <- function(f) {
  d <- formals(ctor(f))[["link"]]
  v <- tryCatch(eval(d, ns), error = function(e) NA_character_)
  if (is.character(v) && length(v)) v[1L] else NA_character_
}
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in names(t1_links)) {
  dl <- default_link(f)
  tr <- if (isTRUE(dl %in% t1_links[[f]])) "T1" else "T2"
  tier[[f]] <- paste0(tr, "|at its default link ", dl, "; by link in the ",
                      "family-link rows")
}

fam_rows$tier <- sub("[|].*$", "", tier[fam_rows$family])
fam_rows$reason <- sub("^[^|]*[|]", "", tier[fam_rows$family])
fam_rows$tier[is.na(fam_rows$tier)] <- "U"
fam_rows$reason[is.na(fam_rows$reason)] <- "no entry in the tier table"

# subclasses of a family that have a tier of their own
sub_rows <- data.frame(
  name = "asym_laplace, fixed quantile and constant sigma",
  tier = "T1",
  reason = paste0("the package proves the maximum global: concave in a ",
                  "reparameterization (ald_global_case(), R/ald-fixed.R)"))

# structures that move a model's tier, whatever its family; a reading
struct <- data.frame(
  structure = c(
    "random effects (Laplace)",
    "random effects, quadrature = TRUE",
    "random effects, importance =",
    "REML or profile = TRUE",
    "distributional submodel (dpar ~ x)",
    "nonlinear body (nlf, nl = TRUE)",
    "nonlinear body with poles",
    "mo() term",
    "gp() exact",
    "gp() approximate (k =)",
    "autocorrelation (ar, ma, arma, cosy, car, sar, fcor)",
    "latent residual (autocor on a non-gaussian family)",
    "mi() or me()",
    "random slope on a column far from zero",
    "prior (MAP)",
    "bounds (lb, ub)",
    "ODE body (frmtmb.ode)",
    "smooth (s(), t2(), ps())"),
  tier = c("T2", "T2", "NC", "T2", "T2", "T3", "T3", "T3", "T3", "T3", "T2",
           "T2", "T2", "T3", "same", "same", "U", "T2"),
  reason = c(
    "no concavity theorem for the marginal; local tests and boundary certificates",
    "an exact marginal for scalar blocks; nested rule settled and checked (quad_* classes)",
    "Monte Carlo objective: no gradient criterion applies (check_convergence() skips it); ESS and round-cap warnings only. Not T4: the axis is the convergence criterion, not several maxima",
    "integrated beta; as random effects",
    "joint concavity lost in general; limit certificate for family parameters",
    "several maxima; sign-pattern multistart from the default start (1 of 89 measured short with no warning, per ?frm)",
    "pole gaps searched (nl_pole_* classes)",
    "each sign of the scale has its own maximum; mo_search refits",
    "marginal grid starts compared at the stop (gp_ok); 1 of 744 measured short with no warning (per ?frm)",
    "white-limit ridge; gp_basis verdicts",
    "stationarity region; no statement of uniqueness",
    "Laplace bias rule (latres_laplace)",
    "Laplace over missing values; mi_laplace check",
    "several maxima; three starts under autoscale (frmtmb_autoscale_starts)",
    "a log-concave prior keeps a T1 pair T1; MAP otherwise",
    "a KKT point; bound-held parameters excluded from the verdict",
    "solver failures per group; no statement",
    "penalized; smoothing parameters as variance components"),
  stringsAsFactors = FALSE)

out <- rbind(
  data.frame(kind = "family", name = fam_rows$family,
             package = fam_rows$package, how = fam_rows$how,
             tier = fam_rows$tier, reason = fam_rows$reason),
  data.frame(kind = "family-link", name = paste0(fl$family, "(link = \"",
                                                 fl$link, "\")"),
             package = "frmtmb", how = "constructor accepted the link",
             tier = fl$tier, reason = fl$reason),
  data.frame(kind = "subclass", name = sub_rows$name, package = "frmtmb",
             how = "", tier = sub_rows$tier, reason = sub_rows$reason),
  data.frame(kind = "structure", name = struct$structure, package = "",
             how = "", tier = struct$tier, reason = struct$reason))
write.table(out, file.path(root, "dev", "design-d089", "dcert-tiers.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sink(file.path(od, "tiers.txt"))
cat("families:", nrow(fam_rows), "(core registry", length(core),
    "names + mixture + custom_family(); extensions",
    sum(fam_rows$package != "frmtmb"), ")\n")
cat("tier table entries never used:",
    paste(setdiff(names(tier), fam_rows$family), collapse = ", "), "\n")
cat("families by tier at the default link (no structure added):\n")
print(table(fam_rows$tier, fam_rows$package))
cat("(family, link) pairs of the T1 candidate families, by a run of each",
    "constructor over", length(link_try), "links:", nrow(fl), "accepted\n")
print(table(fl$family, fl$tier))
cat("T1 candidate families that accept a link outside the theorem:",
    length(unique(fl$family[fl$tier == "T2"])), "of", length(t1_links), "\n ",
    paste(unique(paste0(fl$family[fl$tier == "T2"], ":",
                        fl$link[fl$tier == "T2"])), collapse = ", "), "\n")
cat("subclass rows:", nrow(sub_rows), "; structures by tier:\n")
print(table(struct$tier))
cat("extension exports that need arguments (not called):",
    length(needs_args), "\n")
cat(paste(" ", needs_args), sep = "\n")
sink()
cat(readLines(file.path(od, "tiers.txt")), sep = "\n")
cat("DONE tiers\n")
