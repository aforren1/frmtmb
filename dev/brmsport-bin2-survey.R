# Survey of bin 2P: the assertions of brms's suite (270 in 2.23.0) that
# read a brms object frmtmb builds differently. Groups them by the
# object they read, says what adapter frmtmb would need, and classifies
# every assertion that is not ported.
#
#   Rscript dev/brmsport-bin2-survey.R
#
# The names each block calls are READ from its parsed source, not typed:
# every function name in the block that the installed brms defines is
# listed as exported or internal. Writes dev/brmsport-bin2-groups.tsv
# (one row per group) and dev/brmsport-bin2-survey.tsv (one row per
# assertion), which dev/brmsport-bin2-ledger.R reads.
#
# The libraries are FRMTMB_PORT_LIB's, as the runs', so the brms read
# here is the brms the runs load.
source("dev/brmsport-suite.R")
brms_suite_set_libs()
brms_suite_header()
# a name classified against another release's namespace is misfiled
# silently, so the survey refuses to read across releases
if (!identical(format(utils::packageVersion("brms")), brms_suite_version)) {
  stop("installed brms ", format(utils::packageVersion("brms")),
       " is not the suite's ", brms_suite_version)
}
source("dev/brmsport-bin2-blocks.R")
source("dev/brmsport-bin2-adapters-spec.R")
topic_of <- function(f) sub("^tests[.](.*)[.]R$", "\\1", f)
bns <- asNamespace("brms")
bexp <- getNamespaceExports("brms")

blocks <- brms_bin_blocks("2P")
group_of <- function(b) {
  f <- b$file; l <- b$label
  # brms 2.24.0's two new files check the same d/p/q functions
  if (f %in% c("tests.distributions.R", "tests.com_poisson.R",
               "tests.distributions_analytical.R")) {
    if (grepl("ordinal|categorical|sratio|cratio", l)) return("G2")
    return("G1")
  }
  switch(f,
         "tests.log_lik.R" = "G3",
         "tests.posterior_predict.R" = "G4",
         "tests.brmsterms.R" = "G5",
         "tests.brmsfit-helpers.R" =
           if (grepl("autocorrelation", l)) "G6" else "G7",
         stop("no group for ", f, ": ", l))
}

# What each group reads, what frmtmb has that it could map onto, the
# cost, and the verdict class of an assertion left unported.
groups <- data.frame(stringsAsFactors = FALSE, rbind(
  c("G1",
      paste0(
        "brms's exported d/p/q/r functions of its own families ",
        "(dstudent_t, dskew_normal, dvon_mises, dbeta_binomial, ",
        "dzero_inflated_*, dhurdle_*, dwiener, ...) and the ",
        "multivariate normal and Student t"),
      paste0(
        "every exported family constructor's $lpdf(y, dpars, ",
        "aterms) (a log density) and $sim(dpars, aterms, n); ",
        "$cdf where the family has one. No quantile function, ",
        "and no multivariate density outside a fit"),
      paste0(
        "low for the d and r functions of the families frmtmb has: ",
        "a shim per brms signature over row_lpdf() and sim_draw() ",
        "(ported, fix round 2). p needs a CDF, which only ",
        "inverse.gaussian has; q has no counterpart"),
      # the unported G1 rows are the multivariate normal and t block
      # (this class) and the wiener block (its own override below)
      "no-density",
      paste0(
        "decision: frmtmb has no multivariate normal or t density ",
        "outside a fit (the rescor density is built inside the ",
        "objective), and SPEC.md:153-154 puts numeric d/p/q/r ",
        "functions outside frmtmb, in gamlss.dist or extraDistr; ",
        "brms's 8 validation messages of these functions have no ",
        "counterpart either")),
  c("G2",
      paste0(
        "brms's unexported ordinal and categorical densities and ",
        "link maps on arrays (brms:::dcumulative, dsratio, ",
        "link_cumulative, inv_link_sratio, dcategorical, ",
        "link_categorical, ...), called unqualified inside ",
        "brms's own test environment"),
      paste0(
        "the ordinal densities: each ordinal family object's ",
        "exported ord_lpdf_make(identity), a thin read (ported); ",
        "the inverse links on arrays, the same read (fix 2b); the ",
        "categorical probability maps, the categorical family's ",
        "row density (lane bin2port). The link maps from ",
        "probabilities to predictors: none, frmtmb exports no map ",
        "from category probabilities to linear predictors"),
      paste0(
        "low for the two density blocks; high for the link maps ",
        "(the array convention, draws x observations x ",
        "categories, would be new frmtmb functions)"),
      "brms-internal",
      paste0(
        "reads brms's unexported ordinal and categorical array ",
        "densities and link maps; frmtmb has no counterpart")),
  c("G3",
      paste0(
        "brms:::log_lik_<family>(i, prep), with prep a ",
        "hand-built brmsprep (dpars as draws x observations ",
        "matrices, data$Y, trials, weights, cens)"),
      paste0(
        "every exported family constructor's $lpdf(y, dpars, ",
        "aterms), documented in ?frmtmb_family: a thin adapter ",
        "evaluates it per draw at observation i; an ordinal ",
        "family's ord_lpdf_make(identity) takes brms's ",
        "thresholds; a categorical-like family takes brms's ",
        "per-category mu1, mu2, ... by position (lane bin2port). ",
        "Autocorrelation (ARMA, SAR, FCOR), multivariate and ",
        "custom-family preps have no such read"),
      paste0(
        "low for the univariate families (one adapter, a dpar ",
        "name map and brms's reference densities bound as data); ",
        "high for the rest"),
      "not-ported",
      paste0(
        "not ported, by cost: the prep needs more than the thin ",
        "adapter reads (ARMA, SAR or FCOR structure, a multivariate ",
        "response, wiener's frmtmb.eam family), and ",
        "frmtmb has each of these models, so the row is transferable ",
        "and stays in the rate's denominator")),
  c("G4",
      "brms:::posterior_predict_<family>(i, prep), the same brmsprep",
      paste0(
        "every exported family constructor's $sim(dpars, aterms, ",
        "n), documented in ?frmtmb_family: a thin adapter draws ",
        "per draw at observation i; an ordinal family's ",
        "ord_sim_make(identity). The same exclusions as G3"),
      "low for the univariate families; high for the rest",
      "not-ported",
      paste0(
        "not ported, by cost, as in G3: frmtmb simulates each of ",
        "these models, so the row is transferable and stays in the ",
        "rate's denominator")),
  c("G5",
      paste0(
        "brms:::brmsterms(), check_re_formula(), ",
        "update_re_terms(): brms's parsed-formula object and its ",
        "formula editors"),
      paste0(
        "none exported: frm(dry_run = 'frame') returns frmtmb's ",
        "assembled frame, whose structure is not brmsterms's (no ",
        "allvars, no dpars list in brms's shape); re_form_arg() ",
        "resolves a re_formula against a fit, not against a ",
        "formula"),
      "high: an adapter would re-derive brms's object from frmtmb's frame",
      "brms-internal",
      "reads brms:::brmsterms() or its formula editors, brms internals"),
  c("G6",
      paste0(
        "brms:::get_cor_matrix_ar1(), _ma1(), _arma1(), _cosy(), ",
        "_ident(): autocorrelation matrices from parameter draws"),
      paste0(
        "autocor_matrix(fit) is exported but reads a FITTED ",
        "model's correlation, and returns a correlation matrix ",
        "where brms's AR and ARMA matrices are the covariance at ",
        "unit innovation variance; there is no function of the ",
        "parameter"),
      paste0(
        "medium: an adapter would fit a model at the given ",
        "parameter or call internals"),
      "brms-internal",
      paste0(
        "reads brms:::get_cor_matrix_*(), brms internals; ",
        "autocor_matrix() takes a fit")),
  c("G7",
      paste0(
        "brms:::insert_refcat(): the reference category of a ",
        "categorical linear predictor"),
      "none",
      "high: no counterpart",
      "brms-internal",
      "reads brms:::insert_refcat(), a brms internal")))
names(groups) <- c("group", "reads", "frmtmb_counterpart", "cost",
                   "class", "reason")

# Lane bin2port: the G3 and G4 blocks left to the survey, each with the
# class and reason a run of frmtmb 0.71.0 gives it rather than the
# group's "frmtmb has each of these models" (dev/bin2port-probe4.R, log
# dev/bin2port-out/probe4.txt). frmtmb 0.71.0 had no sar() and no
# fcor(), so those rows were gaps; the 0.76.0 round ported all 13 (sar()
# through frmtmb.spatial, fcor() in core), so they carry no class of
# their own and the ledger's verdict is theirs. frmtmb fits
# arma(cov = TRUE), and log_lik() of
# its draws refuses it, so brms's leave-one-out conditional density of
# each observation is a gap too: the quantity is well defined, brms
# computes it, and no scope document puts it outside frmtmb (review
# 2026-10-14, finding 1). The multivariate and ARMA posterior_predict
# rows remain transferable, at the cost named.
bp_fit_bound <- function(what) c("not-ported", paste0(
  "not ported (cost): frmtmb ", what, ", but its density and its ",
  "simulator of the structure read a fit (the correlation parameters ",
  "from fit$estimates, the structure from fit$frame) and no exported ",
  "function takes brms's per-draw matrices, so a port must construct ",
  "a fit per draw or call internals: not a thin read"))
# The custom-family rows are a decision (the user's, 2026-11-09, lane
# hollow): frmtmb serves log_lik() and posterior_predict() of a custom
# family from the slots given at construction, and has no prep and no
# dispatch by name to port to (dev/hollow-findings.md, Row 3).
bp_custom <- c("brms-internal", paste0(
  "decision: brms's custom family dispatches to a user's prep-level ",
  "function, log_lik_<name>(i, prep) or posterior_predict_<name>(i, ",
  "prep), found by name and fed brms's internal prep, and the row calls ",
  "brms:::log_lik_custom() or brms:::posterior_predict_custom() on a ",
  "hand-built prep. frmtmb's custom_family() is frmtmb_family(), which ",
  "takes lpdf(y, dpars, aterms) and sim(dpars, aterms, n) at ",
  "construction and serves log_lik() and posterior_predict() from them, ",
  "so frmtmb has no prep and no dispatch by name, by design"))
bin2port_g34 <- list(
  "log_lik for multivariate linear models runs without errors" =
    bp_fit_bound(paste(
      "fits gaussian and student responses with set_rescor(TRUE), and",
      "log_lik() of its draws answers per row (rescor_row_loglik())")),
  "log_lik for ARMA models runs without errors" = c("absent",
    paste0(
      "gap: frmtmb fits arma(cov = TRUE), and log_lik() of its draws ",
      "refuses it ('needs a likelihood that factors into one term per ",
      "observation ... a column of the matrix would be a GROUP'), ",
      "pointing to the cov = FALSE form, which it supports; brms's row ",
      "is the leave-one-out conditional density of one observation ",
      "given the rest of its group, which frmtmb does not compute")),
  "log_lik_custom runs without errors" = bp_custom,
  "posterior_predict for multivariate linear models runs without errors" =
    bp_fit_bound(paste(
      "simulates gaussian and student responses with set_rescor(TRUE)")),
  "posterior_predict for ARMA covariance models runs without errors" =
    bp_fit_bound(paste(
      "simulates arma(cov = TRUE) models (sim_autocor_rows(), with the",
      "group patterns of the fitted frame and the correlation from",
      "thetaac); brms's matrices are the covariance at unit innovation",
      "variance and its prep adds se")),
  "posterior_predict_custom runs without errors" = bp_custom,
  # lane port224: brms 2.24.0's two new blocks the port leaves here
  "posterior_predict_custom does not let p partially match prep" =
    bp_custom,
  "cdfs used for truncation accept 'lower.tail'" = c("brms-internal",
    paste0(
      "decision: the block lists the p functions of brms's own namespace ",
      "(ls(asNamespace(\"brms\"), pattern = \"^p[a-z_0-9]+$\")) and ",
      "asserts that each names a lower.tail argument, and that ",
      "betareg::pxbeta() does: a property of brms's and betareg's ",
      "function signatures. frmtmb has no exported p functions (its ",
      "CDFs are family slots, cdf and lccdf or cdf_log, both tails by ",
      "construction), so there is nothing of frmtmb's to list")))

rows <- list()
for (b in blocks) {
  g <- group_of(b)
  nm <- unique(unlist(lapply(b$stmts, all.names)))
  bn <- nm[vapply(nm, function(n) {
    exists(n, envir = bns, inherits = FALSE, mode = "function")
  }, NA)]
  bn <- setdiff(bn, c("expect_equal", "expect_true", "expect_error",
                      "expect_length", "expect_warning", "expect_is",
                      "SW", "SM"))
  ported <- b$file %in% names(bin2_adapted) &&
    b$label %in% bin2_adapted[[b$file]]$blocks
  for (j in seq_along(b$stmts)) {
    # a statement can hold several assertions (a loop, SW(expect_...));
    # it is one ledger row carrying their count, as the audit counts them
    k <- n_expect(b$stmts[[j]])
    if (k == 0L) next
    # A block whose unported rows take a class other than their group's.
    # brms's G1 wiener block compares brms's two wiener backends
    # (RWiener, rtdists); frmtmb.eam has one implementation, so a shim
    # would make the two calls the same one and the assertion hollow.
    # frmtmb.eam's density agrees with both backends to 5.7e-14 on the
    # log scale at the block's inputs (dev/remeasure-bin2-wiener-g1.R).
    ov <- if (grepl("^wiener distribution", b$label)) {
      c("brms-backends", paste0(
        "decision: the block compares brms's two wiener backends with ",
        "each other; frmtmb.eam has one implementation, which agrees ",
        "with both to 5.7e-14 on the log scale at the block's inputs ",
        "(dev/remeasure-bin2-wiener-g1.R)"))
    } else if (b$label %in% c("dcategorical() works correctly",
               "inv_link_categorical() works correctly for arrays")) {
      # fix 2b: the categorical probability map, which frmtmb's
      # categorical family has; the same class as the categorical
      # log_lik and posterior_predict rows. Lane bin2port ported both
      # blocks (brms_g2_cat_shims), so the ledger reads this class only
      # if they leave dev/brmsport-bin2-adapters-spec.R
      c("not-ported", paste0(
        "not ported (cost): brms's categorical probability map, which ",
        "frmtmb's categorical family computes; the existing adapter ",
        "refuses brms's mu1/mu2 layout, as for the categorical log_lik ",
        "and posterior_predict rows"))
    } else if (!is.null(bin2port_g34[[b$label]])) {
      bin2port_g34[[b$label]]
    } else if (g == "G1" && b$file %in% c("tests.com_poisson.R",
                                          "tests.distributions_analytical.R")) {
      # lane port224: these rows took G1's reason, which names the
      # multivariate normal and t block; the class is the 0.87.0
      # consolidation's, unchanged
      c("no-density", paste0(
        "decision (the 0.87.0 consolidation): brms 2.24.0's new file ",
        "tests brms's own numeric d/p/q/r functions by name (and, for ",
        "com_poisson, its series and Stan functions); SPEC.md:153-154 ",
        "puts numeric d/p/q/r functions outside frmtmb. Classified by ",
        "file, not block by block"))
    } else {
      c("", "")
    }
    rows[[length(rows) + 1L]] <- data.frame(
      id = sprintf("%s:%d", topic_of(b$file), b$lines[j]), file = b$file,
      n = k, block = gsub("[\r\n\t]+", " ", b$label), group = g,
      ported = ported, class = ov[1], reason = ov[2],
      brms_exported = paste(intersect(bn, bexp), collapse = " "),
      brms_internal = paste(setdiff(bn, bexp), collapse = " "),
      stringsAsFactors = FALSE)
  }
}
S <- do.call(rbind, rows)
stopifnot(sum(S$n) == brms_suite_n("2P"), !anyDuplicated(S$id))
gs <- tapply(S$n, S$group, sum)
groups$assertions <- as.integer(gs[groups$group])
groups$blocks <- vapply(groups$group, function(g) {
  length(unique(S$block[S$group == g]))
}, 1L)
groups$ported <- vapply(groups$group, function(g) {
  sum(S$n[S$ported & S$group == g])
}, 1L)
utils::write.table(S, "dev/brmsport-bin2-survey.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE)
utils::write.table(groups, "dev/brmsport-bin2-groups.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE)
cat("2P assertions:", sum(S$n), "in", nrow(S), "statements of",
    length(blocks), "blocks; ported:", sum(S$n[S$ported]), "\n\n")
print(groups[c("group", "blocks", "assertions", "ported", "class")],
      row.names = FALSE)
cat("\nbrms functions read, per group (from the parsed blocks):\n")
for (g in groups$group) {
  s <- S[S$group == g, ]
  cat(sprintf("%s exported: %s\n   internal: %s\n", g,
              paste(sort(unique(unlist(strsplit(s$brms_exported, " ")))),
                    collapse = " "),
              paste(sort(unique(unlist(strsplit(s$brms_internal, " ")))),
                    collapse = " ")))
}
