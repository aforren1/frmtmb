# The verdicts of bin 2T, the 61 assertions that read a posterior, and
# the object each is judged on. Writes dev/brmsport-bin2-targets.tsv and
# dev/brmsport-bin2-verdicts-manual.tsv, which dev/brmsport-bin2-ledger.R
# reads. Written as a script so the reasons are reviewable R strings and
# not hand-typed tab-separated text.
#
#   Rscript dev/brmsport-bin2-verdicts-2t.R
#
# THE TARGET. A 2T assertion reads a posterior. frmtmb.sample's draws
# are frmtmb's posterior, so the 60 methods rows are judged on
# frm_sample() draws of the fixture (target frmtmb.sample), brms's text
# unchanged. The same text also runs on the maximum-likelihood fixture
# fit (frmtmb); that run is the restatement for ML, recorded beside the
# verdict and not counted. priors:130 is core-tier (default_prior()),
# judged on frmtmb. Constructions: dev/remeasure-bin2-probe1.R, log
# dev/remeasure-out/probe/bin2-probe1.txt.
m <- "brmsfit-methods"
ids <- function(...) paste0(m, ":", c(...))
targets <- rbind(
  # 117 and 121 are new in brms 2.24.0: bayes_R2()'s fallback warning
  # and its method = "residual"
  data.frame(id = ids(117, 121, 124, 127, 129, 142, 144, 146, 148,
                      439, 440, 441, 448, 449, 452, 453, 454, 455, 458, 461, 463, 466,
                      473, 475, 477, 484, 485, 486, 493, 496, 503, 514,
                      517, 518, 525, 528, 529, 532, 539, 550, 553, 554,
                      561, 568, 569, 976, 978, 980, 981, 983, 984, 986,
                      1017, 1022, 1027, 1028, 1030, 1032, 1033, 1036),
             target = "frmtmb.sample"),
  data.frame(id = "priors:130", target = "frmtmb"))
# the ids above are brms 2.24.0's lines (re-keyed from 2.23.0's at
# 0.87.0); another release's bin 2T is refused here rather than judged
# on rows that moved
source("dev/brmsport-suite.R")
if (nrow(targets) != brms_suite_n("2T")) {
  stop("bin 2T has ", brms_suite_n("2T"), " assertions in brms ",
       brms_suite_version, "; the targets list ", nrow(targets))
}
stopifnot(!anyDuplicated(targets$id))

v <- list()
add <- function(id, pkg, verdict, class, reason) {
  v[[length(v) + 1L]] <<- data.frame(id = id, pkg = pkg, verdict = verdict,
                                     class = class, reason = reason)
}
S <- "frmtmb.sample"
F <- "frmtmb"

## On the draws: the verdicts that count --------------------------------
add(ids(127), S, "defect", "argument", paste(
  "bayes_R2() on draws refuses newdata and re_formula by name ('has no",
  "argument'); brms's bayes_R2() passes both to posterior_epred(), and",
  "frmtmb.sample's posterior_epred() takes newdata"))
add(ids(148), S, "cannot transfer", "fixture", paste(
  "coef(fit4 draws)$subject is 8 x 4 x 7: brms's 8 coefficients less",
  "disc_Intercept, because fixture 4 drops disc ~ 1 (frmtmb's ordinal",
  "families have no disc). The other 7 names are brms's"))
add(ids(440), S, "defect", "method", paste(
  "logLik() of draws has no method ('no applicable method'); brms's",
  "logLik() of a brmsfit is log_lik(), the draws x observations matrix,",
  "25 x 40 on brms's fixture 1"))
for (k in c(448, 449)) add(ids(k), S, "divergence", "policy", paste(
  "LOO() is brms's deprecated spelling; frmtmb.sample refuses it by name",
  "and names loo()"))
for (k in 452:455) add(ids(k), S, "defect", "argument", paste(
  "loo(fit1, fit1): frmtmb.sample's loo() takes one model and refuses",
  "several by name, naming loo_compare(); brms returns a loolist with",
  "the comparison. Not a decision: dev/brms-api-diff.md (c) lists",
  "compare = and model_names = on loo() and waic() as Small open work",
  "(fix round 1; owner lane postfix)"))
add(ids(475), S, "defect", "hollow", paste(
  "holds on a NULL newdata: draws carry no $data, so fit6$data is NULL,",
  "and loo() on draws swallows newdata in its dots anyway: loo(d6,",
  "newdata = 20 rows) returns all 40 pointwise rows",
  "(dev/remeasure-bin2-probe1.R). brms computes the elpd on newdata.",
  "Marked by hand"))
# brmsfit-methods:477 on draws holds at 0.87.0: brms 2.24.0's row reads
# loo_compare()'s elpd_diff column by name (its 2.23.0 row, :471, read
# [2, 1], the model name under loo 2.10.1, and was "cannot transfer,
# upstream"); the run decides the verdict
for (k in 484:486) add(ids(k), S, "divergence", "policy", paste(
  "loo_subsample() on draws is refused by name: its point is a cheap",
  "approximation for data too large to evaluate, which a frmtmb model",
  "is not"))
absent <- list(c(493, 496, "loo_R2"), c(503, 514, 517, 518, "loo_epred"),
               c(525, 528, 529, 532, "loo_linpred"),
               c(539, 550, 553, 554, "loo_predict"),
               c(561, "loo_predictive_interval"),
               c(568, 569, "loo_model_weights"))
for (a in absent) {
  fn <- a[length(a)]
  for (k in a[-length(a)]) add(ids(k), S, "cannot transfer", "absent",
    paste0(fn, "() does not exist in frmtmb or frmtmb.sample ('could not ",
           "find function'). On draws it has a meaning (brms computes it ",
           "from the PSIS weights loo() already builds), so this is a ",
           "gap, not a decision"))
}
add(ids(1017), S, "divergence", "policy", paste(
  "WAIC() is brms's deprecated spelling; frmtmb.sample refuses it by",
  "name and names waic()"))
for (k in c(1027, 1028)) add(ids(k), S, "defect", "argument", paste(
  "waic(fit1, fit1): frmtmb.sample's waic() takes one model and refuses",
  "several by name, as loo() does (brmsfit-methods:452): open work in",
  "dev/brms-api-diff.md (c), owner lane postfix"))
add(ids(1033), S, "divergence", "policy", paste(
  "reads waic1, the result of WAIC(), refused by name",
  "(brmsfit-methods:1017); compare_ic() is brms's deprecated comparison",
  "and frmtmb has none"))
add("priors:130", F, "divergence", "policy", paste(
  "default_prior() describes frm(), which is flat in every slot (the",
  "policy of bin-1 priors:85); brms's student_t(3, -8, 2.5) is its",
  "sampling default for the intercept, shifted by the offset"))

## On the ML fit: the restatement, recorded and not counted -------------
nd <- function(k, why) add(ids(k), F, "divergence", "no-draws", why)
for (k in c(117, 121, 124, 127, 129)) nd(k, paste(
  "bayes_R2() is refused by name on a maximum-likelihood fit: it is",
  "computed per posterior draw"))
# brmsfit-methods:142 and 146 on the fit hold since coef() returns
# brms's arrays (0.85.0); their divergence rows are gone, as from
# dev/brmsport-bin2-verdicts-manual.tsv. 148 held while fixture 4 wrote
# (1 + x2 || subject), whose coef() had 8 columns by another count; with
# (cs(x2) || subject), brms's own term, it reads as on the draws
add(ids(148), F, "cannot transfer", "fixture", paste(
  "coef(fit4)$subject is 8 x 4 x 7: brms's 8 coefficients less",
  "disc_Intercept, because fixture 4 drops disc ~ 1. The other 7 names",
  "are brms's"))
nd(144, "coef(summary = FALSE) is refused by name on a fit (D3)")
for (k in c(439, 441)) nd(k, paste(
  "log_lik() is refused by name on a fit: it is the pointwise likelihood",
  "at every posterior draw"))
nd(440, paste("ndraws() is refused by name on a fit; logLik() of a fit is",
              "stats' scalar log-likelihood"))
for (k in c(448, 449, 452:455, 458, 461, 463, 466, 473, 475)) nd(k,
  paste("loo() and LOO() are refused by name on a maximum-likelihood fit,",
        "naming AIC() and loo(frm_sample(fit))"))
nd(477, paste("loo() and LOO() are refused by name on a maximum-likelihood",
              "fit, naming AIC() and loo(frm_sample(fit)). Re-keyed from",
              "brmsfit-methods:471 at 0.87.0; text changed; verdict to",
              "recheck"))
for (k in c(484:486, 493, 496, 503, 514, 517, 518, 525, 528, 529, 532,
            539, 550, 553, 554, 561, 568, 569)) nd(k, paste(
  "a leave-one-out quantity over posterior draws, which a",
  "maximum-likelihood fit has none of; the function is also absent",
  "from frmtmb core"))
nd(983, "VarCorr(summary = FALSE) is refused by name on a fit (D3)")
for (k in c(1017, 1022, 1027, 1028, 1030, 1032, 1033, 1036)) nd(k, paste(
  "waic(), WAIC() and add_criterion('waic') are refused by name on a",
  "maximum-likelihood fit: WAIC averages over posterior draws"))

V <- do.call(rbind, v)
# the verdict moves of the 0.71.0 consolidation
V <- source("dev/rel071-bin2-moves.R")$value(V, "2t")
# the verdict moves of the 0.73.0 consolidation
V <- source("dev/rel073-bin2-moves.R")$value(V, "2t")
# the verdict moves of the 0.81.0 consolidation (lane hollow's Row 2)
V <- source("dev/rel081-bin2-moves.R")$value(V, "2t")
# loo_linpred() of a cs() fit holds a layer per threshold since 0.79.0 (frm_linpred()
# reads the cs() offsets), so the row holds and has no verdict
V <- V[!(V$id == "brmsfit-methods:529" & V$pkg == "frmtmb.sample"), ]
stopifnot(!anyDuplicated(V[c("id", "pkg")]),
          all(V$id %in% targets$id), all(nzchar(V$reason)),
          !any(grepl("\t", V$reason)))
utils::write.table(targets, "dev/brmsport-bin2-targets.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE)
utils::write.table(V, "dev/brmsport-bin2-verdicts-manual.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE)
cat("targets:", nrow(targets), " manual verdicts:", nrow(V), "(",
    sum(V$pkg == S), "on draws,", sum(V$pkg == F), "on the fit )\n")
