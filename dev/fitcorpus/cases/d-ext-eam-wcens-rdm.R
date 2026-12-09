# frmtmb.eam's rdm(2) with cens(), weights 1.5 and (1 | obs): outside the
# weights check, which core applies to its own families.
case <- list(
  id = "d-ext-eam-wcens-rdm",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.73.0 release': 'Extension",
    "families are outside the weights check.' (triage-087 part A, wrong-loud,",
    "open). Construction: dev/rel073-rev-fp.R (c5198119), part ext."),
  mechanism = "weights",
  family_group = "eam",
  extension = "frmtmb.eam",
  re = "observation-level intercept",
  method = "ML",
  packages = "frmtmb.eam",
  seed = 7L,
  data = function(seed) {
    set.seed(seed)
    dr <- frmtmb.eam::rdm_simulate(150L, v = c(3.0, 2.0), A = 0.5, k = 0.5,
                                   ndt = 0.2)
    cut <- stats::quantile(dr$rt, 0.75)
    dr$cens <- as.integer(dr$rt > cut)
    dr$ob <- pmin(dr$rt, cut)
    dr$choice[dr$cens == 1] <- 1L
    dr$obs <- factor(seq_len(nrow(dr)))
    dr$w <- 1.5
    dr
  },
  fit = function(d, ...) frm(bf(ob | vint(choice) + weights(w) + cens(cens) ~ 1 + (1 | obs)),
                             family = rdm(2), data = d, ...),
  ulp = fc_ulp_col("ob"),
  ref = list(
    # The fit runs away (logLik 1782.55 for wiener, 766.21 for rdm on the
    # item; the same on 0.88.0, warned): the tape reads ever higher as the
    # non-decision time or the observation-level sd moves out
    # (dev/dcorpus-probe2.log). Whether the likelihood has no maximum
    # there or the tape is wrong there (the review found the rdm tape wrong
    # as a drift goes to 0) is not proved, so no no_max: route A and a
    # second multi-start decide, and the case stays unsettled unless they
    # agree on a finite maximum.
    nstart = 30L
  )
)
