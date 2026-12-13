# frmtmb.eam's wiener() with cens(), weights 1.5 and (1 | obs): outside the
# weights check, which core applies to its own families.
case <- list(
  id = "d-ext-eam-wcens-wiener",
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
  seed = 29L,
  data = function(seed) {
    set.seed(seed)
    dd <- frmtmb.eam::ddm_simulate(120, mu = 0.8, bs = 1.4, ndt = 0.3,
                                   bias = 0.5)
    dd$code <- 0L
    dd$code[dd$rt > 1.1] <- 1L
    dd$y <- pmin(dd$rt, 1.1)
    dd$obs <- factor(seq_len(nrow(dd)))
    dd$w <- 1.5
    dd
  },
  fit = function(d, ...) frm(bf(y | dec(upper) + weights(w) + cens(code) ~ 1 + (1 | obs),
                                bias = 0.5), family = wiener(), data = d, ...),
  ulp = fc_ulp_col("y"),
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
