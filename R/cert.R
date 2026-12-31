# The certificate of a fit: one verdict object per fit, and one condition
# per verdict level.
#
# Every verdict that says whether the reported point is the maximum, or
# whether its standard errors hold, is raised through cert_signal(). Its
# raise sites stay where their checks are. frm() evaluates the fit inside
# cert_collect(), which takes these conditions as they come, so that the
# fit can say them once, at its end, grouped by level and with the
# precedence of the levels applied (cert_emit()). A raise outside frm()
# (a post-fit check, a deferred standard-error report) reaches its caller
# at once, with the same classes.

#' The certificate of a fit
#'
#' @description
#' Every fit that [frm()] returns carries `fit$cert`, its certificate: a
#' verdict on whether the reported point is the maximum and whether its
#' standard errors hold. A fit whose verdict is not "certified" says so in
#' one condition per level, each of its own class. `summary()` and
#' `print()` of a fit give the level in one line, and [diagnose()] prints
#' the whole certificate.
#'
#' @section Levels:
#' \describe{
#'   \item{certified}{No condition. The point passed every check that its
#'     tier runs (see "Scope"). The standard errors are those of
#'     `frm()`'s own route at the reported point.}
#'   \item{certified, edge}{Class `frmtmb_cert_edge`. As "certified", but
#'     the named parameters are at an edge of their range: a standard
#'     deviation at 0, a correlation at a limit, a coefficient at the end
#'     of its range, separation, a family's nonregular edge or an
#'     asymmetric Laplace kink. A coefficient at the end of its range is
#'     one where the likelihood has no maximum. Reason "runoff": the
#'     standard-error check found coefficients run off toward the end
#'     of their range, along which the likelihood gains no more than its
#'     tolerance (a
#'     poisson level whose counts are all 0, a gaussian whose every row
#'     is right-censored, a probability slope that separates), and the
#'     parameters that end leaves undetermined; the evidence
#'     (`fit$cert$evidence$se_lost`) labels their standard errors
#'     "limit". Reasons "thres_unplaced", "ordbeta_no_max", "zoi_coi" and
#'     "xbeta_no_max": a threshold
#'     that only bounds categories no row takes, the cutpoints of an
#'     ordered beta with no exact 0 or 1, the `coi` and `zoi` of a
#'     zero-one-inflated beta with no exact 0 or 1, and the `kappa` of an
#'     `xbeta()` that goes to 0; the evidence labels theirs
#'     "runoff".
#'     Their standard errors do not exist and are
#'     `NaN`; the others are those of the model at that edge. It is a
#'     message where the reason is a message (a variance component at 0,
#'     as lme4 reports a singular fit) and a warning where the reason is
#'     one (separation, the Frechet and generalized extreme value edges).}
#'   \item{not certified: short}{Class `frmtmb_cert_short`, a warning. The
#'     point may not be the maximum. The reason names the check: the
#'     optimizer's code, the gradient, the gain of a Newton step, a
#'     search that did not settle, a proof that is only local, a stop
#'     at a pole or a saddle, a higher point that only one start of the
#'     start check reached (the search may be thin there; the fit need
#'     not be wrong), or a start check whose fit from a higher end
#'     failed, did not end above the first fit ("lost"), or is not at a
#'     maximum by its own checks ("irregular"). A quadrature rule that did
#'     not settle or
#'     ran off, a local mode of a posterior that has no maximum, a stop
#'     at the end of a prior's support that is not shown to be the
#'     maximum, a family's objective that is a floor at the estimate, and
#'     a `skew_normal()` fit whose log-likelihood is higher
#'     in the half-normal limit (reason "skew_limit") are short too. The
#'     last is a message, not a warning, on a fit with no latent effect.
#'     The estimates and standard errors are those of the stop.}
#'   \item{not certified: undetermined}{Class `frmtmb_cert_undetermined`,
#'     a warning. At the point the data do not determine a combination of
#'     the named parameters. A start check that could not read the fit's
#'     own objective at its point (reason "starts_unread", no parameters
#'     named) is undetermined too: whether a higher point exists is not
#'     known. Their standard errors are not finite (`NaN`
#'     in [vcov()] and [confint()], `NA` in the random-effect table of
#'     `summary()`); the others keep the inverse of the Hessian with that
#'     direction removed. A separation that only a proper prior holds is
#'     one: the prior gives the objective a maximum, but the likelihood is
#'     flat to rounding there. Separation that no prior holds is an edge.
#'     A standard error that the standard-error check loses because the
#'     data do not determine its direction (the flat part of its Hessian,
#'     or a direction a design makes exactly flat) is undetermined too
#'     (reason `lost_flat`), whichever check reads the direction first.
#'     A loss at an edge (a variance the likelihood ignores below its
#'     estimate, a coefficient run off, a downward direction a step does
#'     not confirm) is "se", and a direction another verdict names has
#'     that verdict's level.
#'     The flat-direction test reads the outer Hessian at the reported
#'     point at unit diagonal and calls a direction flat when the smallest
#'     eigenvalue over the largest is at least -1e-6 and below 1e-6. A fit
#'     that reads flat there is read again where its designs are well
#'     conditioned (orthogonal columns, a nonlinear body's Jacobian, a
#'     random slope centered), and is not flat if that reading is at or
#'     above 1e-3, where an identified design reads near 1; a direction
#'     is also not flat where the standard-error check's own reading of
#'     the Hessian has no eigenvalue that small. So a covariate far from
#'     zero or a raw polynomial is ill-conditioned, not undetermined, and
#'     a ridge that only a weak prior curves stays undetermined.}
#'   \item{not certified: SE}{Class `frmtmb_cert_se`, a warning. The point
#'     passed the checks of its value, but the named standard errors are
#'     lost or not to be trusted, for the reason given. A family's verdict
#'     that its likelihood does not place the named parameters is one: a
#'     mixture whose components the data do not tell apart, or an
#'     observation-level variance beside a free residual sd. The
#'     flat-direction test does not read those parameters again.}
#' }
#' A refusal is an error (class `frmtmb_error`), and no fit is returned.
#' Class `frmtmb_cert_moved`, a message, is news rather than a verdict: a
#' search found a higher point than the first fit and `frm()` returns that
#' fit. From the start check, the fit returned is a fit of the model from
#' the higher end, with its own standard errors and verdicts; a verdict of
#' that fit (a proof that is only local, say) is said even where the
#' starts agree.
#'
#' Each of these classes is also of class `frmtmb_cert`, so
#' `tryCatch(frmtmb_cert = )` or `withCallingHandlers(frmtmb_cert = )`
#' takes every verdict of a fit. Eleven reasons keep a class of their own
#' in front of the class of their level. Seven are of the edge level:
#' `frmtmb_ald_no_se`, `frmtmb_frechet_nu_edge`,
#' `frmtmb_frechet_nu_near_edge`, `frmtmb_gev_xi_edge`,
#' `frmtmb_gev_xi_near_edge`, `frmtmb_gev_xi_nonregular` and
#' `frmtmb_latres_dispersion`. Four are of the short level:
#' `frmtmb_quad_unsettled`, `frmtmb_quad_unanchored`,
#' `frmtmb_quad_runoff` and `frmtmb_prior_unbounded_local`.
#'
#' When levels meet on one fit:
#' \itemize{
#'   \item One direction has one verdict. A parameter that another
#'     verdict names (an edge, a lost standard error, a separation, a
#'     proved alias, a degenerate component of an ordinal mixture) is not
#'     named again by the flat-direction test, which reads the parameters
#'     that remain with those held. A gp() verdict holds the sd and
#'     length scales of the blocks it judged, and no other block: two
#'     blocks on different responses, dpars or nlpars can have the same
#'     label. A degenerate component's verdict holds what its directions
#'     move: a step function's mu, disc and thresholds, and for the other
#'     endings only the thresholds they name. Where the standard-error
#'     check waits for the first standard-error use, and the test reads a
#'     flat direction, the check runs first, so what it names (a variance
#'     at zero, for one) is held too. When the flat-direction test runs
#'     the waiting standard-error check, the check's report comes at the
#'     fit.
#'     A short stop does not explain a direction.
#'   \item "short" with "undetermined" or with "SE": each fires. A stop
#'     that is not certified as short does not have its standard errors
#'     analyzed: they are those of the stop, which its warning says.
#'   \item "edge" with any level that is not certified: the condition of
#'     that level names the edge parameters and gives their text after a
#'     sentence that says they do not certify the fit, and the edge
#'     condition does not fire, since it would read as a certificate. An
#'     edge reason with a class of its own loses that class there;
#'     `fit$cert$reasons` keeps it.
#' }
#' Under `frmtmb_control(check_se = "stop")` a verdict of the
#' standard-error check is an error that keeps its class. Under
#' `check_se = "ignore"` the flat-direction test, which reads the outer
#' Hessian, does not run either.
#'
#' @section Scope:
#' "Certified" means a different thing for each class of model, its tier.
#' `fit$cert$scope` names the tier, what "certified" means for it, and the
#' checks that ran.
#' \describe{
#'   \item{T1, "global"}{A model with one maximum by a theorem: a
#'     generalized linear model of a family and link the theorem covers
#'     (gaussian with the identity link, poisson with the log link, the
#'     binomial and bernoulli families with the logit, probit and cloglog
#'     links, the ordinal families, and a few more), without random
#'     effects, smooths, a distributional submodel or a censored or
#'     truncated response (the theorem is about each row's density, not
#'     the probability of a window), and with no prior or
#'     only log-concave ones (normal, exponential, logistic, uniform, a
#'     bound, gamma and beta with shapes of at least 1; not student_t or
#'     cauchy). The local checks passed, and the maximum is the global
#'     one.}
#'   \item{T2, "local"}{Every other model of a family with one maximum per
#'     data set in practice: random intercepts, smooths, distributional
#'     submodels, autocorrelation, a censored or truncated response. The
#'     local checks passed: the optimizer's
#'     code, the gradient, a Newton step from the stop, the standard-error
#'     check and the flat-direction test. A local check does not search for
#'     another maximum. `frmtmb_control(starts = )` with a positive number
#'     runs the start check on T1 and T2 too, and "certified" on T2 then
#'     means "searched".}
#'   \item{T3, "searched"}{A model that can have several maxima: a
#'     nonlinear body, a `gp()` term, a `mo()` term or a random slope, or a
#'     family whose likelihood has several maxima (`asym_laplace()`,
#'     `skew_normal()`, `student()`, the zero-inflated families, the
#'     extreme-value families, `shifted_lognormal()`, `von_mises()`,
#'     `quantile_elf()`). On T3, "certified" means "searched": the local
#'     checks passed, and no start of the start check's 16 around the
#'     default start ended higher than the point reported (by more than
#'     1e-3 in log-likelihood). Where a start ended
#'     higher, the fit is the one from that end, with its own checks, and
#'     a message of class `frmtmb_cert_moved` says so. It does not say that
#'     the point is the global maximum: a higher maximum that no start
#'     reaches is not found. `frmtmb_control(starts = 0)` turns the start
#'     check off, and the tier's "certified" is then "local".}
#'   \item{U, "local"}{A family that states no tier: the families of
#'     frmtmb.eam, frmtmb.learn, frmtmb.coupling and frmtmb.latent,
#'     `custom_family()` without `tier =`, `mixture()`, and an ODE body: as
#'     T2. The start check does not run on it, whatever `starts` says.}
#'   \item{NC, "none"}{An `importance =` fit, whose objective is a Monte
#'     Carlo estimate: no gradient criterion applies.}
#' }
#'
#' @section The object:
#' `fit$cert` is a list of class `frmtmb_certificate`:
#' \describe{
#'   \item{`level`}{"certified", "edge", "short", "undetermined" or "se".
#'     Where several levels fire, the first of "short", "undetermined",
#'     "se", "edge".}
#'   \item{`reasons`}{A list with one element per reason, named by the
#'     reason. Each element has the `level` of the reason, the parameters
#'     it names (`pars`) and the text it was said with (`text`).}
#'   \item{`scope`}{The tier, what "certified" means for it (`means`) and
#'     the checks that ran (`checks`).}
#'   \item{`evidence`}{The number of every check: the optimizer's code and
#'     message, the largest gradient and the projected one, the gain of a
#'     Newton step from the stop, the state of the standard-error check and
#'     the parameters it lost with their reasons, the result of the
#'     flat-direction test, or the error that stopped it (`error`), and,
#'     where the start check ran, `starts`: the number of starts (`k`),
#'     whether an end was higher (`moved`) and by how much (`gain`, the
#'     gain the refit reached where it is kept), how
#'     many of the fit and the ends reached the highest point (`reach`)
#'     and whether that is at least two (`agree`), whether the fit's own
#'     value could be read, so that the ends could be compared with it
#'     (`comparable`), the coordinates the
#'     values were read in (`tape`, "user" or "centered"; "anchored" for
#'     a quadrature fit, read with the rule anchored at each point), the
#'     ends outside the admissible region (`rejected`) and the runs that
#'     stopped with an error (`failed`), what became of the fit from a
#'     higher end (`refit`: "none", "kept", "failed", "lost" where it did
#'     not end above the first fit, "unreached" where the reading was
#'     anchored and its fit did not reach it, so the gain is not
#'     evidence, "refused" where it ended in a nonlinear body's gap whose
#'     fit frm() refuses, or "irregular" where it ended above the first
#'     fit but its own checks do not place it at a maximum and the first
#'     fit passes them), the objective (minus the log-likelihood, in
#'     `tape`'s coordinates) at the fit's point (`value`) and at each end
#'     kept (`values`), the seconds of the runs, of reading their ends and
#'     of that fit (`seconds`), and per start the evaluations it took, the
#'     first at which it came within 1e-3 of the fit's value, its
#'     convergence code,
#'     its seconds, its end's value in `tape`'s coordinates (NA where the
#'     run failed) and whether that end is admissible (`runs`, a matrix,
#'     one row per start in start order).}
#' }
#' A standard-error check that waits for the first standard-error use (see
#' `check_se` in [frmtmb_control()]) has state "deferred" in `fit$cert`; its
#' verdict is said when it runs, and [diagnose()] reads it then.
#'
#' @name frmtmb-certificate
#' @aliases frmtmb_cert frmtmb_cert_edge frmtmb_cert_short
#' @aliases frmtmb_cert_undetermined frmtmb_cert_se frmtmb_cert_moved
#' @seealso [diagnose()], [frmtmb-conditions], [frmtmb_control()]
#' @examples
#' set.seed(1)
#' d <- data.frame(x = rnorm(50))
#' d$y <- rnorm(50, 1 + d$x)
#' fit <- frm(y ~ x, data = d)
#' fit$cert$level
#' fit$cert$scope
NULL

#' The levels in the order of their precedence, then the news level.
#'
#' @noRd
cert_level_order <- c("short", "undetermined", "se", "edge")

#' The words each level is said in, one line.
#'
#' @noRd
cert_level_label <- c(certified = "Certified", edge = "Certified, edge",
                      short = "Not certified: short",
                      undetermined = "Not certified: undetermined",
                      se = "Not certified: SE")

#' The class vector a certificate condition of `level` carries in front
#' of the frmtmb classes; `subclass` names one of the seven edge reasons
#' that keep a class of their own. Also the `class =` of an error raised
#' through frm_stop() outside cert_signal().
#'
#' @noRd
cert_class <- function(level, subclass = NULL) {
  c(if (length(subclass)) paste0("frmtmb_", subclass),
    paste0("frmtmb_cert_", level), "frmtmb_cert")
}

#' Every reason a verdict of the certificate can have: its level, whether
#' it is said as a warning or a message, and the class of its own that an
#' edge reason keeps in front of `frmtmb_cert_edge` (`""` for none). A
#' reason keeps the condition type its check had before the certificate,
#' except that every "short" reason is a warning.
#'
#' @noRd
cert_reasons <- local({
  r <- function(reason, level, kind, sub = "") {
    list(reason = reason, level = level, kind = kind, subclass = sub)
  }
  rows <- list(
    r("separation", "edge", "warning"),
    r("boundary", "edge", "message"),
    r("limit", "edge", "message"),
    r("gp_basis", "edge", "message"),
    r("gp_white", "edge", "message"),
    r("frechet_nu_edge", "edge", "warning", "frechet_nu_edge"),
    r("frechet_nu_near_edge", "edge", "message", "frechet_nu_near_edge"),
    r("gev_xi_edge", "edge", "warning", "gev_xi_edge"),
    r("gev_xi_near_edge", "edge", "message", "gev_xi_near_edge"),
    r("gev_xi_nonregular", "edge", "message", "gev_xi_nonregular"),
    r("latres_dispersion", "edge", "warning", "latres_dispersion"),
    r("ald_no_se", "edge", "warning", "ald_no_se"),
    # a scalar group term whose factor has one level: its variance is at 0
    r("nlev_1", "edge", "warning"),
    # a coefficient run off toward the end of its range, where the
    # likelihood has no maximum: its standard error is NaN and the others
    # are those of the model at that limit, as under separation. The
    # standard-error check's limit on a mean coefficient (a poisson level
    # of zeros), a cutpoint of ordbeta() whose end has no rows, and a
    # thres() threshold that bounds only categories no row takes
    # (ordbeta_no_max and thres_unplaced below)
    r("runoff", "edge", "warning"),
    r("autoscale_starts", "moved", "message"),
    r("mixture_step_start", "moved", "message"),
    r("mixture_swap", "moved", "message"),
    r("nl_multistart", "moved", "message"),
    r("nl_pole_start", "moved", "message"),
    r("nl_restart", "moved", "message"),
    r("prior_multistart", "moved", "message"),
    # the start check (R/cert-starts.R): a higher end refitted and
    # reported, its refit failed or fell back, the starts disagree (or the
    # refit is not a regular maximum)
    r("starts_moved", "moved", "message"),
    r("starts_refit", "short", "warning"),
    r("starts_disagree", "short", "warning"),
    # the fit's own value could not be read, so no end could be compared
    r("starts_unread", "undetermined", "warning"),
    r("ord_unplaced", "se", "warning"),
    # a degenerate component of an ordinal mixture that no threshold's
    # standard error names (a step function, a threshold run off, a tie,
    # a closed category): its estimates run off, and the standard errors
    # its warning explains mean nothing. Not an edge, though a threshold
    # can run off: the other parameters are not those of a limit model
    # (the component's warning explains them too), and which of this and
    # ord_unplaced a fit gets moves with rounding, so the two share a level
    r("ord_degenerate", "se", "warning"),
    # a family's fit-end verdict that its likelihood does not place the
    # named parameters (a threshold no row bounds, an end with no rows,
    # a scale the thresholds absorb, mixture components the data do not
    # tell apart): it holds their directions from the flat-direction
    # test, so without a record of its own the fit read "certified". A
    # cutpoint run off has no standard error, so it is an edge
    r("ordbeta_no_max", "edge", "warning"),
    r("zoi_coi", "edge", "warning"),
    r("xbeta_no_max", "edge", "warning"),
    # a kappa the interior shape places weakly, not at the end of its range
    r("xbeta_kappa", "se", "warning"),
    r("ord_disc_intercept", "se", "warning"),
    r("ord_mix_unidentified", "se", "warning"),
    r("ord_mix_hurdle", "se", "warning"),
    r("ord_mix_order_mu", "se", "warning"),
    r("thres_unplaced", "edge", "warning"),
    # an observation-level random effect beside a free residual sd: only
    # the sum of the two variances is in the likelihood
    r("olre", "se", "warning"),
    r("joint_lossy", "se", "warning"),
    r("lost_se", "se", "warning"),
    r("se_failed", "se", "warning"),
    r("hessian_not_pd", "se", "warning"),
    r("code", "short", "warning"),
    r("gradient", "short", "warning"),
    r("gradient_nonfinite", "short", "warning"),
    r("importance_rounds", "short", "warning"),
    r("nl_multistart_unsettled", "short", "warning"),
    r("ald_local", "short", "warning"),
    r("laplace_sawtooth", "short", "warning"),
    r("gp_basis_short", "short", "warning"),
    r("gp_white_short", "short", "warning"),
    # the quadrature rule's own verdicts that the estimate is not the
    # maximum of the integral, which keep the classes they had
    r("quad_unsettled", "short", "warning", "quad_unsettled"),
    r("quad_unanchored", "short", "warning", "quad_unanchored"),
    r("quad_runoff", "short", "warning", "quad_runoff"),
    # a skew-normal quadrature fit below its half-normal limit
    # (skew_limit_check())
    r("skew_limit", "short", "warning"),
    # a MAP fit at a local mode of a posterior that has no maximum
    r("prior_unbounded_local", "short", "warning", "prior_unbounded_local"),
    # a MAP fit moved to an infinite-density end where the posterior was
    # not shown to be unbounded: the best point found, not a maximum
    r("open_end_stop", "short", "warning"),
    # a family's fit-end verdict that its objective at the estimate is a
    # floor, not its density (royston_parmar() in frmtmb.survival)
    r("rp_floored", "short", "warning"),
    # an approximate gp() under its basis's spacing that is not short of
    # its maximum (a prior on lscale holds it): the data determine sdgp^2
    # times the product of the length scales, not each one
    r("gp_basis_undetermined", "undetermined", "warning"),
    r("nl_local", "short", "warning"),
    r("nl_pole", "short", "warning"),
    r("nl_pole_carried", "short", "warning"),
    r("nl_pole_refused", "short", "warning"),
    r("nl_pole_wall", "short", "warning"),
    r("nl_saddle", "short", "warning"),
    r("nl_limit", "undetermined", "warning"),
    r("nl_flat", "undetermined", "warning"),
    # separation that only a proper prior holds: the objective has a
    # maximum there, but the likelihood is flat to rounding at it
    r("separation_held", "undetermined", "warning"),
    # a standard error the standard-error check lost because the
    # curvature along its direction is flat (se_report())
    r("lost_flat", "undetermined", "warning"),
    r("flat", "undetermined", "warning"))
  names(rows) <- vapply(rows, `[[`, "", "reason")
  rows
})

#' Raise one verdict of the certificate. `reason` names the check (one of
#' `cert_reasons`, which gives its level, condition type and class; it is
#' also what the code that tells verdicts apart reads, through
#' cert_reason()), `pars` the parameters the verdict is about, and `kind`
#' "error" for a verdict that `check_se = "stop"` makes an error.
#' `held` names outer parameters (`theta_k`) the verdict explains beside
#' `pars`, which the flat-direction test then does not read: a gp()
#' verdict prints its term's label, which two blocks on different
#' responses, dpars or nlpars can share, and holds its own blocks.
#'
#' Inside frm() the condition is taken by cert_collect() and said again at
#' the end of the fit; outside, it reaches the caller as it is.
#'
#' @noRd
cert_signal <- function(text, reason, pars = character(0), kind = NULL,
                        held = character(0)) {
  def <- cert_reasons[[reason]]
  if (is.null(def)) {
    frm_stop("internal error: no certificate reason \"", reason, "\"",
             call. = FALSE)
  }
  level <- def$level
  kind <- kind %||% def$kind
  subclass <- if (nzchar(def$subclass)) def$subclass
  rec <- list(level = level, reason = reason,
              pars = as.character(pars %||% character(0)),
              text = text, kind = kind, subclass = subclass)
  if (length(held)) rec$held <- as.character(held)
  # an error is not taken by cert_collect(): it ends the fit
  cert_raise(cert_condition(list(rec), level, kind,
                            pending = !identical(kind, "error")),
             kind, cert_class(level, subclass))
}

#' cert_signal() with its text pasted from `...`, as frm_warning() pastes
#' it: a raise site that was `frm_warning(..., class = )` changes its name
#' and its class argument and nothing else.
#'
#' @noRd
cert_say <- function(..., cert, pars = character(0), kind = NULL) {
  cert_signal(.makeMessage(...), cert, pars = pars, kind = kind)
}

#' The class vector of an error of `reason` raised outside cert_signal()
#' (a post-fit refusal of the same verdict).
#'
#' @noRd
cert_reason_class <- function(reason) {
  def <- cert_reasons[[reason]]
  cert_class(def$level, if (nzchar(def$subclass)) def$subclass)
}

#' Signal `cnd` as a `kind` with the classes `cls` in front of frmtmb's
#' own, so that a subclass comes first and `frmtmb_cert` before
#' `frmtmb_warning`.
#'
#' @noRd
cert_raise <- function(cnd, kind, cls) {
  switch(kind,
         error = frm_stop(cnd, class = cls),
         message = frm_message(cnd, class = cls),
         frm_warning(cnd, class = cls))
}

#' A condition of one level over the reasons in `recs` (each a record of
#' cert_signal()), with `note` added to its text. `pending` marks a
#' condition cert_collect() takes.
#'
#' @noRd
cert_condition <- function(recs, level, kind, pending = FALSE,
                           note = NULL) {
  # a folded edge reason's text follows the note (cert_emit())
  lv <- vapply(recs, `[[`, "", "level")
  own <- if (is.null(note)) rep(TRUE, length(recs)) else lv != "edge"
  text <- unique(vapply(recs[own], `[[`, "", "text"))
  more <- unique(vapply(recs[!own], `[[`, "", "text"))
  msg <- paste(c(text, note, more), collapse = "\n")
  if (identical(kind, "message")) msg <- paste0(msg, "\n")
  structure(
    class = c(kind, "condition"),
    list(message = msg, call = NULL,
         cert = list(level = level, reasons = recs, pending = pending)))
}

#' The reasons a condition carries (character), or `character(0)` for a
#' condition that is not the certificate's.
#'
#' @noRd
cert_reason <- function(cnd) {
  if (!inherits(cnd, "frmtmb_cert") || !is.list(cnd$cert)) {
    return(character(0))
  }
  vapply(cnd$cert$reasons, `[[`, "", "reason")
}

#' Does the condition carry one of `reasons`?
#'
#' @noRd
cert_has_reason <- function(cnd, reasons) {
  any(cert_reason(cnd) %in% reasons)
}

#' Evaluate `expr`, taking each pending certificate condition it raises
#' (cert_signal()) into a list in place of letting it through. Every other
#' condition passes as before. On an error, what was taken is said before
#' the error goes on, as it was raised: a `check_se = "stop"` error keeps
#' the warnings of the fit before it.
#'
#' Returns `list(value, records)`.
#'
#' @noRd
cert_collect <- function(expr) {
  got <- new.env(parent = emptyenv())
  got$recs <- list()
  # what is taken so far is readable while `expr` runs (cert_named_live()).
  # The exit is set before the push and drops this entry by identity, so
  # an interrupt at any point leaves no stale entry and pops no other
  on.exit(cert_live$stack <- Filter(function(g) !identical(g, got),
                                    cert_live$stack), add = TRUE)
  cert_live$stack <- c(list(got), cert_live$stack)
  take <- function(cnd) {
    if (!isTRUE(cnd$cert$pending)) return(invisible(NULL))
    got$recs <- c(got$recs, cnd$cert$reasons)
    restart <- if (inherits(cnd, "warning")) "muffleWarning" else
      if (inherits(cnd, "message")) "muffleMessage"
    if (!is.null(restart)) invokeRestart(restart)
  }
  value <- withCallingHandlers(
    expr,
    frmtmb_cert = take,
    error = function(e) {
      recs <- got$recs
      got$recs <- list()
      cert_emit(recs)
    })
  list(value = value, records = got$recs)
}

#' The collectors cert_collect() is running, innermost first.
#'
#' @noRd
cert_live <- new.env(parent = emptyenv())
cert_live$stack <- list()

#' The parameters (and held parameters) that the verdicts taken so far by
#' the innermost running collector name, other than a short or moved
#' verdict's, which is about the point and not a direction, and other
#' than `except`'s. Read by a check that raises after them
#' (se_report()). Only the innermost: a fit run inside another
#' collector (a bootstrap refit, a caller's) has its own verdicts, and
#' an outer verdict on parameters of the same names is about another
#' fit.
#'
#' @noRd
cert_named_live <- function(except = character(0)) {
  if (!length(cert_live$stack)) return(NULL)
  unlist(lapply(cert_live$stack[[1L]]$recs, function(r) {
    if (!r$level %in% c("short", "moved") && !r$reason %in% except) {
      c(r$pars, r$held)
    }
  }))
}

#' Say the verdicts in `recs` once each, one condition per level, kind and
#' subclass, with the precedence of the levels (see `?frmtmb-certificate`):
#' an edge reason beside a level that is not certified is named by that
#' level's first condition and not said on its own.
#'
#' @noRd
cert_emit <- function(recs) {
  if (!length(recs)) return(invisible(NULL))
  lv <- vapply(recs, `[[`, "", "level")
  open <- lv %in% c("short", "undetermined", "se")
  fold <- any(open) && any(lv == "edge")
  edge <- if (fold) recs[lv == "edge"]
  note <- if (fold) cert_edge_note(edge)
  if (fold) {
    recs <- recs[lv != "edge"]
    lv <- lv[lv != "edge"]
  }
  kind <- vapply(recs, `[[`, "", "kind")
  sub <- vapply(recs, function(r) r$subclass %||% "", "")
  key <- paste(lv, kind, sub, sep = "\r")
  rank <- match(lv, c("moved", cert_level_order))
  noted <- FALSE
  for (k in unique(key[order(rank, seq_along(key))])) {
    i <- which(key == k)
    level <- lv[i[1L]]
    add <- if (!noted && level %in% c("short", "undetermined", "se")) note
    if (!is.null(add)) noted <- TRUE
    s <- sub[i[1L]]
    # the edge reasons it stands in for are among its reasons
    cnd <- cert_condition(c(recs[i], if (!is.null(add)) edge), level,
                          kind[i[1L]], note = add)
    cert_raise(cnd, kind[i[1L]], cert_class(level, if (nzchar(s)) s))
  }
  invisible(NULL)
}

#' The sentence a condition that is not certified adds for the edge
#' verdicts it stands in for; their own texts follow it.
#'
#' @noRd
cert_edge_note <- function(recs) {
  pars <- unique(unlist(lapply(recs, `[[`, "pars")))
  many <- length(recs) > 1L
  paste0("The fit is not certified, so ", if (many) "these" else "this",
         " edge ", if (many) "verdicts do" else "verdict does",
         " not certify it",
         if (length(pars)) {
           paste0(" (at an edge of ", if (length(pars) > 1L) "their" else
                    "its", " range: ", paste(pars, collapse = ", "), ")")
         }, ":")
}

#' The level of a set of reasons: the first of `cert_level_order` that one
#' of them has, else "certified".
#'
#' @noRd
cert_level_of <- function(recs) {
  lv <- vapply(recs, `[[`, "", "level")
  hit <- cert_level_order[cert_level_order %in% lv]
  if (length(hit)) hit[1L] else "certified"
}

#' The certificate of a fit frm() made, from the verdicts its fit raised
#' (`recs`, cert_collect()). Runs the flat-direction test
#' (cert_flat_check()) on a fit with outer parameters, and adds its verdict
#' to the records. Returns `list(cert, records)`.
#'
#' @noRd
cert_build <- function(fit, recs) {
  # a direction another verdict names has that verdict: an edge, a lost
  # standard error, a separation, an alias the fit end proved. A short
  # stop's verdict is about the point, not the direction, so the flat
  # test still reads its parameters
  # (kept on the fit, where cert_flat_explained() reads them)
  if (is.environment(fit$cache)) {
    fit$cache$cert_named <- unlist(lapply(recs, function(r) {
      if (!r$level %in% c("short", "moved")) c(r$pars, r$held)
    }))
  }
  # check_se = "ignore" skips this reading of the Hessian as it skips the
  # standard-error check's
  flat <- if (length(fit$opt$par) &&
                !identical(fit$control$check_se, "ignore")) {
    # a test that fails leaves "flat" out of the scope; the evidence
    # keeps why, so that diagnose() does not read it as not asked for
    tryCatch(cert_flat_check(fit), error = function(e) {
      list(run = FALSE, flat = FALSE, error = conditionMessage(e))
    })
  }
  recs <- c(recs, cert_se_first_report(fit, flat))
  if (isTRUE(flat$flat)) {
    cert_flat_lose(fit, attr(flat$pars, "outer") %||%
                     intersect(flat$pars, outer_par_names(fit)),
                   attr(flat$pars, "null"), attr(flat$pars, "hess"))
    recs <- c(recs, list(list(
      level = "undetermined", reason = "flat",
      pars = as.character(flat$pars %||% character(0)),
      text = cert_flat_text(flat), kind = "warning", subclass = NULL)))
  }
  # in the names the summary prints (sd_g__Intercept, not theta_1)
  recs <- lapply(recs, function(r) {
    r$pars <- cert_par_display(fit, r$pars)
    r
  })
  reasons <- lapply(recs, function(r) r[c("level", "pars", "text")])
  names(reasons) <- vapply(recs, `[[`, "", "reason")
  tier <- tryCatch(cert_tier(fit), error = function(e) NA_character_)
  ev <- cert_evidence(fit, flat)
  cert <- structure(
    list(level = cert_level_of(recs), reasons = reasons,
         scope = cert_scope(tier, ev), evidence = ev),
    class = "frmtmb_certificate")
  list(cert = cert, records = recs)
}

#' The records of the standard-error check's report on a fit where the
#' flat-direction test ran that check's analysis first (`flat$se_first`):
#' what the analysis names explained the reading, so the certificate at
#' the fit says it, as on a fit whose check does not wait. Left to the
#' first use, a fit read "edge" or "certified" at frm() and "SE"
#' after (two gp() fields that trade exactly, waiting).
#'
#' @noRd
cert_se_first_report <- function(fit, flat) {
  cache <- fit$cache
  if (!isTRUE(flat$se_first) || !is.environment(cache) ||
        is.null(cache$se_deferred) || is.null(cache$se_fit_an)) {
    return(list())
  }
  act <- cache$se_deferred
  cache$se_deferred <- NULL
  cert_collect(se_report(fit, cache$se_fit_an$lost, act))$records
}

#' Outer parameter names in the names brms and the summary give them;
#' a name that is not an outer parameter's stays.
#'
#' @noRd
cert_par_display <- function(fit, nms) {
  if (!length(nms)) return(character(0))
  ai <- tryCatch(par_alias_index(fit), error = function(e) integer(0))
  om <- tryCatch(outer_par_map(fit), error = function(e) NULL)
  if (!length(ai) || is.null(om)) return(nms)
  pos <- match(nms, om$names)
  for (i in seq_along(nms)) {
    a <- names(ai)[ai == pos[i]]
    if (length(a) && !is.na(pos[i])) nms[i] <- a[1L]
  }
  unique(nms)
}

#' The text of the flat-direction verdict.
#'
#' @noRd
cert_flat_text <- function(flat) {
  pars <- flat$pars %||% character(0)
  paste0("At the reported point the data do not determine a combination ",
         "of ",
         if (length(pars)) paste(pars, collapse = ", ") else
           "the parameters",
         ": the smallest eigenvalue of the Hessian at unit diagonal over ",
         "its largest is ", format(signif(flat$ratio, 3)), ", within 1e-6 ",
         "of 0, so the estimates are one point of many and their standard ",
         "errors are not finite")
}

#' The tier of a fit's model, for its certificate's scope and the gate of
#' the start check: "T1", "T2", "T3", "U" or "NC" (see
#' `?frmtmb-certificate`). A family's tier is the one its registry
#' declares (cert_family_tier()), a block's the one its covariance
#' structure declares (cert_block_tier()); the structures no registry
#' declares (a nonlinear body, a random slope, a mo() term, a censored or
#' truncated response) are read from the model. `fit` is a fit or any
#' list with its `spec`, `frame`, `prior`, `REML`, `control` and
#' `importance`, so that frm() reads the tier before it fits.
#'
#' @noRd
cert_tier <- function(fit) {
  if (!is.null(fit$importance)) return("NC")
  frame <- fit$frame
  fams <- lapply(fit$spec$responses, function(r) r$family)
  ftier <- vapply(fams, cert_family_tier, "")
  lps <- frame[["linpreds"]] %||% list()
  bodies <- Filter(Negate(is.null), lapply(lps, `[[`, "nl_body"))
  blocks <- frame[["re_blocks"]] %||% list()
  btier <- vapply(blocks, cert_block_tier, "")
  # a structure that states "U" claims nothing, as a family that does
  if (any(ftier == "U") || any(btier == "U") ||
        any(vapply(bodies, cert_body_extension, NA))) {
    return("U")
  }
  slope <- any(vapply(blocks, function(bk) {
    !is.null(bk[["levels"]]) && any(bk[["cnms"]] != "(Intercept)")
  }, NA))
  # each sign of a mo() term's scale has its own maximum
  mo <- any(vapply(lps, function(lp) length(lp[["mo"]]) > 0L, NA))
  if (any(ftier == "T3") || any(btier == "T3") || length(bodies) ||
        slope || mo) {
    return("T3")
  }
  # the theorem is about the density of each row; a censored or truncated
  # row is a probability of a window, whose log is concave for some
  # families and not shown for the others
  cdf <- any(vapply(frame[["aterm_values"]] %||% list(), function(av) {
    !is.null(av[["cens"]]) || !is.null(av[["trunc_lb"]]) ||
      !is.null(av[["trunc_ub"]])
  }, NA))
  # a categorical or multinomial family's linear predictors (muB, muC)
  # are its primary dpars, not a distributional submodel
  prim <- unique(c("mu", unlist(lapply(fams, `[[`, "primary_dpars"))))
  sub <- any(vapply(lps, function(lp) {
    !isTRUE(lp[["dpar"]] %in% prim) && is.null(lp[["constant"]]) &&
      NCOL(lp[["X"]]) > 1L
  }, NA))
  other <- length(blocks) || isTRUE(fit$REML) ||
    isTRUE(fit$control$profile) || length(frame[["autocor"]]) ||
    length(frame[["me"]]$terms) || length(frame[["mi_map"]]) ||
    any(vapply(lps, function(lp) length(lp[["smooths"]]) > 0L, NA)) ||
    sub || cdf
  if (all(ftier == "T1") && !other && cert_prior_concave(fit$prior)) {
    "T1"
  } else {
    "T2"
  }
}

#' Whether every density of a prior is log-concave in its parameter, so
#' that a concave log-likelihood stays concave under it (TRUE with no
#' prior). Log-concave: a bound alone or "" (flat), a density of kind
#' "flat" (frmtmb.sample's spelling of brms's (flat)), normal,
#' exponential, logistic, uniform; gamma and beta with every shape at least
#' 1, a Dirichlet with every alpha at least 1, lkj with eta at least 1.
#' Not: student_t and cauchy (heavy tails), inv_gamma, lognormal, gamma
#' and beta with a shape below 1, and a density this does not know. A
#' "vec" prior (one density per ordinal threshold, NULL where a
#' threshold has none) is log-concave when each of its densities is.
#'
#' @noRd
cert_prior_concave <- function(prior) {
  if (is.null(prior) || !length(prior)) return(TRUE)
  concave <- function(d) {
    switch(d[["kind"]] %||% "",
           flat = , normal = , exponential = , logistic = , uniform = TRUE,
           gamma = isTRUE(d[["shape"]] >= 1),
           beta = isTRUE(d[["shape1"]] >= 1 && d[["shape2"]] >= 1),
           dirichlet = isTRUE(all(d[["alpha"]] >= 1)),
           lkj = isTRUE(d[["eta"]] >= 1),
           vec = all(vapply(Filter(Negate(is.null), d[["dists"]] %||% list()),
                            concave, NA)),
           FALSE)
  }
  rows <- unclass(prior)
  all(vapply(rows, function(r) {
    p <- if (is.list(r) && !inherits(r, "frmtmb_prior")) r[["prior"]] else r
    d <- tryCatch(parse_prior_dist(p %||% ""), error = function(e) FALSE)
    if (is.null(d)) return(TRUE)
    if (isFALSE(d)) return(FALSE)
    concave(d)
  }, NA))
}

#' A nonlinear body that calls a function of an extension (an ODE solve of
#' frmtmb.ode): tier U.
#'
#' @noRd
cert_body_extension <- function(body) {
  fn <- all.names(body)
  for (ns in grep("^frmtmb[.]", loadedNamespaces(), value = TRUE)) {
    if (any(fn %in% getNamespaceExports(ns))) return(TRUE)
  }
  FALSE
}

#' The tier of one family at its link: the tier its constructor declared
#' (`frmtmb_family(tier =)`), else, for a core family, the core table
#' (`family_tiers`, and "T1" at the links of `family_t1_links`), else "U":
#' a family that states nothing (`custom_family()`, an extension family
#' without a declaration) gets no statement.
#'
#' @noRd
cert_family_tier <- function(fam) {
  if (is.null(fam)) return("T2")
  own <- fam[["tier", exact = TRUE]]
  if (!is.null(own)) return(own)
  pkg <- attr(fam, "frmtmb_package", exact = TRUE)
  nm <- fam[["family"]] %||% ""
  if (!identical(pkg, "frmtmb") || identical(nm, "custom")) return("U")
  # a mixture() is named for its components ("mixture(cumulative,
  # cumulative)"); its degenerate limits (a component's collapse) are
  # what the start check would rank highest
  if (!is.null(fam[["mix"]]) || startsWith(nm, "mixture(")) return("U")
  if (!is.na(family_tiers[nm])) return(family_tiers[[nm]])
  link <- family_mu_link_name(fam)
  if (isTRUE(link %in% family_t1_links[[nm]])) "T1" else "T2"
}

#' The tier of one random-effect block: the tier its covariance structure
#' declares (`frmtmb_register_covstruct(tier =)`), else "T2". A gp() or
#' hsgp() field's length scales can have several maxima, so the core
#' declares those "T3".
#'
#' @noRd
cert_block_tier <- function(bk) {
  cs <- bk[["covstruct"]]
  if (is.null(cs)) return("T2")
  e <- frmtmb_covstruct_registry$reg[[cs]]
  e[["tier"]] %||% "T2"
}

#' What "certified" means on a fit of `tier`, and the checks that ran.
#'
#' @noRd
cert_scope <- function(tier, ev) {
  means <- switch(tier %||% "", T1 = "global", NC = "none", "local")
  # the start check ran: "certified" says no higher point was found from
  # its starts, not that the point is the global maximum
  starts <- !is.null(ev$starts)
  if (starts && identical(means, "local")) means <- "searched"
  newton <- is.finite(ev$newton_gain) || is.finite(ev$grad_headroom)
  checks <- c(if (!identical(tier, "NC")) c("code", "gradient"),
              if (newton) "newton",
              if (ev$se %in% c("checked", "deferred")) "se",
              # attempted on this fit (a source named), whatever it read:
              # a reading that could not be trusted (run FALSE) and one of
              # an indefinite Hessian give no verdict alike, and a few ulps
              # can move a fit from one to the other, so the scope and the
              # summary line read the same for both; the evidence keeps the
              # difference
              if (!is.na(ev$flat$source %||% NA_character_)) "flat",
              if (starts) "starts")
  list(tier = tier, means = means, checks = checks)
}

#' The state of the fit's standard-error check: "checked", "deferred",
#' "not run at a stop short of the maximum", "ignored" or "none".
#'
#' @noRd
cert_se_state <- function(fit) {
  cache <- fit$cache
  if (!is.environment(cache)) return("none")
  if (identical(fit$control$check_se, "ignore")) return("ignored")
  if (identical(cache$se_explained, "convergence")) {
    return("not run at a stop short of the maximum")
  }
  if (!is.null(cache$se_deferred)) return("deferred")
  if (!length(fit$opt$par)) return("none")
  "checked"
}

#' Every number the certificate's checks read, from what the fit's checks
#' left in its cache.
#'
#' @noRd
cert_evidence <- function(fit, flat) {
  cache <- if (is.environment(fit$cache)) fit$cache else new.env()
  gv <- cache$grad_verdict
  an <- cache$se_fit_an
  lost <- if (!is.null(cache$sdr)) cache$sdr$se_lost else {
    se_runoff_labels(an$lost, cache)
  }
  if (length(lost)) names(lost) <- cert_par_display(fit, names(lost))
  list(
    code = fit$opt$convergence %||% NA_integer_,
    message = fit$opt$message %||% NA_character_,
    max_grad = gv$gmax %||% as.numeric(cache$conv_grad %||% NA_real_),
    proj_grad = gv$proj %||% NA_real_,
    grad_tol = fit$control$grad_tol %||% NA_real_,
    grad_headroom = gv$headroom %||% NA_real_,
    newton_gain = as.numeric(cache$conv_room %||% NA_real_),
    at_max = isTRUE(cache$conv_at_max),
    se = cert_se_state(fit),
    se_lost = lost %||% character(0),
    pdHess = if (!is.null(cache$sdr)) cache$sdr$pdHess else NA,
    flat = flat %||% list(run = FALSE),
    starts = cache$cert_starts)
}

#' The certificate of a fit, with what a standard-error check that waited
#' for the first standard-error use said since (se_deferred_report()).
#' `NULL` for an object frm() did not make (an internal refit).
#'
#' @noRd
fit_cert <- function(fit) {
  cert <- fit$cert
  if (is.null(cert)) return(NULL)
  late <- if (is.environment(fit$cache)) fit$cache$cert_late
  if (length(late)) {
    add <- lapply(late, function(r) {
      r$pars <- cert_par_display(fit, r$pars)
      r[c("level", "pars", "text")]
    })
    names(add) <- vapply(late, `[[`, "", "reason")
    cert$reasons <- c(cert$reasons, add)
    cert$level <- cert_level_of(c(
      lapply(cert$reasons, function(r) list(level = r$level))))
    cert$evidence$se <- "checked"
    lost <- tryCatch(sdr_of(fit)$se_lost, error = function(e) character(0))
    if (length(lost)) names(lost) <- cert_par_display(fit, names(lost))
    cert$evidence$se_lost <- lost
  }
  cert
}

#' The one line of print() and summary(): the level and, in parentheses,
#' the reasons or the scope.
#'
#' @noRd
cert_line <- function(cert) {
  if (is.null(cert)) return(NULL)
  lab <- cert_level_label[[cert$level]]
  rs <- cert$reasons
  lv <- vapply(rs, `[[`, "", "level")
  why <- if (identical(cert$level, "certified")) {
    if (identical(cert$scope$means, "none")) {
      "none: no convergence criterion applies"
    } else {
      paste0(cert$scope$means, ": ",
             paste(cert$scope$checks, collapse = ", "))
    }
  } else if (identical(cert$level, "edge")) {
    p <- unique(unlist(lapply(rs[lv == "edge"], `[[`, "pars")))
    if (length(p)) paste0("at an edge: ", paste(p, collapse = ", ")) else
      paste(unique(names(rs)[lv == "edge"]), collapse = ", ")
  } else {
    paste(unique(names(rs)[lv == cert$level]), collapse = ", ")
  }
  paste0(lab, " (", why, ")")
}

#' @export
print.frmtmb_certificate <- function(x, ...) {
  frm_check_dots(...)
  cat("Certificate: ", cert_line(x), "\n", sep = "")
  cat("  scope: tier ", x$scope$tier, ", certified means \"",
      x$scope$means, "\"; checks run: ",
      if (length(x$scope$checks)) paste(x$scope$checks, collapse = ", ")
      else "none", "\n", sep = "")
  for (i in seq_along(x$reasons)) {
    r <- x$reasons[[i]]
    cat("  ", names(x$reasons)[i], " (", r$level, ")",
        if (length(r$pars)) paste0(": ", paste(r$pars, collapse = ", ")),
        "\n", sep = "")
  }
  ev <- x$evidence
  num <- function(v) if (length(v) && is.finite(v)) format(v, digits = 3)
    else "NA"
  cat("  evidence: code ", format(ev$code), ", max|grad| ", num(ev$max_grad),
      ", projected ", num(ev$proj_grad), " (grad_tol ", num(ev$grad_tol),
      "), Newton gain ", num(ev$newton_gain), ", standard errors ", ev$se,
      if (length(ev$se_lost)) {
        paste0(" (lost: ", paste(paste0(names(ev$se_lost), " ", ev$se_lost),
                                 collapse = ", "), ")")
      },
      ", flat test ",
      if (!is.null(ev$flat$error)) {
        paste0("failed (", ev$flat$error, ")")
      } else if (!isTRUE(ev$flat$run) && !is.na(ev$flat$source %||% NA)) {
        paste0("not computable here (", ev$flat$source, ", ",
               format(ev$flat$seconds, digits = 2), " s)")
      } else if (isTRUE(ev$flat$run)) {
        paste0("ratio ", format(ev$flat$ratio, digits = 3), " (",
               ev$flat$source, ", ",
               format(ev$flat$seconds, digits = 2), " s)")
      } else "not run", "\n", sep = "")
  st <- ev$starts
  if (!is.null(st)) {
    cat("  start check: ", st$k, " starts, ", st$reach, " of ",
        st$k + 1L - st$failed - st$rejected,
        " points within 1e-3 of the highest (", st$tape, " coordinates)",
        if (isTRUE(st$moved)) {
          paste0("; an end ", format(signif(st$gain, 3)),
                 " higher, its refit ", st$refit)
        },
        if (st$rejected > 0L) {
          paste0("; ", st$rejected, " ends outside the admissible region")
        }, "\n", sep = "")
  }
  invisible(x)
}
