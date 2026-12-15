# The structured-family protocol.
#
# WHY THIS EXISTS. Three families have a likelihood that does not
# factorize over rows, and each one used to reach the core through its
# own named family slot, its own frame slot and its own branch in seven
# core files. A fourth would have added a fourth column to that table.
# One slot (`fam$structure`), one constructor and a fixed set of call
# sites replace it, so a structured family can be written outside this
# package.
#
# `[[ ]]`, NEVER `$`, on a structure, a block or a supports vector. `$`
# falls back to partial matching when no exact name matches, which is
# how `ctx$mix` once silently read `ctx$mix_g`. Every read below is
# bracketed so that renaming a slot breaks loudly instead of quietly.
#
# EVERYTHING A STRUCTURE HOLDS IS EITHER DATA OR A PURE FUNCTION. The
# block a structure builds is saved inside the fit and rebuilt by
# refit(), so it may not capture the model frame; `loglik` runs on the
# AD tape, so it may not branch on a parameter.

#' The capability flags a structure may declare, and their defaults.
#'
#' All `FALSE`: a new structured family starts fully refused and opts
#' in, so a capability nobody thought about fails with a sentence rather
#' than producing a number nobody checked.
#'
#' @noRd
frmtmb_structure_flags <- c(
  reml = FALSE, quadrature = FALSE, profile = FALSE,
  newdata_response = FALSE, se_fit_response = FALSE, re_form = FALSE,
  conditional_effects = FALSE, osa = FALSE, deviance = FALSE,
  multivariate = FALSE, cens_trunc = FALSE, mi = FALSE,
  cluster_robust = FALSE
)

#' Assert that a slot is a function or absent.
#'
#' @noRd
check_structure_fn <- function(f, arg) {
  if (!is.null(f) && !is.function(f)) {
    frm_stop("frmtmb_structure(", arg, " =) must be a function or NULL, not ",
             arg_desc(f), call. = FALSE)
  }
  invisible(f)
}

#' The flag part of a `refusals` name: `"re_form"` and
#' `"re_form.simulate"` both name the `re_form` flag.
#'
#' @noRd
refusal_flag <- function(nm) sub("\\..*$", "", nm)

#' Declare a non-rowwise likelihood to the core
#'
#' A `frmtmb_structure()` is what a family carries when its likelihood
#' does not factorize over the rows of the data: a group-level
#' [mixture()], a hidden Markov chain, a latent class measurement model.
#' It is one object with one contract, so the core needs no branch per
#' family and a structured family can live in another package. Attach it
#' with `frmtmb_family(structure = )`.
#'
#' Every slot defaults to the rowwise behavior, which is what a family
#' that changes the likelihood and nothing else needs: give `loglik` and
#' leave the rest alone.
#'
#' @section Extending frmtmb from another package:
#' This is the seam for a family whose likelihood does not factorize
#' over rows. Attach a structure to a family and the core needs no
#' branch that names the family, which is what lets the family ship
#' somewhere else. The other seams are registries, each filled from a
#' contributing package's `.onLoad()`:
#' [frmtmb_register_frame_check()] for a feature that is NOT a family
#' and still has to refuse a data problem only the assembled frame
#' shows; [frmtmb_register_aterm()] for an addition term of the
#' family's own, so its per-row data keeps the spelling its literature
#' uses instead of `vint()`; and [frmtmb_register_compat()] for the
#' rows [frm_compat()] reports about it. [frmtmb-extension-api] is the
#' read-only accessor set every kind of extension uses to reach a fit.
#' The worked example of the frame-check seam is the `frmtmb.ode`
#' package, whose `frm_ode()` refuses a dynamics input that varies
#' inside a solve group; its registration is three lines of
#' `.onLoad()`.
#'
#' `loglik = NULL` keeps the family's own rowwise `lpdf` and makes the
#' structure a CAPABILITY DECLARATION instead. That is what a family
#' whose likelihood does factorize per row but which still has to refuse
#' things in its own words wants: `lca()` is rowwise per subject and
#' still refuses `REML`, `residuals(type = "osa")` and random effects in
#' its gating predictor, and each of those refusals is a property of the
#' family rather than of the method that meets it.
#'
#' @section The block:
#' `frame_block()` returns the **block**: a plain list of DATA, stored
#' at `fit$frame$blocks[[response]]` and handed back to `loglik()`,
#' `fitted_mean()`, `fitted_var()`, `latent_probs()` and `sim_ctx()`. It
#' is saved inside the fit and rebuilt by `refit()`, so it must hold no
#' AD values and no closure that captures the model frame. Read and
#' write it with `[[ ]]` only: `$` partial matching is how a `mix` read
#' once returned `mix_g`.
#'
#' Four names in it are reserved, because the core reads them:
#' \describe{
#'   \item{`y`}{If present, replaces the response vector for every later
#'     stage, which is how a family fills a placeholder in for an `NA`
#'     it keeps. Otherwise the response is unchanged.}
#'   \item{`miss`}{A logical `n`-vector. Residuals are `NA` at these
#'     rows. Optional.}
#'   \item{`group`}{A factor or integer `n`-vector naming the family's
#'     own independent unit for each row: the subject whose trials a
#'     recursion walks, the sequence a forward algorithm sums over. It
#'     is what `loglik_group` returns one value per, in the order of
#'     `levels()` for a factor and of `sort(unique())` otherwise, and it
#'     is what the core checks the importance correction's grouping
#'     against. Required with `loglik_group`, and needed by either slot
#'     for `frm(importance =)`.}
#'   \item{`mask`}{A numeric 0/1 `n`-vector the family multiplies into
#'     its own density. The core does not read it; the name is reserved
#'     so that every structured family spells it the same way.}
#' }
#' Everything else in the block belongs to the family.
#'
#' @section Factorization:
#' `loglik` returns one number for the whole response, which is all the
#' objective needs and less than everything else needs. Three consumers
#' want the pieces: `frm(importance =)` resamples one grouping level at
#' a time, `loo()` and `waic()` leave one unit out at a time, and a
#' deviance residual compares one row against its saturated fit. A
#' family declares the FINEST factorization it has, and the core takes
#' what each consumer can use:
#'
#' \describe{
#'   \item{`loglik_row`}{One value per row, the conditional log-density
#'     of that row given whatever the family's factorization conditions
#'     on. It must sum to `loglik`, and each value must depend only on
#'     its own group's random effects, or the correction sums the wrong
#'     things. The core sums it into groups itself with the same sparse
#'     indicator it already builds.}
#'   \item{`loglik_group`}{One value per level of `block[["group"]]`,
#'     for a family whose finest factorization IS the group: a forward
#'     recursion over a sequence has no row-level factor to give.}
#' }
#'
#' With neither, everything above stays refused, which is where the
#' protocol started.
#'
#' STACKING. The importance correction evaluates the whole design once
#' per draw, stacked: it calls these slots with `y`, the dpars and the
#' addition terms each repeated `nrep` times, so entry `j` is the
#' original row `((j - 1) %% n) + 1` of replicate `((j - 1) %/% n) + 1`,
#' with `n = length(block[["group"]])` and `nrep` whatever
#' `length(y) / n` is. `loglik_row` returns `n * nrep` values in that
#' same order and `loglik_group` returns `ng * nrep`, replicate-major.
#' A sequential family therefore runs its recursion over
#' unit-crossed-with-replicate rather than over unit. For a family whose
#' loop is already vectorized across units that is the same loop over a
#' longer vector; for one that is not, this is where the cost lands. A
#' family that gets it wrong is caught rather than believed: the
#' correction verifies its per-group pieces against the plain objective
#' at the first freeze, per group and in total.
#'
#' SATURATED VALUES. `residuals(type = "deviance")` compares a row's
#' log-density against its saturated fit, and no conditional density
#' supplies that on its own. A family that has it attaches it to what
#' `loglik_row` returns, as `attr(x, "saturated")`, a numeric vector of
#' the same length, carrying the SAME row weight the log-densities
#' carry so that the unit deviance comes out weighted once. The core
#' reads it only outside the tape, and
#' deviance stays refused, by name, without it.
#'
#' WEIGHTS. The FAMILY applies them, in every slot and for every
#' consumer. The core passes the effective row weights in and never
#' multiplies the result again, so `loglik_row` returns weighted
#' log-densities and `loglik_group` weighted group totals, exactly as
#' `loglik` returns a weighted total. This is what the warning at
#' construction is about: a slot that takes no `weights` argument
#' silently drops them, and a `weights()` term on that family would be
#' accepted and then ignored. A family that cannot say what a row
#' weight means for a likelihood that is not rowwise should refuse
#' `weights()` in `check_spec` instead, which is what `rw_delta` does.
#'
#' @section Capability flags:
#' `supports` is a named logical vector or list. With a `loglik`, every
#' name defaults to `FALSE`: a non-rowwise likelihood starts fully
#' refused and opts in. Without one (a capability declaration for a
#' family that keeps its rowwise likelihood), every name defaults to
#' `TRUE` and the family names only what it refuses:
#' \describe{
#'   \item{`reml`}{`REML = TRUE`.}
#'   \item{`quadrature`}{`quadrature =` other than the Laplace default.}
#'   \item{`profile`}{`frmtmb_control(profile = TRUE)`.}
#'   \item{`newdata_response`}{`predict(newdata =, type = "response")`.}
#'   \item{`se_fit_response`}{`frm_linpred(se.fit = TRUE, type =
#'     "response")`.}
#'   \item{`re_form`}{`re_formula =` in `predict()` and `simulate()`.}
#'   \item{`conditional_effects`}{[conditional_effects()].}
#'   \item{`osa`}{`residuals(type = "osa")`.}
#'   \item{`deviance`}{`residuals(type = "deviance")`.}
#'   \item{`multivariate`}{[mvbf()] and `rescor = TRUE`.}
#'   \item{`cens_trunc`}{`cens()` and `trunc()`.}
#'   \item{`mi`}{`mi()` on the same response.}
#'   \item{`cluster_robust`}{[vcov_cluster()].}
#' }
#' `FALSE` refuses the capability outright. `TRUE` means only that the
#' structure does not stand in the way: the core's ordinary rules still
#' apply, so a mixture that sets `deviance = TRUE` is still refused a
#' deviance residual by the family's missing `dev_fn`, with the message
#' that refusal has always carried.
#'
#' Prediction on the link scale with `dpar =` is always available and is
#' not a flag: the linear predictors are rowwise and belong to the core.
#'
#' `reml`, `quadrature` and `profile` are read at fit time; the rest by
#' the method each one names. `multivariate`, `cens_trunc` and `mi`
#' describe model shapes a family will usually want to refuse from
#' `check_spec` instead, where it can say which addition term was the
#' problem.
#'
#' `refusals[[flag]]` is the WHOLE message a user sees when that
#' capability is asked for, so a family explains its own refusal in its
#' own words instead of through a generic sentence. A flag with no
#' string of its own gets a generic one naming the family. A name may
#' carry a context suffix, `"re_form.simulate"`, when one flag is
#' refused for two different reasons in two places; the core falls back
#' to the bare flag name.
#'
#' @param frame_vars `function(fam)` returning a list of language
#'   objects whose variables must be in the model frame but belong to no
#'   linear predictor: a grouping column, a time column, a sequence id.
#'   It runs before any data is seen, so it may read only the family.
#' @param keep_na `TRUE` means an `NA` in the response is data the
#'   family reads, so the row survives `na.action`. `NA`s in every other
#'   variable still drop the row. A family that keeps them must handle
#'   them in `frame_block` (a mask, a placeholder) or in `loglik`.
#' @param check_spec `function(resp, spec, av)` run before the generic
#'   addition-term guards, so a structured family refuses a term in its
#'   own words rather than through a missing CDF further down. It sees
#'   the response spec, the whole spec (for the univariate check) and
#'   the evaluated addition terms. It returns nothing and stops to
#'   refuse.
#' @param frame_block `function(resp, spec, av, mf, y, n)` run once at
#'   frame assembly, after `y` is coerced and before the random-effect
#'   blocks are built. It returns the block; see the Block section.
#' @param check_frame `function(spec, frame)` run after the predictors
#'   and random-effect blocks exist, for a refusal that depends on the
#'   design rather than on the response. It sees the assembled frame
#'   without the parameter template.
#' @param check_fit `function(resp, frame, template)` run once the
#'   starting values are resolved and before the optimizer, for a
#'   refusal or a warning that depends on WHERE the fit starts rather
#'   than on the model. `template` is the starting parameter list. The
#'   capability flags cover the fitting options a structure cannot
#'   answer at all; this covers a start the structure can answer only
#'   badly, such as a start sitting on a label-symmetry axis.
#' @param loglik `function(y, dpars, aterms, weights, block, extra)`
#'   returning the taped log-likelihood of the WHOLE response as one AD
#'   scalar: `sum(log-likelihood)`, not a negative. `y` is the response
#'   after any `block[["y"]]` replacement; `dpars` are the evaluated
#'   distributional parameters on the natural scale, one AD vector of
#'   length `n` or `1` each; `weights` are the effective row weights
#'   with cluster weights folded in, or `1`; `extra` are the family's
#'   extra parameters as an AD list, in the order `extra_pars` declared
#'   them. The family decides what a row weight means for a likelihood
#'   that is not rowwise, and may have refused weights in `check_spec`.
#'   It must not call `RTMB::OBS()`.
#' @param loglik_row,loglik_group The same signature as `loglik`, and
#'   the same quantity factorized instead of summed: `loglik_row`
#'   returns one value per ROW, `loglik_group` one value per level of
#'   the block's `group`. Both are optional, and a family declares
#'   whichever factorization it HAS; see the Factorization section for
#'   what each one buys and for the stacking the correction imposes.
#'   Declaring either without `loglik` is refused: a family whose
#'   likelihood is already rowwise has these quantities through its
#'   `lpdf` and needs no slot to say so.
#' @param unit One noun phrase naming the smallest independent unit of
#'   `loglik`, as it should read in the middle of a sentence: "a
#'   hidden-Markov sequence", "a group-level mixture". It declares what
#'   may honestly be LEFT OUT, which is a different question from how
#'   finely the likelihood factorizes: `rw_delta` has a per-trial
#'   conditional density and a leave-one-out unit of one subject's whole
#'   sequence. The core quotes it where it must explain that a
#'   per-OBSERVATION quantity does not exist. Ignored when `loglik` is
#'   `NULL`.
#' @param fitted_mean,fitted_var `function(fit, block)` giving the
#'   conditional mean and variance of each row GIVEN the whole observed
#'   response, for [fitted()], `frm_linpred(type = "response")` on the
#'   training data, and pearson residuals. `NULL` means "use the rowwise
#'   family mean", which is what a group-level mixture wants. A family
#'   with no mean supplies a function that stops. Both run at the
#'   estimates, outside the tape.
#' @param latent_probs `function(fit, block)` returning one matrix of
#'   posterior latent-state probabilities with column names, `n` rows or
#'   one row per group.
#' @param sim_ctx `function(ctx)` drawing the whole response, the
#'   structured-simulator contract of [frmtmb_family()] with
#'   `ctx[["block"]]` carrying the block. One implementation serves
#'   [simulate()], `posterior_predict()` and [frm_simulate()].
#' @param supports Named logical vector or list of capability flags; see
#'   Capability flags. Unnamed entries and unknown names are refused.
#' @param refusals Named list of one message per `FALSE` flag.
#' @return An object of class `frmtmb_structure`.
#' @seealso [frmtmb-extension-api] for the accessors a slot may use to
#'   read a fit, [latent_probs()] for the generic `latent_probs`
#'   answers, [frmtmb_family()], [mixture()]
#' @examples
#' # a structure whose likelihood is the rowwise one, written out: the
#' # smallest thing the protocol accepts
#' st <- frmtmb_structure(
#'   loglik = function(y, dpars, aterms, weights, block, extra) {
#'     sum(weights * RTMB::dnorm(y, dpars$mu, dpars$sigma, log = TRUE))
#'   },
#'   supports = list(conditional_effects = TRUE)
#' )
#' st
#' @srrstats {G2.0,G2.1} Every slot is asserted on type before the
#'   object is built: the function slots must be functions, `keep_na` a
#'   length-one non-missing logical, `supports` a fully named collection
#'   of length-one logicals drawn from a closed vocabulary, and
#'   `refusals` a fully named collection of length-one strings. An
#'   unknown `supports` name errors listing the known ones rather than
#'   being silently carried and never read.
#' @srrstats {G5.2,G5.2a} A refusal a family writes for itself is stored
#'   as data rather than raised from a `stop()` call of its own, so one
#'   capability refused in one place resolves to one message whatever
#'   family is asking.
#' @export
frmtmb_structure <- function(frame_vars = NULL, keep_na = FALSE,
                             check_spec = NULL, frame_block = NULL,
                             check_frame = NULL, check_fit = NULL,
                             loglik = NULL, loglik_row = NULL,
                             loglik_group = NULL, unit = NULL,
                             fitted_mean = NULL, fitted_var = NULL,
                             latent_probs = NULL, sim_ctx = NULL,
                             supports = list(), refusals = list()) {
  check_structure_fn(loglik, "loglik")
  check_structure_fn(loglik_row, "loglik_row")
  check_structure_fn(loglik_group, "loglik_group")
  check_structure_fn(frame_vars, "frame_vars")
  check_structure_fn(check_spec, "check_spec")
  check_structure_fn(frame_block, "frame_block")
  check_structure_fn(check_frame, "check_frame")
  check_structure_fn(check_fit, "check_fit")
  check_structure_fn(fitted_mean, "fitted_mean")
  check_structure_fn(fitted_var, "fitted_var")
  check_structure_fn(latent_probs, "latent_probs")
  check_structure_fn(sim_ctx, "sim_ctx")
  check_flag(keep_na, "keep_na")
  # The core PASSES weights and lets the family decide what a row weight
  # means for a likelihood that is not rowwise. A family that ignores
  # them silently is the trap that costs a user their weighted fit, so
  # the omission is named at construction rather than discovered later.
  for (nm in c("loglik", "loglik_row", "loglik_group")) {
    f <- get(nm)
    if (is.null(f)) next
    fm <- names(formals(f))
    if (!"..." %in% fm && !"weights" %in% fm) {
      frm_warning("frmtmb_structure(", nm, " =) has no `weights` argument, so ",
                  "the row weights the core passes are dropped: a weights() ",
                  "term on this family would be accepted and then ignored. ",
                  "Take `weights` and use it, or refuse weights() in ",
                  "check_spec", call. = FALSE)
    }
  }
  # A factorization slot is the answer to "your likelihood is one
  # number and this consumer needs the pieces". A family whose
  # likelihood is already rowwise has no such problem: its pieces are
  # its own lpdf, which the core calls per row already, so a slot here
  # would be a second definition of the same quantity with nothing
  # keeping the two equal.
  if (is.null(loglik) && (!is.null(loglik_row) || !is.null(loglik_group))) {
    frm_stop("frmtmb_structure(",
             if (!is.null(loglik_row)) "loglik_row" else "loglik_group",
             " =) factorizes a likelihood this structure does not supply: ",
             "with loglik = NULL the family keeps its own rowwise lpdf, ",
             "which the core already evaluates one row at a time. Give ",
             "loglik = too, or drop the slot", call. = FALSE)
  }
  if (!is.null(unit) &&
        (!is.character(unit) || length(unit) != 1L || is.na(unit) ||
           !nzchar(unit))) {
    frm_stop("frmtmb_structure(unit =) must be one non-empty noun phrase ",
             "naming the smallest independent unit of loglik, or NULL",
             call. = FALSE)
  }
  # The conservative all-FALSE default is right for a non-rowwise
  # likelihood, where nothing downstream is known to work. It is exactly
  # wrong for a capability declaration (loglik NULL): there the family
  # keeps its rowwise likelihood, everything already works, and a flag
  # could only take capabilities away - so the default opens and the
  # family names what it refuses.
  base <- if (is.null(loglik)) !frmtmb_structure_flags else
    frmtmb_structure_flags
  supports <- validate_supports(supports, base)
  refusals <- validate_refusals(refusals, supports)
  # base::structure(), spelled out: `structure` is also this protocol's
  # own noun and frmtmb_family() takes it as an argument name
  base::structure(
    list(frame_vars = frame_vars, keep_na = isTRUE(keep_na),
         check_spec = check_spec, frame_block = frame_block,
         check_frame = check_frame, check_fit = check_fit,
         loglik = if (!is.null(loglik)) frmtmb_ad_overload(loglik),
         loglik_row = if (!is.null(loglik_row)) {
           frmtmb_ad_overload(loglik_row)
         },
         loglik_group = if (!is.null(loglik_group)) {
           frmtmb_ad_overload(loglik_group)
         },
         unit = unit,
         fitted_mean = fitted_mean, fitted_var = fitted_var,
         latent_probs = latent_probs, sim_ctx = sim_ctx,
         supports = supports, refusals = refusals),
    class = "frmtmb_structure",
    # whose refusal text this is, for structure_gate()
    frmtmb_package = frm_env_package(parent.frame())
  )
}

#' Every capability supported, with the named ones overridden.
#'
#' The conservative all-`FALSE` default is right for a family whose
#' likelihood does not factorize: it starts fully refused and opts in.
#' It is exactly wrong for a family whose likelihood DOES factorize and
#' which carries a structure only to hold the two or three refusals that
#' belong to it, because there every other capability already works and
#' a flag would only take it away. This is the starting point for that
#' second kind, so such a family names what it refuses and nothing else.
#'
#' @rdname frmtmb-extension-api
#' @export
structure_supports_all <- function(...) {
  utils::modifyList(as.list(!frmtmb_structure_flags), list(...))
}

#' Merge declared flags over the defaults the constructor chose.
#'
#' @noRd
validate_supports <- function(supports, base = frmtmb_structure_flags) {
  out <- base
  if (is.null(supports) || !length(supports)) return(out)
  if (!is.list(supports) && !is.logical(supports)) {
    frm_stop("frmtmb_structure(supports =) must be a named list or logical ",
             "vector of capability flags", call. = FALSE)
  }
  nms <- names(supports)
  if (is.null(nms) || any(!nzchar(nms))) {
    frm_stop("frmtmb_structure(supports =) must name every flag; the known ",
             "flags are ", paste(names(out), collapse = ", "), call. = FALSE)
  }
  if (anyDuplicated(nms)) {
    frm_stop("frmtmb_structure(supports =) names a flag twice: ",
             paste(unique(nms[duplicated(nms)]), collapse = ", "),
             call. = FALSE)
  }
  unknown <- setdiff(nms, names(out))
  if (length(unknown)) {
    frm_stop("frmtmb_structure(supports =): unknown capability flag(s) ",
             paste0("'", unknown, "'", collapse = ", "), ". The flags are ",
             paste(names(out), collapse = ", "), call. = FALSE)
  }
  for (nm in nms) {
    v <- supports[[nm]]
    if (!is.logical(v) || length(v) != 1L || is.na(v)) {
      frm_stop("frmtmb_structure(supports =): flag '", nm, "' must be TRUE or ",
               "FALSE, not ", arg_desc(v), call. = FALSE)
    }
    out[[nm]] <- v
  }
  out
}

#' A refusal must name a flag that is actually refused, or it is text
#' nobody will ever read.
#'
#' @noRd
validate_refusals <- function(refusals, supports) {
  if (is.null(refusals) || !length(refusals)) return(list())
  if (!is.list(refusals) && !is.character(refusals)) {
    frm_stop("frmtmb_structure(refusals =) must be a named list of one ",
             "message per refused capability", call. = FALSE)
  }
  refusals <- as.list(refusals)
  nms <- names(refusals)
  if (is.null(nms) || any(!nzchar(nms))) {
    frm_stop("frmtmb_structure(refusals =) must name the flag each message ",
             "explains", call. = FALSE)
  }
  if (anyDuplicated(nms)) {
    frm_stop("frmtmb_structure(refusals =) gives two messages for ",
             paste(unique(nms[duplicated(nms)]), collapse = ", "),
             call. = FALSE)
  }
  for (nm in nms) {
    flag <- refusal_flag(nm)
    if (!flag %in% names(supports)) {
      frm_stop("frmtmb_structure(refusals =): '", nm, "' explains no known ",
               "capability flag. The flags are ",
               paste(names(supports), collapse = ", "), call. = FALSE)
    }
    if (isTRUE(supports[[flag]])) {
      frm_stop("frmtmb_structure(refusals =): '", nm, "' explains a refusal ",
               "of '", flag, "', which supports = declares SUPPORTED, so the ",
               "message could never be shown", call. = FALSE)
    }
    v <- refusals[[nm]]
    if (!is.character(v) || length(v) != 1L || is.na(v) || !nzchar(v)) {
      frm_stop("frmtmb_structure(refusals =): the message for '", nm,
               "' must be one non-empty string", call. = FALSE)
    }
  }
  refusals
}

#' @export
print.frmtmb_structure <- function(x, ...) {
  frm_check_dots(...)
  sup <- x[["supports"]]
  cat("<frmtmb_structure>\n")
  cat("  slots:    ",
      paste(names(Filter(Negate(is.null),
                         x[c("frame_vars", "check_spec", "frame_block",
                             "check_frame", "check_fit", "loglik",
                             "loglik_row", "loglik_group",
                             "fitted_mean", "fitted_var", "latent_probs",
                             "sim_ctx")])),
            collapse = ", "),
      "\n", sep = "")
  cat("  keeps NA: ", x[["keep_na"]], "\n", sep = "")
  cat("  supports: ",
      if (any(sup)) paste(names(sup)[sup], collapse = ", ") else "(nothing)",
      "\n", sep = "")
  invisible(x)
}

#' Posterior probabilities of the latent states
#'
#' One matrix of posterior latent-state probabilities for a fit whose
#' family carries a [frmtmb_structure()] with a `latent_probs` slot: the
#' probability of each state or class given everything the model
#' observed. Rows sum to one.
#'
#' This is one entry point for every structured family, and the family
#' decides what it returns. [mixture_probs()], `hmm_probs()` and
#' `lca_probs()` are the same computation under family-specific names
#' and checks; use whichever names what you fitted.
#'
#' @param fit A `frmtmb_fit` whose family declares latent states.
#' @param ... Passed to methods; none of the built-in families take any.
#' @return A numeric matrix with one named column per latent state. Its
#'   rows are observations for a family whose class belongs to the row
#'   (`lca()`, a rowwise [mixture()]) and groups for one whose class
#'   belongs to a group (`mixture(groups = )`).
#' @seealso [frmtmb_structure()], [mixture_probs()], `hmm_probs()`,
#'   `lca_probs()`, `hmm_viterbi()` for the decoded path rather than the
#'   probabilities
#' @examples
#' set.seed(1)
#' dd <- data.frame(y = c(rnorm(80, 0, 1), rnorm(80, 5, 1)))
#' fit <- frm(bf(y ~ 1) + mixture(gaussian(), gaussian()), data = dd)
#' head(latent_probs(fit))
#' @export
latent_probs <- function(fit, ...) UseMethod("latent_probs")

#' @export
latent_probs.default <- function(fit, ...) {
  frm_stop("latent_probs() takes a fitted model from frm()", call. = FALSE)
}

#' @export
latent_probs.frmtmb_fit <- function(fit, ...) {
  frm_check_dots(...)
  rspec <- single_response(fit, "latent_probs()")
  lp <- fam_structure(rspec$family)[["latent_probs"]]
  if (is.null(lp)) {
    frm_stop("latent_probs() needs a family that declares latent states, ",
             "through frmtmb_structure(latent_probs = ). The '",
             rspec$family[["family"]],
             "' family declares none: only a mixture, ",
             "a hidden Markov chain or a latent class measurement model has ",
             "states to report", call. = FALSE,
             package = frm_family_package(rspec$family))
  }
  lp(fit, frame_block_of(fit$frame, rspec$resp_name))
}

#' Accessors for a structured family written outside frmtmb
#'
#' The read-only surface a [frmtmb_structure()] slot may use. A
#' structure's `fitted_mean`, `fitted_var`, `latent_probs` and `sim_ctx`
#' run at the estimates and outside the AD tape, and they are handed a
#' `frmtmb_fit`; these are how such a slot reads what it needs out of
#' one without reaching into the fit's internal layout. The rest of a
#' family's needs are already public: [frm()], [bf()], [fixef()],
#' [set_prior()], `posterior_predict()`, [conditional_effects()] and
#' [hypothesis()] among them.
#'
#' They are documented together because they are one contract with one
#' promise: what they return is stable, so a family in another package
#' can be written against them. Everything else in a fit, a frame or a
#' family object is internal and may be renamed without notice.
#'
#' \describe{
#'   \item{`single_response()`}{The one response spec of a univariate
#'     fit, or the refusal a method owes a multivariate one. `what`
#'     names the caller and opens the message. Almost every structured
#'     family is univariate, so this is the first line of most slots.
#'     It was named `uni_resp()` while it was internal.}
#'   \item{`eval_dpars()`}{The distributional parameters of every
#'     response at the estimates, on their natural (response) scale,
#'     evaluated over the training rows: `out[[response]][[dpar]]` is a
#'     numeric vector of length `n` or `1`. `b` supplies a different
#'     random-effect vector, which is how a family evaluates at the
#'     modes of a resampled fit. This is the same evaluation
#'     `predict()`, `fitted()` and `residuals()` run.}
#'   \item{`fit_extras()`}{The family's extra (non-dpar) parameters at
#'     the estimates, as a named list in the order `extra_pars` declared
#'     them, or `NULL` when the family declared none. Item profiles,
#'     ordinal thresholds and class covariances arrive here. In a
#'     multivariate model each response's block is stored under a name
#'     that carries the response; `resp` adds that response's block
#'     back under the names its family declared, which is the list its
#'     density and simulator read.}
#'   \item{`dpar_linpred()`}{The FIXED-effect part of one dpar's linear
#'     predictor, on the link scale, at a parameter list in the frame's
#'     own layout, or `NULL` when that response and dpar have no linear
#'     predictor with columns. Random effects are excluded on purpose:
#'     this exists for a `check_fit` slot, which runs before the inner
#'     modes are solved and cannot see them. Not to be confused with
#'     the `dpar_*` accessors of [frmtmb-robust-dpars], which take a
#'     `dpars` list rather than a frame and run inside a density while
#'     the objective is taped.}
#'   \item{`response_mean()`}{The expected response of a family at given
#'     dpar values, with `trunc()` bounds applied when the response
#'     carries them. A structured family composing per-state or
#'     per-class means calls this once per state rather than reaching
#'     into the wrapped family's `post` slot.}
#'   \item{`as_frmtmb_family()`}{The internal representation of a family
#'     given as a `frmtmb_family`, a `stats::family()`, a bare family
#'     constructor or a name. A family that WRAPS another one calls this
#'     on its argument, so that `hmm(2, gaussian)`, `hmm(2, gaussian())`
#'     and `hmm(2, "gaussian")` all mean the same thing.}
#'   \item{`frame_block_of()`}{The block a `frame_block` slot built for
#'     one response, or `NULL` when it built none. This is the read half
#'     of that slot: the block is written once at frame assembly and
#'     read back by every slot that runs at the estimates, and where a
#'     frame keeps its blocks is not a layout an extension should spell
#'     for itself.}
#'   \item{`structure_supports_all()`}{A `supports` list with every
#'     capability TRUE and the named ones overridden. The starting point
#'     for the second kind of structure: a family whose likelihood DOES
#'     factorize over rows and which declares a structure only to carry
#'     the two or three refusals that belong to it. Writing the TRUEs
#'     out by hand instead would silently take away each new capability
#'     frmtmb adds.}
#'   \item{`mixture_posterior()`}{The posterior class probabilities of
#'     any family that implements the `fam$mix` component interface,
#'     which is what `mixture()`, a multivariate normal mixture and a
#'     latent-class family all do. A family implementing that interface
#'     uses this as its whole `latent_probs` slot rather than deriving
#'     the same quantity a second time. See "The mixture component
#'     interface" below for the fields it reads.}
#'   \item{`mixture_multimodal_refusals()`}{The `refusals` entries for
#'     `reml` and `profile` owed by a family whose likelihood is
#'     invariant to permuting its components. `what` is the family as
#'     the sentence should name it, for example `"an lca() family"`. The
#'     fact refused is the same one in every such family, so the
#'     sentence is issued from one place rather than copied.}
#' }
#'
#' @section The mixture component interface:
#' A family is a finite mixture to frmtmb when its family object has a
#' `mix` element (`fam[["mix"]] <- list(...)`, set after
#' [frmtmb_family()] returns). frmtmb then treats it as one:
#' [mixture_probs()] and `pp_mixture()` accept its fits, a prior must
#' name the `dpar` it means (several locations), and `ar()`-type terms
#' and `incl_thres` are refused. `mixture_posterior()` reads three
#' fields, which such a family must supply:
#'
#' \describe{
#'   \item{`K`}{The number of classes, an integer.}
#'   \item{`log_pi(dpars)`}{The log mixing weights: a list of `K`
#'     vectors, each of length 1 or the number of rows, from the
#'     family's `dpars` list. They must sum to one on the natural scale
#'     in every row.}
#'   \item{`comp_lpdf(y, dpars, aterms, k, extra)`}{The log density of
#'     each row under class `k`, a vector with one value per row of
#'     `y` (`NROW(y)`, so a matrix response gives one per row). The
#'     fifth argument, the family's extra parameters as
#'     `fit_extras()` returns them, is passed only when the family
#'     declares `extra_pars`; a family without extra parameters takes
#'     four arguments.}
#' }
#'
#' The other fields that `mixture()` stores in `mix` (`ord`, `ref`,
#' `type`, `comp_dpars`, `comp_sim` and its component bookkeeping) are
#' read only for `mixture()` itself; a family that leaves them out is
#' not read through them. A family may store fields of its own there,
#' as frmtmb.latent's `mixture_mvn()` stores `D` and `sigma`.
#'
#' @section How to add a covariance structure:
#' A package that supplies a structured covariance, or a precision
#' matrix that depends on parameters, registers it with
#' [frmtmb_register_covstruct()] from its `.onLoad()`. frmtmb.spatial
#' does this for `car()` and `spde()`. The steps:
#'
#' \enumerate{
#'   \item Decide how a formula writes the structure. A bar structure,
#'     `name(terms | g)`, covaries the coefficients of one level. A
#'     field, a special such as `name(M, gr = g)`, has one intercept per
#'     level of `gr` and covaries the levels through fixed data; give it
#'     a `term` slot.
#'   \item Write `lpdf(b, theta, blk)`, the log density of the block on
#'     the tape, with RTMB's densities and no loop over levels, and
#'     `vcov(theta, blk)`, the covariance within one level, on numbers.
#'     Name the theta entries that are log standard deviations in
#'     `sd_idx`.
#'   \item For a field, give `natural`, the rows [confint_varcorr()]
#'     reports, and `draw`, one draw of the whole field. Set
#'     `levels_coupled = TRUE` when the levels are correlated, so that
#'     an unseen level gets no law it does not have.
#'   \item Register the rows the structure adds to [frm_compat()] with
#'     [frmtmb_register_compat()], AFTER the structure: the structure
#'     itself joins the vocabulary when it is registered.
#'   \item Test the fit against a likelihood you compute without the
#'     registry, in a test that calls [frmtmb_local_registries()]
#'     first, so that every registry is restored when the test ends.
#' }
#'
#' Use exported functions only, never `frmtmb:::`. When a user writes
#' the structure while its package is not loaded, core refuses it by
#' name if its table of extension homes lists the package, which is how
#' `car()` points at frmtmb.spatial.
#'
#' A term that correlates the RESIDUALS of the response, rather than
#' adding a latent vector to the linear predictor, is not a covariance
#' structure: it changes the response's density, and it may change its
#' mean. Register it with [frmtmb_register_autocor()] instead, as
#' frmtmb.spatial does for `sar()`. Such a term is one affine map from
#' the response to independent innovations, and core writes its
#' density, mean and draws from the map.
#'
#' @section What the registries hold you to:
#' The registries an extension fills from its own `.onLoad()`
#' check what they are given, because a registration that is accepted
#' and then does nothing is indistinguishable from one that worked.
#'
#' \itemize{
#'   \item [frmtmb_register_compat()] refuses a rule whose sides it
#'     cannot resolve. A side names a feature, a kind, a group or `"*"`;
#'     anything else matches no pair, so the rule is dropped in silence
#'     and the table reads as complete while covering less. Name a
#'     feature your package supplies in `features =`, and one another
#'     package supplies in `expects =`. A name `expects =` gives that
#'     the vocabulary already holds is refused too, because it exempts
#'     nothing; one still unresolved when [frm_compat()] is called is
#'     reported there rather than dropped.
#'   \item [frmtmb_register_aterm()] adds the term to that vocabulary
#'     itself, as `"<name>()"` of kind `"aterm"`. A term `frm()` accepts
#'     and `frm_compat()` cannot describe is a gap by construction, and
#'     the seam that creates the term is the only place that can close
#'     it without asking the registrant to remember. Register the term
#'     BEFORE the rules that name it; declaring it in `features =`
#'     anyway is a no-op. A name the vocabulary already holds under
#'     another kind is refused, and nothing is registered on either
#'     side.
#'   \item [frmtmb_register_covstruct()] checks every slot before it
#'     commits anything, adds the structure to the compatibility
#'     vocabulary as a feature of kind `"covstruct"`, and refuses a name
#'     that frmtmb's own structures or formula specials hold.
#'   \item [frmtmb_register_autocor()] does the same for a residual
#'     correlation term, as a feature `"<name>()"` of kind `"autocor"`,
#'     writes the rows of [frm_compat()] that refuse what every such
#'     term refuses, and checks `npar` and `start` once per fit.
#'   \item [frmtmb_family()] takes `required_aterms` as a conjunction
#'     (a character vector) or as one with choices in it (a list, whose
#'     elements of length more than one are alternatives). Declare the
#'     choice rather than refusing it by hand in `valid_y`: the
#'     framework refuses before the frame is built and names every
#'     alternative.
#'   \item [frmtmb_family()] takes `tier`, what is known about the
#'     maxima of the family's likelihood. A family without `tier =`
#'     reads as tier `"U"`: its fits get the local checks only, never
#'     the start check, and "certified" claims less (see "Scope" in
#'     [frmtmb-certificate]). State `"T2"` for a family whose
#'     likelihood has one maximum per data set in practice.
#' }
#'
#' @param fit A `frmtmb_fit`.
#' @param what For `single_response()`, the calling function as it
#'   should open a refusal: `"latent_probs()"`. For
#'   `mixture_multimodal_refusals()`, the family as the refusal should
#'   name it: `"an lca() family"`.
#' @param b Random-effect vector to evaluate at, defaulting to the fit's
#'   own estimates. `NULL` drops the random-effect contribution.
#' @param frame A `fit$frame`, or the frame a `check_fit` slot is given.
#' @param params A parameter list in the frame's layout: a fit's
#'   `estimates`, or the starting template a `check_fit` slot is given.
#' @param resp,dpar The response name and the distributional parameter
#'   name, as `eval_dpars()` returns them.
#' @param fam A `frmtmb_family`.
#' @param dpars Named list of numeric dpar values, as one element of
#'   `eval_dpars()`.
#' @param aterms Evaluated addition terms for the response,
#'   `fit$frame$aterm_values[[resp]]`.
#' @param x A family: a `frmtmb_family`, a `stats::family()` object, a
#'   family constructor, or a family name.
#' @param ... Capability flags to override, named as in the `supports`
#'   table of [frmtmb_structure()].
#' @return `single_response()` a response spec; `eval_dpars()` a nested
#'   list of numeric vectors; `fit_extras()` a named list or `NULL`;
#'   `dpar_linpred()` a numeric vector or `NULL`; `response_mean()` a
#'   numeric vector; `as_frmtmb_family()` a `frmtmb_family`;
#'   `frame_block_of()` a list or `NULL`; `structure_supports_all()` a
#'   named list of logicals; `mixture_posterior()` a matrix of class
#'   probabilities; `mixture_multimodal_refusals()` a list of two
#'   refusal strings.
#' @seealso [frmtmb_structure()] for the protocol these serve,
#'   [frmtmb_family()] for the family object they read,
#'   [frmtmb-robust-dpars] for the accessors a DENSITY uses while the
#'   objective is taped, [frmtmb-conditions] for `frm_stop()`,
#'   `frm_warning()` and `frm_message()`, which an extension raises its
#'   conditions with, and the
#'   registries an extension fills from its own `.onLoad()`:
#'   [frmtmb_register_frame_check()], [frmtmb_register_aterm()],
#'   [frmtmb_register_covstruct()] and [frmtmb_register_compat()]
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(50))
#' dd$y <- rnorm(50, 1 + 2 * dd$x, 0.5)
#' fit <- frm(bf(y ~ x) + gaussian(), data = dd)
#'
#' rspec <- single_response(fit, "my_family_probs()")
#' dp <- eval_dpars(fit)[[rspec$resp_name]]
#' str(dp)
#' head(response_mean(rspec$family, dp, list()))
#' fit_extras(fit)                       # NULL: no extra parameters
#' head(dpar_linpred(fit$frame, fit$estimates, rspec$resp_name, "mu"))
#' as_frmtmb_family(gaussian)
#' @name frmtmb-extension-api
NULL

## ---- what the core reads --------------------------------------------

#' The structure of a family, or `NULL`. One spelling, so that every
#' call site is greppable and none of them names a family.
#'
#' @noRd
fam_structure <- function(fam) {
  if (is.null(fam)) NULL else fam[["structure"]]
}

#' @rdname frmtmb-extension-api
#' @export
frame_block_of <- function(frame, resp) {
  (frame[["blocks"]] %||% list())[[resp]]
}

#' The family's own grouping for one response, as integer codes
#' `1..ng` in the order `loglik_group` reports, or `NULL` when the block
#' declares none.
#'
#' The order is the factor's levels, and `sort(unique())` otherwise, so
#' that an integer grouping does not depend on how a family happened to
#' number its units. It is fixed HERE rather than left to each family,
#' because the core aligns two groupings by these codes and a silent
#' disagreement about their order would misattribute every group's
#' likelihood to another group.
#'
#' @noRd
structure_group_codes <- function(blk) {
  g <- blk[["group"]]
  if (is.null(g)) return(NULL)
  # droplevels() first: an unused level leaves a GAP in the codes, and
  # the correction's permutation then carries an NA that surfaces as
  # Matrix::sparseMatrix()'s "'i' and 'j' must not contain NA", naming
  # neither the family nor the response. Neither shipped family can
  # reach it (both call factor(), which drops unused levels); a family
  # passing its own grouping through unchanged can.
  if (is.factor(g)) as.integer(droplevels(g)) else match(g, sort(unique(g)))
}

#' Check the reserved block names a factorization slot depends on.
#'
#' Runs once at frame assembly, where a refusal still names the family
#' and the response. Everything it checks is data the family wrote, so
#' none of it can be checked at construction.
#'
#' @noRd
check_structure_block <- function(st, blk, fam, resp_name, n) {
  if (is.null(st)) return(invisible(NULL))
  needs_group <- !is.null(st[["loglik_group"]])
  g <- (blk %||% list())[["group"]]
  if (is.null(g)) {
    if (needs_group) {
      frm_stop("The '", fam[["family"]], "' family declares ",
               "frmtmb_structure(loglik_group = ), which returns one value ",
               "per grouping level, and its frame block for '", resp_name,
               "' carries no `group`. The block's reserved `group` entry is ",
               "what says which rows each of those values covers",
               call. = FALSE,
               package = frm_family_package(fam))
    }
    return(invisible(NULL))
  }
  if (!(is.factor(g) || (is.atomic(g) && !is.object(g))) || is.matrix(g)) {
    frm_stop("The '", fam[["family"]], "' family's frame block for '",
             resp_name, "' gives `group` as ", arg_desc(g),
             ". It must be a factor or an atomic vector, one entry per row",
             call. = FALSE,
             package = frm_family_package(fam))
  }
  if (length(g) != n) {
    frm_stop("The '", fam[["family"]], "' family's frame block for '",
             resp_name, "' gives `group` for ", length(g), " rows, and the ",
             "frame has ", n, ". Every row belongs to exactly one of the ",
             "family's independent units", call. = FALSE,
             package = frm_family_package(fam))
  }
  if (anyNA(g)) {
    frm_stop("The '", fam[["family"]], "' family's frame block for '",
             resp_name, "' leaves `group` missing on ", sum(is.na(g)),
             " row(s). A row whose independent unit is unknown cannot be ",
             "put in any of them", call. = FALSE,
             package = frm_family_package(fam))
  }
  # An unused level is a gap in the codes. droplevels() in
  # structure_group_codes() keeps the core's own arithmetic sound
  # whatever arrives, but a family that returns one value per DECLARED
  # level would then be one long and aligned to the wrong groups, so
  # the disagreement is settled here, where the message can name the
  # family, rather than left to a length check further down.
  if (is.factor(g) && nlevels(g) != nlevels(droplevels(g))) {
    unused <- setdiff(levels(g), levels(droplevels(g)))
    frm_stop("The '", fam[["family"]], "' family's frame block for '",
             resp_name, "' gives `group` as a factor with ", length(unused),
             " unused level(s) (", paste0("'", utils::head(unused, 3L), "'",
                                        collapse = ", "),
             "). A level with no rows is not one of the family's units, and ",
             "a per-group log-likelihood has nothing to report for it: pass ",
             "the grouping through factor() or droplevels() first",
             call. = FALSE,
             package = frm_family_package(fam))
  }
  invisible(NULL)
}

#' The unit deviance of a structured family, `2 * (saturated - fitted)`
#' per row, off the tape and at the estimates.
#'
#' The fitted half is the per-row slot. The saturated half is not
#' derivable from it: the saturated fit has one parameter per
#' observation and only the family knows what its density reaches
#' there. So the family attaches it, and a family that supplies neither
#' gets a refusal that names which half is missing rather than a
#' plausible number built on a guess (the saturated log-density is zero
#' for a Bernoulli trial and is not for a Poisson count, and nothing
#' visible from here tells the two apart).
#'
#' @noRd
structure_unit_deviance <- function(fit, rspec, st, blk) {
  lr <- st[["loglik_row"]]
  fam <- rspec$family
  if (is.null(lr)) {
    frm_stop("residuals(type = \"deviance\") needs each row's own ",
             "log-density, and the '", fam[["family"]], "' family supplies ",
             "its likelihood one response at a time. A family that has the ",
             "per-row factors declares them with ",
             "frmtmb_structure(loglik_row = ). Use type = \"pearson\"",
             call. = FALSE,
             package = frm_family_package(fam))
  }
  rn <- rspec$resp_name
  av <- fit$frame[["aterm_values"]][[rn]]
  ll <- lr(fit$frame[["y"]][[rn]], eval_dpars(fit)[[rn]], av,
           av[["weights"]] %||% 1, blk, fit_extras(fit, rn))
  sat <- attr(ll, "saturated")
  if (is.null(sat)) {
    frm_stop("residuals(type = \"deviance\") compares each row's ",
             "log-density with its SATURATED value, and the '",
             fam[["family"]], "' family's loglik_row() returns the first ",
             "without the second. A family that knows its saturated ",
             "log-density attaches it as attr(x, \"saturated\"). Use ",
             "type = \"pearson\"", call. = FALSE,
             package = frm_family_package(fam))
  }
  if (length(sat) != length(ll)) {
    frm_stop("The '", fam[["family"]], "' family's loglik_row() attaches ",
             length(sat), " saturated value(s) to ", length(ll),
             " log-densities. There is one of each per row", call. = FALSE,
             package = frm_family_package(fam))
  }
  d <- 2 * (as.numeric(sat) - as.numeric(ll))
  # A saturated log-density BELOW the fitted one is not rounding, it is
  # a family that has mislabelled one of the two. Clamping it to zero
  # would turn that into a residual of zero, which reads as a perfect
  # fit at exactly the rows where the family is wrong.
  bad <- which(d < -1e-8 * pmax(1, abs(as.numeric(ll))))
  if (length(bad)) {
    frm_stop("The '", fam[["family"]], "' family reports a saturated ",
             "log-density BELOW the fitted one at ", length(bad),
             " row(s) (first at row ", bad[[1L]], ": ",
             format(as.numeric(sat)[bad[[1L]]], digits = 8), " against ",
             format(as.numeric(ll)[bad[[1L]]], digits = 8),
             "). The saturated value is the largest the row's density can ",
             "reach, so no fit can beat it and a unit deviance cannot be ",
             "negative", call. = FALSE,
             package = frm_family_package(fam))
  }
  pmax(d, 0)
}

#' Whether a family declares a capability. A family with no structure is
#' rowwise and supports everything the core offers.
#'
#' @noRd
structure_allows <- function(st, flag) {
  is.null(st) || isTRUE(st[["supports"]][[flag]])
}

#' The generic refusal, for a structure that declared a capability
#' unsupported without writing a sentence of its own.
#'
#' It reports two DECLARATIONS and asserts no mathematics: the family
#' hands the core one whole-response likelihood, and it has not opted
#' this capability in. That is deliberate and was got wrong twice.
#' Before this change the sentence claimed the likelihood "does not
#' factorize over the rows of the data", which is false for a structure
#' carrying no `loglik` at all. The first fix replaced it with
#' "factorizes no finer than <unit>", which is false in the other
#' direction: `unit` answers what may be LEFT OUT, not how finely the
#' likelihood factorizes (see its own `@param`), and `frmtmb.learn`'s families
#' declare `loglik_row` and `loglik_group` alongside a per-subject
#' `unit`. Core must not print a sentence denying a factorization that
#' a shipped extension declares, so the unit is quoted for the question
#' it does answer and labelled with it.
#'
#' @noRd
structure_generic <- function(fam, what) {
  st <- fam_structure(fam)
  lead <- paste0(what, " is not available for a '", fam[["family"]],
                 "' family: ")
  # A structure with no `loglik` is a pure capability declaration on a
  # family whose likelihood IS rowwise (lca(), mixture() without
  # groups). There is nothing to say about its likelihood at all.
  if (is.null(st[["loglik"]])) {
    return(paste0(lead, "the family declares it unsupported and gives ",
                  "no reason of its own"))
  }
  paste0(lead, "the family replaces the rowwise likelihood with one the ",
         "core evaluates whole, and it has not declared this capability. ",
         "Its own unit for leaving data out is ", structure_unit(st))
}

#' The unit a structured family declares for LEAVING DATA OUT, for the
#' core messages that have to name it.
#'
#' Not a factorization: `frmtmb_structure(unit =)` documents the two as
#' different questions, and a family may declare a per-row `loglik_row`
#' and still leave out nothing smaller than a subject. Callers must
#' label it as what it is; `structure_generic()` does.
#'
#' @noRd
structure_unit <- function(st) {
  st[["unit"]] %||% "one it has not named"
}

#' Everything a structured family may refuse or warn about at fit time,
#' once the starting values are resolved and before the optimizer.
#'
#' The three fitting options are capability flags: all three integrate
#' something out with a Laplace approximation about a single inner mode,
#' which a structured likelihood either has no definition for or has
#' several of. `check_fit` is the other half - not an option the
#' structure cannot answer, but a START it can answer only badly.
#'
#' @noRd
check_structure_fit <- function(spec, frame, template, REML, quadrature,
                                control) {
  for (resp in spec$responses) {
    fam <- resp$family
    st <- fam_structure(fam)
    if (is.null(st)) next
    if (isTRUE(REML)) {
      structure_gate(st, "reml", structure_generic(fam, "REML = TRUE"))
    }
    if (isTRUE(quadrature)) {
      # a refusal of the quadrature rule, which a default quantile_elf()
      # fit reads to fall back to the Laplace approximation
      tryCatch(structure_gate(st, "quadrature",
                              structure_generic(fam, "quadrature = TRUE")),
               error = function(e) frm_stop(e, class = "frmtmb_quad_refused"))
    }
    if (isTRUE(control$profile)) {
      structure_gate(st, "profile",
                     structure_generic(fam,
                                       "frmtmb_control(profile = TRUE)"))
    }
    if (!is.null(st[["check_fit"]])) st[["check_fit"]](resp, frame, template)
  }
  invisible(NULL)
}

#' Refuse a capability in the family's own words.
#'
#' `context` names the call site when one flag is refused for two
#' different reasons (`re_formula` in `predict()` and in `simulate()`);
#' the bare flag name is the fallback, and `generic` the fallback for a
#' family that declared the refusal without explaining it.
#'
#' @noRd
structure_gate <- function(st, flag, generic, context = NULL) {
  if (structure_allows(st, flag)) return(invisible(NULL))
  ref <- st[["refusals"]]
  msg <- NULL
  if (!is.null(context)) msg <- ref[[paste0(flag, ".", context)]]
  msg <- msg %||% ref[[flag]] %||% generic
  frm_stop(msg, call. = FALSE, package = frm_family_package(st))
}

# ------------------------------------------ frame-check contributor seam
#
# Some refusals can only be stated once the design matrices exist:
# valid_y() runs before the predictors are built, and
# frmtmb_structure(check_frame =) is reached through a family, so a
# feature that is not a family has no way in. This registry is that way
# in. The core consults it at one point of frame assembly, just before
# the per-family check_frame slots run.
#
# A registry rather than a generic: at that point of assembly no object
# belongs to the extension, so a generic would need a class invented for
# it to dispatch on. Registration order is kept and every check runs.
# Contributions are append-only, which is the only safe direction when
# any one check can stop the fit; the one exception is the same check
# registered again (a reload runs .onLoad() twice), which replaces its
# own entry so that it does not run twice per fit. Only a provably same
# check is merged (registration_key()); anything in doubt is kept, since
# a duplicate runs twice and a wrong merge drops a refusal in silence.

frmtmb_frame_checks <- new.env(parent = emptyenv())
frmtmb_frame_checks$fns <- list()

#' Check an assembled model frame from another package
#'
#' Registers a function that frmtmb calls on every model frame it
#' assembles, after the response and the design matrices are built and
#' before the objective is taped. A package that adds model syntax of
#' its own uses this to refuse a data problem that only the assembled
#' frame can show. Register from the contributing package's `.onLoad()`.
#'
#' A registration replaces an earlier one, and the check then runs once,
#' only when the two are provably the same: the same function object, or
#' functions with the same code whose environments, from the function's
#' own up to the first namespace, global, base or empty environment, held
#' the same values at registration, none of them an environment or an
#' external pointer, and none of those environments carrying a name of
#' its own (`attr(e, "name")`, an `attach()`ed one). Every other
#' registration is kept and runs, a duplicate being harmless where a
#' wrong merge would drop a check: closures that one factory, or a factory
#' inside a factory, made for different values; closures over two
#' environments or two pointers, even with equal contents; and a closure
#' that captured a different library path, as `pkgload::load_all()` after
#' `library()` passes.
#'
#' On a reload of the registering package, a function defined at the top
#' level of its namespace, and an anonymous closure that its `.onLoad()`
#' passes straight to this function, merge with their earlier
#' registration. A closure that `.onLoad()` first binds to a name
#' (`check <- function(spec, frame) ...`), or that sits in a frame
#' holding a formula or another value that carries an environment, is
#' added again on each reload and then runs once more per fit.
#'
#' The check is called as `fn(spec, frame)` and its return value is
#' discarded. To refuse a model, call `stop()` with a message that says
#' what is wrong and what the user can do instead. A check with nothing
#' to say returns without error. The frame is a read-only view: a check
#' must not try to change the model.
#'
#' `frame` is a named list. These elements are the contract:
#'
#' \describe{
#'   \item{`spec`}{The parsed model specification, the same object the
#'     first argument carries.}
#'   \item{`n_obs`}{Number of observations.}
#'   \item{`y`}{The response, already coerced.}
#'   \item{`y_levels`}{Response levels for a categorical family, else
#'     `NULL`.}
#'   \item{`aterm_values`}{Values of the addition terms, by response.}
#'   \item{`data_frame`}{The model frame, one row per observation.}
#'   \item{`linpred`}{`function(resp_name, dpar)` giving the linear
#'     predictor of one distributional or nonlinear parameter, or `NULL`
#'     when there is none. Elements `X` and `Z` are its fixed and random
#'     design matrices. Use this accessor. The key format of the
#'     `linpreds` list itself is internal and can change.}
#' }
#'
#' Other elements of `frame` are internal assembly structures. They are
#' present, but they are not part of the contract.
#'
#' @param fn A function of two arguments, the model specification and
#'   the assembled frame.
#' @return `NULL`, invisibly. Called for the registration.
#' @seealso [frmtmb_structure()] for the family-side protocol,
#'   [frmtmb_register_aterm()] and [frmtmb_register_compat()] for the
#'   other two registries, and [frmtmb-extension-api] for the
#'   accessors an extension may use
#' @examples
#' # the shape of a check: refuse what only the assembled frame shows
#' check_not_constant <- function(spec, frame) {
#'   if (length(unique(frame$y)) == 1L) {
#'     stop("The response takes one value, so nothing can be estimated.",
#'          call. = FALSE)
#'   }
#' }
#'
#' # a registration lasts for the session, so it belongs in the
#' # contributing package's .onLoad(), not in a script
#' \dontrun{
#' frmtmb_register_frame_check(check_not_constant)
#' }
#' @export
frmtmb_register_frame_check <- function(fn) {
  if (!is.function(fn)) {
    frm_stop("frmtmb_register_frame_check(fn =) must be a function, not ",
             class(fn)[1L], ".", call. = FALSE)
  }
  if (length(formals(fn)) < 2L) {
    frm_stop("frmtmb_register_frame_check(fn =) must take two arguments, ",
             "the model specification and the assembled frame.", call. = FALSE)
  }
  frmtmb_frame_checks$fns <- register_once(frmtmb_frame_checks$fns, fn)
  invisible(NULL)
}

#' Run every registered frame check.
#'
#' @noRd
run_frame_checks <- function(spec, frame) {
  for (fn in frmtmb_frame_checks$fns) fn(spec, frame)
  invisible(NULL)
}
