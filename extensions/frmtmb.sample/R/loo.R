# Leave-one-out cross-validation and the pointwise log-likelihood behind
# it, for frm_sample() draws. The statistical content of the brmsfit
# post-processing surface: everything here is a function of the
# ndraws x nobs matrix log_lik() returns.

#' Chain membership of each row of the draws matrix.
#'
#' `frm_sample()` stacks the chains with `rbind` in chain order, so the
#' chain identifier `loo::relative_eff()` wants is a `rep(each =)` over
#' the per-chain draw count. It is only meaningful for the WHOLE matrix:
#' a thinned subsample no longer has the autocorrelation structure the
#' relative efficiency estimates.
#'
#' A draws object with no `stanfit` behind it counts as one chain; see
#' `draws_nchains()`.
#'
#' @noRd
draws_chain_id <- function(x) {
  nc <- draws_nchains(x)
  n <- nrow(x$draws)
  if (nc <= 1L || n %% nc != 0L) return(rep(1L, n))
  rep(seq_len(nc), each = n %/% nc)
}

#' The number of chains behind a draws object, 1 when it has no
#' `stanfit`.
#'
#' `x$stanfit@sim$chains %||% 1L` cannot guard a `NULL` `stanfit`,
#' because `@` on `NULL` is an error and never reaches `%||%`. Such an
#' object is what a test builds when it wants chosen parameter vectors
#' without a sampler, and `nchains()`, `summary()`, `as_draws_*()`,
#' `VarCorr()` and every other reader of the chain count died on it.
#' Every such read goes through here.
#'
#' @noRd
draws_nchains <- function(x) {
  sf <- x$stanfit
  if (is.null(sf)) return(1L)
  as.integer(sf@sim$chains %||% 1L)
}

#' Refuse draws that do not carry the random effects.
#'
#' `frm_sample(laplace = TRUE)` marginalizes the inner parameters, so
#' the draws hold only the outer ones. Every quantity in this file is
#' CONDITIONAL on a draw's own `b` (brms's convention, and the only one
#' available when the sampler visits `b` itself), so there is nothing to
#' condition on.
#'
#' It asks whether anything was integrated out, not whether the model
#' has group-level blocks: the `mi()` values are integrated too, and a
#' model with no block but an `mi()` term passed the old check (it
#' reached `log_lik()`'s own `mi()` refusal instead).
#'
#' @noRd
draws_require_b <- function(x, what) {
  if (!draws_is_laplace(x)) return(invisible(NULL))
  frm_stop(draws_caller(what), " needs draws of the random effects, and ",
           "these draws come from frm_sample(laplace = TRUE), which ",
           "integrates them out instead of sampling them. The pointwise ",
           "log-density (log_lik()) is the one CONDITIONAL on each draw's ",
           "own group-level values, so there is nothing left to condition ",
           "on. Sample without laplace = TRUE", call. = FALSE)
}

#' Refuse the likelihoods that do not factor into one term per row.
#'
#' The columns of a `log_lik()` matrix are observations, and every
#' consumer of it (`loo()`, `waic()`, PSIS) leaves ONE of them out. A
#' likelihood whose smallest independent unit is a group (a residual
#' COVARIANCE block, a hidden-Markov sequence, a group-level latent
#' class) has no such column: dropping one row of a sequence is not a
#' model refit anyone asked for. brms has no families in this position,
#' so there is no convention to follow and the honest answer is to say
#' so rather than to hand back a matrix whose leave-one-out meaning is
#' undefined.
#'
#' A residual covariance term (`ar(cov = TRUE)`, `cosy()`, `unstr()`,
#' `fcor()`, frmtmb.spatial's `sar()`) is not refused either: brms gives
#' each of its rows the leave-one-out conditional density given the rest
#' of its group, and so does `draws_row_loglik()`.
#'
#' @noRd
draws_loglik_factors <- function(fit, what) {
  # [[ ]] throughout: `$` partial-matches, and a frame field that gains
  # a longer sibling name would silently change which structure is read
  frame <- fit$frame
  for (r in names(fit$spec$responses)) {
    # a structure that supplies its own `loglik` is exactly the one
    # whose density replaces the rowwise product, and it names its own
    # smallest independent unit; a structure that declares capabilities
    # and nothing else leaves the columns of the matrix well defined
    # `structure` and its `unit` field are documented parts of the
    # frmtmb_structure() protocol, so they are read directly rather
    # than through core's one-line accessors
    st <- fit$spec$responses[[r]]$family[["structure"]]
    # A structure that FACTORIZES its likelihood has columns after all,
    # at the granularity it declares, and the matrix is built from that
    # slot instead. What is still refused is a structure supplying one
    # number for the whole response and nothing finer.
    if (!is.null(st[["loglik"]]) &&
          (!is.null(st[["loglik_row"]]) ||
             !is.null(st[["loglik_group"]]))) {
      if (length(fit$spec$responses) > 1L) {
        frm_stop(what, " cannot put the '",
                 fit$spec$responses[[r]]$family[["family"]],
                 "' family's own pieces in the same column as another ",
                 "response's rows: they are not quantities of the same ",
                 "thing, so they do not add up. Fit the responses one at a ",
                 "time", call. = FALSE)
      }
      next
    }
    unit <- if (!is.null(st[["loglik"]])) {
      st[["unit"]] %||% "a group the likelihood does not factor within"
    } else {
      next
    }
    frm_stop(what, " needs a likelihood that factors into one term per ",
             "observation, and the response '", r, "' does not: its ",
             "smallest independent unit is ", unit, ", so a column of the ",
             "matrix would be a GROUP and leaving one out would drop a ",
             "whole sequence. brms has no family in this position, so ",
             "there is no leave-one-out convention to follow. Compare ",
             "these models with AIC() on the ML fits, or with ",
             "frm_bootstrap()", call. = FALSE)
  }
  if (length(frame[["mi_map"]] %||% list())) {
    frm_stop(what, " is not defined for a model with in-model imputation ",
             "(mi() / me()): a row whose response or predictor is latent ",
             "contributes the density of a PARAMETER as well as of an ",
             "observation, so its column would not be the observation's ",
             "own likelihood and leaving it out would not leave out the ",
             "latent value. Fit the completed data with frm_multiple() and ",
             "compare with AIC(), or use frm_bootstrap()", call. = FALSE)
  }
  invisible(NULL)
}

#' The per-observation conditional log-density at ONE parameter vector.
#'
#' Runs the same composition the objective runs (`row_lpdf()` for the
#' family density with `cens()` and `trunc()` folded in, then the case
#' weights), on numeric dpar values instead of on the tape.
#'
#' @noRd
draws_row_loglik <- function(fit, resp) {
  frame <- fit$frame
  rspecs <- fit$spec$responses
  # brms's cov = FALSE ARMA moves mu to the one-step conditional mean
  # before any density is taken, which is where the taped objective
  # applies it too. Called unconditionally: it is a no-op on every other
  # model, and a branch here would be a second place to keep in step.
  dpv <- arma_cond_dpars(fit, with_cs_offsets(fit, NULL, eval_dpars(fit)))
  n <- frame[["n_obs"]]
  if (isTRUE(fit$spec$rescor) && length(resp) != 1L) {
    # the joint likelihood contributes ONE K-variate density per row
    # (normal, or Student-t with one shared nu), so the columns still
    # index observations; this is brms's log_lik for a set_rescor(TRUE)
    # model, over every response or over the ones `resp` names. ONE
    # response is its own margin, the family's density below, as brms
    # computes it; this branch used to answer that with the joint
    # density of all of them
    return(rescor_row_loglik(fit, dpv, resp))
  }
  use <- resp %||% names(rspecs)
  cond <- arma_cond_resp(fit)
  # a response fitted on its own rows under subset() has one column per
  # row of ITS OWN; log_lik() lets such a model through only with resp
  if (length(use) == 1L) n <- NROW(frame[["y"]][[use]])
  out <- numeric(n)
  for (r in use) {
    av <- frame[["aterm_values"]][[r]]
    fam <- rspecs[[r]]$family
    yv <- frame[["y"]][[r]]
    ac <- (frame[["autocor"]] %||% list())[[r]]
    if (!is.null(ac) && !r %in% cond) {
      # a residual covariance term: brms's leave-one-out conditional of
      # each row given the rest of its group; the frame refused weights
      # and every addition term that would reshape a row
      out <- out + frmtmb::autocor_row_loglik(fit, dpv, r)
      next
    }
    st <- rspecs[[r]]$family[["structure"]]
    if (!is.null(st[["loglik"]])) {
      # The family's own factorization, at the COARSEST granularity it
      # declares. A leave-one-out column has to be something the model
      # could have been fitted without, and a family that groups its
      # likelihood is telling us its rows are not that: `rw_delta` has
      # a per-trial conditional density and still cannot lose a trial,
      # because every later trial's value depends on it. Where only
      # rows are declared, the rows are the units.
      f <- st[["loglik_group"]] %||% st[["loglik_row"]]
      v <- f(yv, dpv[[r]], av, av[["weights"]] %||% 1,
             frame_block_of(frame, r), fit_extras(fit, r))
      return(structure(as.numeric(v), names = NULL,
                       unit = if (!is.null(st[["loglik_group"]])) {
                         st[["unit"]] %||% "a group"
                       } else "an observation"))
    }
    # a multivariate model's family extras (ordinal thresholds) are
    # namespaced by response; this gives the density its own block. A
    # column is a reported density, so it is the exact one: -Inf for a
    # gen_extreme_value() row outside its support, where the fitted
    # objective has a finite barrier
    ll <- row_lpdf(fam, yv, yv, dpv[[r]], av, fit_extras(fit, r),
                   exact = TRUE)
    out <- out + (av[["weights"]] %||% 1) * as.numeric(ll)
  }
  out
}

#' Pointwise log-likelihood of posterior draws
#'
#' The `ndraws x nobs` matrix of per-observation log-densities, each row
#' evaluated at one draw's own parameter vector. Every leave-one-out and
#' information-criterion quantity in this package is a function of this
#' matrix, and [frmtmb::loo()], [frmtmb::waic()] and `loo::psis()` take it directly.
#'
#' @section What is conditioned on:
#' The density is CONDITIONAL on the draw's own group-level values:
#' `frm_sample()` samples `b` alongside everything else, so each row of
#' the draws matrix is a complete parameter vector and no integration is
#' left to do. This is exactly brms's convention, where the Stan model
#' also samples the group-level parameters. The consequence is worth
#' stating plainly: `loo()` on such a matrix is leave-one-OBSERVATION-out
#' with the groups held fixed, not leave-one-group-out, and for a model
#' with few observations per group the two differ.
#'
#' Addition terms enter exactly as they enter the fitted objective,
#' because they enter through the same code: `cens()` replaces a row's
#' density by the matching CDF difference, `trunc()` divides by the
#' window mass, `weights()` multiplies the row's contribution, and
#' `trials()` is the family's own argument. brms composes them in the
#' same order (`log_lik_censor()`, `log_lik_truncate()`,
#' `log_lik_weight()`).
#'
#' @section Autocorrelation, and what a row conditions on:
#' brms's default `cov = FALSE` form of `ar()`, `ma()` and `arma()`
#' ([frmtmb::frmtmb-autocor]) has a column per observation, and it is
#' the column brms's own `log_lik()` returns. A row's `mu` is the
#' one-step conditional mean: the linear predictor plus a regression on
#' the OBSERVED earlier residuals of that row's group. A group starts
#' with no residuals behind it, so lag `i` first reaches the row at
#' within-group position `i + 1`: the FIRST row of each group takes the
#' unshifted mean, a row at position `k` carries only the lags up to
#' `k - 1`, and from position `max(p, q) + 1` on a row carries all of
#' them. Only the first row is unshifted, at every order. So the density
#' of row `t` is conditional on `y` at the rows before it, and the
#' columns multiply to the whole likelihood exactly as they do for an
#' independent model.
#'
#' Say what that makes the leave-one-out quantity. PSIS-LOO over these
#' columns leaves out one CONDITIONAL density, the density of `y_t`
#' given the observed past, and not the series: the retained columns
#' still read `y_t` through their own lagged residuals, so it is not a
#' forecast of an unseen point and it is not leave-one-group-out
#' either. It is brms's number, computed the way brms computes it, and
#' it answers "how well does the one-step-ahead density fit this row"
#' rather than "how well would the model predict a held-out series".
#' For the latter, refit without the held-out group.
#'
#' @section Residual covariance terms:
#' A residual covariance term (`cov = TRUE`, `cosy()`, `unstr()`,
#' `fcor()`, and frmtmb.spatial's `sar()`) makes the residuals of a
#' group one joint draw, so a row has no density of its own. A column
#' is then brms's leave-one-out conditional density: the density of the
#' row given the other rows of its group at the draw's parameters,
#' normal with precision \eqn{Q_{ii}} around
#' \eqn{y_i - (Qe)_i / Q_{ii}}, or for `student()` the conditional t,
#' after the loo package's vignette on non-factorized models
#' ([frmtmb::frmtmb-autocor], "The pointwise log-density"). The values
#' are brms's `log_lik()`, and they do NOT sum to the log-likelihood:
#' each conditions on the rest of its group. The cost per draw is one
#' small inverse per pattern of time points for the `ar()` family, and
#' the nonzeros of the weights matrix for `sar()`; brms inverts a dense
#' covariance over each group per draw.
#'
#' A group that skips a time point inside its range differs from brms
#' under `ar()`, `ma()` and `arma()`: frmtmb reads the lag from the time
#' levels and brms from the position within the group, so the two fit
#' different models there and their columns differ. In a measured case
#' with one such group (22 rows, 3 draws), the largest difference over
#' the matrix was 17 percent of brms's largest value, and on the rows of
#' the groups without a gap the two agreed to 8e-16.
#' `cosy()` has one correlation for every pair and brms's `unstr()`
#' reads the time levels too, so those agree with gaps.
#'
#' @section Multivariate models:
#' With `set_rescor(TRUE)` a column is the joint density of the row's
#' response VECTOR, so the matrix keeps one column per observation.
#' `resp` naming several responses gives the joint density of those
#' responses, and naming one gives that response's own marginal density
#' (the normal, or for `student()` the t with the shared `nu`), as
#' brms's `log_lik(resp =)` computes them. `combine = FALSE` has nothing
#' to combine there and returns the same matrix, as in brms.
#' Without `rescor`, the responses are independent given the predictors
#' and the default sums their log-densities per row; pass `resp` to get
#' one response's contribution alone, or `combine = FALSE` to get every
#' response's matrix as one layer of an array, as brms does.
#'
#' @section Likelihoods with no per-observation column:
#' A model whose smallest independent unit is a group has no
#' per-observation column to leave out, and this refuses rather than
#' inventing one: a `frmtmb.latent::hmm()` sequence, and a group-level
#' mixture (`mixture(groups = )`).
#' An `frmtmb.latent::lca()` subject is one row, so its column is well defined and is
#' not refused. In-model imputation (`mi()`, `me()`) is refused for the
#' same kind of reason: a latent value is a parameter, not an
#' observation. Use `AIC()` on the maximum-likelihood fits or
#' [frmtmb::frm_bootstrap()] for those.
#'
#' A family that declares how its likelihood factorizes
#' (`frmtmb::frmtmb_structure(loglik_group = )` or `(loglik_row = )`) is
#' not in that position and is not refused. Its columns are the pieces
#' it declares, at the COARSEST granularity it gives: a family that
#' groups its likelihood is saying that its rows are not independently
#' droppable, which is exactly the question a leave-one-out column asks.
#' The matrix then carries `attr(x, "unit")` naming what a column is.
#' `loo::loo.matrix()` never sees that attribute and its printout says
#' only "Computed from N by K log-likelihood matrix", which reads
#' exactly like a per-observation one, so [loo()], [waic()] and
#' `psis()` emit a message naming the unit and the column count when
#' they are handed such a matrix. The elpd is then leave-one-UNIT-out,
#' and the number itself carries no mark of that.
#'
#' @param object A `frmtmb_draws` from [frm_sample()].
#' @param newdata,re_formula Accepted in brms's own second and third
#'   positions and refused: see *What is conditioned on*. The refusal
#'   names the reason and the replacement. One `newdata` is accepted:
#'   data that holds exactly the rows the model was fitted on, such as
#'   `x$data` (the fit's model frame) or the data the model was fitted
#'   to when no row was dropped. Those are the rows this matrix is
#'   for, so the result is the matrix without `newdata`, which is what
#'   brms computes there too. Every variable the model reads must be in
#'   it, with its fitted value. A subset of the fitted rows, such as
#'   `x$data[1:10, ]`, gives the columns of those rows, in newdata's
#'   order, as brms gives their pointwise values: a row is placed by its
#'   row name when that names a fitted row with its values, and
#'   otherwise on a fitted row with the same value of every variable the
#'   model reads (a tibble has no row names). A row that equals no
#'   fitted row is refused. A subset is refused, with the reason,
#'   on a model with an autocorrelation term, a `me()` or `mi()` term,
#'   responses fitted on different rows under `subset()`, or a family
#'   whose column is a group: there brms's answer on a subset is not
#'   the fitted column (an `ar()` row reads its neighbors in newdata).
#' @param ndraws Number of draws to use, evenly spaced through the
#'   matrix (default: all of them).
#' @param draw_ids The draws to use, by row index, instead of the
#'   evenly spaced subsample `ndraws` takes. Give one or the other.
#' @param resp For a multivariate model, the responses whose density to
#'   report: the default is every response, summed without `rescor` and
#'   joint with it (see *Multivariate models*).
#' @param pointwise,combine,add_point_estimate,cores brms's slots, in
#'   brms's positions. `pointwise = TRUE` (brms's function of one
#'   observation) and `add_point_estimate = TRUE` are refused by name.
#'   `combine = FALSE` on a multivariate model without `rescor` gives
#'   brms's draws x observations x responses array, one layer per
#'   response, named as brms names the responses; on a univariate model,
#'   on one response and on a `set_rescor(TRUE)` model there is nothing
#'   to combine, and it gives the matrix. `cores` is accepted and
#'   unused, because the matrix is built in this process.
#' @param point_estimate,ndraws_point_estimate brms's arguments:
#'   collapse the draws to their `"mean"` or `"median"` first and use
#'   that one parameter vector, repeated `ndraws_point_estimate` times.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A numeric matrix with one row per draw and one column per
#'   observation (the rows the model was fitted on, or the rows of
#'   `newdata` that is a subset of them); with `combine = FALSE` on a
#'   multivariate model without `rescor`, an array with one layer per
#'   response. A cell is `-Inf` where a draw gives the row no
#'   probability, and then the method warns, as brms 2.24.0 does.
#' @seealso [frmtmb::loo()], [frmtmb::waic()], [frmtmb::bayes_R2()]
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(9)
#'   dd <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
#'   dd$y <- rnorm(60, 1 + 0.5 * dd$x + rnorm(6, 0, 0.5)[dd$g], 1)
#'   fit <- frm(bf(y ~ x + (1 | g)), family = gaussian(), data = dd)
#'   ds <- frm_sample(fit, chains = 1, iter = 500, refresh = 0)
#'
#'   ll <- log_lik(ds)
#'   dim(ll)
#'   # the column means are the per-observation expected log-densities
#'   head(colMeans(ll))
#' }
#' }
#' @name sample-log_lik
NULL

# The generic is frmtmb's, re-exported by R/reexports.R. It used to be
# defined here, which left `log_lik(fit)` on a maximum-likelihood fit
# with no method at all: frmtmb had no generic of the name, so a user
# who had not sampled got "could not find function" rather than the
# refusal loo() and waic() give. frmtmb now defines the generic and the
# frmtmb_fit refusal, and this package registers its frmtmb_draws method
# on that one, which is the rule R/reexports.R states.

#' @rdname sample-log_lik
#' @exportS3Method rstantools::log_lik
#' @export
log_lik.frmtmb_draws <- function(object, newdata = NULL,
                                 re_formula = arg_unset(),
                                 resp = NULL, ndraws = NULL,
                                 draw_ids = NULL, pointwise = FALSE,
                                 combine = TRUE,
                                 add_point_estimate = FALSE,
                                 cores = NULL, point_estimate = NULL,
                                 ndraws_point_estimate = 1, ...) {
  resp <- draws_resp_read(object, resp)
  object <- draws_at_point_estimate(object, point_estimate,
                                    ndraws_point_estimate)
  # brms's remaining slots, so a positional brms call is answered or
  # refused rather than landing in `...`, where log_lik(ds, NULL, NULL,
  # NULL, NULL, NULL, TRUE) used to return the matrix brms would not
  frm_check_dots(...)
  check_flag(pointwise, "pointwise")
  check_flag(combine, "combine")
  check_flag(add_point_estimate, "add_point_estimate")
  if (pointwise) {
    frm_stop("log_lik(pointwise = TRUE) is not supported: brms returns a ",
             "function of one observation for loo's memory-saving path, and ",
             "this method builds the whole matrix. Drop the argument",
             call. = FALSE)
  }
  if (add_point_estimate) {
    frm_stop("log_lik(add_point_estimate = TRUE) is not supported: brms ",
             "attaches a point estimate for loo_subsample(), which this ",
             "package does not provide", call. = FALSE)
  }
  # posterior_epred(newdata =) answers for every model, and
  # posterior_predict(newdata =) except where a family draws through its own
  # simulator
  alt <- paste0("Use posterior_epred(newdata =) or posterior_predict(",
                "newdata =) for a quantity on other rows")
  # the fitted rows, given as newdata, are the rows this answers, and
  # they are what brms's log_lik(newdata = fit$data) evaluates; a subset
  # of them is those rows' columns
  if (draws_newdata_is_fitted(object, newdata)) newdata <- NULL
  cols <- NULL
  why <- NULL
  if (!is.null(newdata)) {
    cols <- draws_newdata_rows(object, newdata)
    if (is.character(cols)) {
      why <- cols
      cols <- NULL
    } else {
      newdata <- NULL
    }
  }
  if (!is.null(newdata)) {
    fb <- draws_base_fit(object)
    if (any(vapply(names(fb$spec$responses), function(r) {
      draws_pp_refuses_newdata(fb, r)
    }, NA))) {
      alt <- paste0("Use posterior_epred(newdata =) for a quantity on ",
                    "other rows; posterior_predict(newdata =) is ",
                    "refused for this model too, since its draws are ",
                    "structured")
    }
  }
  draws_refuse_newdata(
    newdata, re_formula, arg_unset(), "log_lik()",
    "The pointwise log-density runs the fitted objective's own ",
    "composition over the assembled frame, which is what carries the ",
    "response, the addition terms (cens(), trunc(), weights(), ",
    "trials()) and the case weights, for the rows the model was ",
    "fitted on; newdata supplies none of them. The density is also ",
    "CONDITIONAL on each draw's own group-level values, which is what ",
    "re_formula would remove. ", alt, ".",
    if (!is.null(newdata)) draws_fitted_rows_note, draws_subset_note(why))
  fit <- draws_base_fit(object)
  draws_require_b(object, "log_lik()")
  draws_loglik_factors(fit, "log_lik()")
  # brms's validate_resp(): an empty `resp` is every response. On a
  # multivariate model a name is read as the other methods read it:
  # either spelling (brms's `ya` for `y_a`), each response once, which
  # also keeps a repeated name from asking for the density of a
  # singular correlation matrix
  if (!length(resp)) resp <- NULL
  if (!is.null(resp) && length(fit$spec$responses) > 1L) {
    resp <- draws_resp_set(fit, resp)
  }
  # without rescor brms's combine = FALSE stacks one matrix per response,
  # draws x observations x responses; a set_rescor(TRUE) model has
  # nothing to combine: a column is the joint density of the row, and
  # brms returns that matrix either way
  split <- !combine && length(fit$spec$responses) > 1L &&
    length(resp) != 1L && !isTRUE(fit$spec$rescor)
  # subset(): the responses are fitted on different rows, so their
  # columns do not line up to be summed or stacked; brms asks for one
  subset_resp_check(fit, resp, "log_lik()")
  if (!is.null(resp) && !all(resp %in% names(fit$spec$responses))) {
    frm_stop("log_lik(resp = \"", paste(resp, collapse = "\", \""),
             "\") names no response of this ",
             "model; it has ",
             paste(names(fit$spec$responses), collapse = ", "),
             call. = FALSE)
  }
  idx <- draws_index(object)
  rows <- draws_subsample(object, ndraws, draw_ids)
  if (split) {
    want <- resp %||% names(fit$spec$responses)
    layers <- lapply(want, function(r) {
      draws_loglik_matrix(object, rows, idx, r, cols)
    })
    draws_warn_infinite(layers)
    return(draws_resp_stack(fit, want, layers, "log_lik()"))
  }
  out <- draws_loglik_matrix(object, rows, idx, resp, cols)
  draws_warn_infinite(list(out))
  attr(out, "chain_id") <- if (identical(rows, seq_len(nrow(object$draws)))) {
    draws_chain_id(object)
  }
  unit <- attr(out, "unit")
  attr(out, "unit") <- NULL
  # what a column IS, when it is not an observation. Carried on the
  # matrix rather than left to the reader to infer from its width,
  # because loo() will happily leave out a column of any meaning.
  if (!is.null(unit) && !identical(unit, "an observation")) {
    attr(out, "unit") <- unit
  }
  out
}

#' brms 2.24.0's warning (#1899) where a `log_lik()` matrix in `mats`
#' holds an infinite cell, which a caller would otherwise meet only as
#' the error of `loo()` and the other estimators (`loo_check_finite()`).
#' The text is brms's.
#'
#' @noRd
draws_warn_infinite <- function(mats) {
  if (any(vapply(mats, function(m) any(is.infinite(m)), NA))) {
    frm_warning("Infinite values were found in the log-likelihood. Most ",
                "commonly\nthis happens in truncated or censored models ",
                "when the bounds\ncontain no probability mass under some ",
                "posterior draws.", call. = FALSE,
                class = "frmtmb_loglik_infinite")
  }
  invisible(NULL)
}

#' The draws x columns matrix of `log_lik()` for the draws `rows` and the
#' responses `resp`, cut to the fitted rows `cols` (`NULL`: all), with
#' the family's unit as the `unit` attribute.
#'
#' @noRd
draws_loglik_matrix <- function(object, rows, idx, resp, cols) {
  out <- NULL
  unit <- NULL
  # core warns per draw when a residual term's density takes its dense
  # route; one warning per call says it, 4000 would bury it
  seen <- new.env(parent = emptyenv())
  seen$warned <- FALSE
  once <- function(w) {
    if (seen$warned) invokeRestart("muffleWarning")
    seen$warned <- TRUE
  }
  for (k in seq_along(rows)) {
    v <- withCallingHandlers(
      draws_row_loglik(draws_fit_at(object, rows[k], idx), resp),
      frmtmb_autocor_dense_fallback = once)
    if (is.null(out)) {
      # brms's dimnames, list(NULL, NULL) and not none
      out <- matrix(NA_real_, length(rows), length(v),
                    dimnames = list(NULL, NULL))
      unit <- attr(v, "unit")
    }
    out[k, ] <- v
  }
  if (!is.null(cols)) out <- out[, cols, drop = FALSE]
  attr(out, "unit") <- unit
  out
}

#' @rdname sample-log_lik
#' @details `logLik()` of draws is `log_lik()`, as brms's `logLik()` of a
#'   fit is: the draws by observations matrix, not stats' `logLik`
#'   object, which describes one parameter vector.
#' @export
logLik.frmtmb_draws <- function(object, newdata = NULL, re_formula = NULL,
                                resp = NULL, ndraws = NULL, draw_ids = NULL,
                                pointwise = FALSE, combine = TRUE,
                                cores = NULL, ...) {
  resp <- draws_resp_read(object, resp)
  # brms's logLik.brmsfit() slots, passed on whole; `re_formula = NULL`
  # is brms's default and what log_lik() conditions on
  log_lik(object, newdata = newdata, re_formula = re_formula, resp = resp,
          ndraws = ndraws, draw_ids = draw_ids, pointwise = pointwise,
          combine = combine, cores = cores, ...)
}

#' Approximate leave-one-out cross-validation
#'
#' `loo()` runs Pareto-smoothed importance-sampling LOO and `waic()` the
#' widely applicable information criterion, both on the [frmtmb::log_lik()]
#' matrix, by handing it to `loo::loo.matrix()` and `loo::waic.matrix()`
#' unchanged. The returned objects are the loo package's own, so
#' `print()` and `loo::pareto_k_table()` work on them directly.
#' `loo_compare()` computes the criterion for each draws object it is
#' given and ranks them; handed criteria instead of draws, it is
#' `loo::loo_compare()` itself. `psis()` returns the smoothed importance
#' weights alone.
#'
#' `LOO()` and `WAIC()` are brms's deprecated capitalized spellings and
#' are defined only to name their replacements.
#'
#' @section A time series, and what is left out:
#' On a model with brms's default `cov = FALSE` `ar()`, `ma()` or
#' `arma()` term, a column of the [frmtmb::log_lik()] matrix is the
#' density of one row GIVEN THE OBSERVED EARLIER ROWS of its group, the
#' one-step-ahead density. That is what brms's `log_lik()` returns, so
#' this is brms's elpd. It also fixes what the estimate means: leaving
#' out column `t` leaves out one conditional density, not the series and
#' not the row's influence on its neighbors, because every retained
#' column still reads `y_t` through its own lagged residuals. Read it as
#' "how well the one-step density fits each row", and refit without a
#' group for a held-out-series answer. Under the `cov = TRUE` covariance
#' form a column is the row's density given the rest of its group,
#' before and after it, as brms's `log_lik()` gives it
#' ([sample-log_lik], "Residual covariance terms").
#'
#' @section Priors, and what these numbers mean:
#' These are posterior quantities, and they inherit the standing of the
#' draws they are computed from. Both of [frm_sample()]'s routes apply
#' brms's default priors, so these numbers are regularized the way brms
#' regularizes them unless the call opted out with `prior = "flat"`.
#' Under that opt-out the elpd is likelihood-shaped and unregularized:
#' expect Pareto k warnings for models with many group-level
#' parameters, because a flat prior leaves those to be identified by
#' the data alone,
#' and an influential observation then moves them a long way. The
#' maximum-likelihood answer to the same question is `AIC()` on the
#' fits, or [frmtmb::frm_bootstrap()].
#'
#' @section Relative efficiency:
#' `r_eff` defaults to `loo::relative_eff()` on the chain structure of
#' the draws, which is what brms does. A subset of the draws (`ndraws`,
#' `draw_ids`) no longer has that structure, so its relative efficiency
#' is taken on one chain, as brms takes it. The same rule gives the
#' weights of [psis()], the `loo_*()` functions and `pp_check()`'s
#' `loo_*` types.
#'
#' @section A log-likelihood that is not finite:
#' A cell of the [frmtmb::log_lik()] matrix is `-Inf` when a draw puts
#' an observation outside the support of the response's distribution,
#' for example a `gen_extreme_value()` row below the lower end of a
#' draw's support. A leave-one-out or WAIC estimate does not exist with
#' such a cell. `loo()`, `waic()`, `psis()`, the `loo_*()` functions and
#' `pp_check()`'s `loo_*` types then stop with an error of class
#' `frmtmb_loglik_not_finite` that gives the number of cells, draws and
#' observations. A `NaN` or `+Inf` cell stops them in the same way. brms
#' also stops there: its density is `NaN` outside a support, and the loo
#' package refuses `NaN`. [frmtmb::log_lik()] itself returns such a
#' matrix with brms 2.24.0's warning (class `frmtmb_loglik_infinite`),
#' so the estimators give the warning before the error, as brms's do.
#' Draws that [frm_sample()] makes put no observation outside its
#' support in practice; a draws object built or edited by hand can.
#'
#' @param x A `frmtmb_draws` from [frm_sample()], or (for
#'   `loo_compare()`) already-computed criteria.
#' @param ndraws,resp Passed to [frmtmb::log_lik()].
#' @param ... Further models: for `loo()` and `waic()` the draws
#'   objects given without a name, which brms compares in one call, and
#'   brms's named options, refused by name where they would change the
#'   answer (`newdata` other than the fitted rows or a subset of them,
#'   and the other arguments `log_lik()` refuses, `moment_match`,
#'   `reloo`), passed to `log_lik()` where it takes them (`newdata`,
#'   `draw_ids`), and passed on where they are the loo
#'   package's (`r_eff`, `save_psis`, `cores`). For `loo_compare()`,
#'   further models.
#' @return A `loo`, `waic`, `compare.loo` or `psis` object from the loo
#'   package; for several models, `loo()` and `waic()` give brms's list
#'   of them, `loos`, with their comparison `diffs` and brms's
#'   `ic_diffs__`, of class `frmtmb_loolist`.
#' @seealso [frmtmb::log_lik()], [frmtmb::bayes_R2()]
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     requireNamespace("loo", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(9)
#'   dd <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
#'   dd$y <- rnorm(60, 1 + 0.5 * dd$x + rnorm(6, 0, 0.5)[dd$g], 1)
#'
#'   # sample with priors: an elpd is a posterior quantity
#'   d1 <- frm_sample(bf(y ~ x + (1 | g)), family = gaussian(),
#'                    data = dd, chains = 1, iter = 500, refresh = 0)
#'   d2 <- frm_sample(bf(y ~ 1 + (1 | g)), family = gaussian(),
#'                    data = dd, chains = 1, iter = 500, refresh = 0)
#'   loo_compare(d1, d2)
#'   # brms's spelling of the same comparison
#'   loo(d1, d2)
#'   # the same thing, one step at a time
#'   loo_compare(loo(d1), loo(d2))
#' }
#' }
#' @name sample-loo
NULL

#' @rdname sample-loo
#' @param compare With several models, whether to add their comparison,
#'   `loo::loo_compare()` of the criteria, as brms does.
#' @param model_names With several models, their names; the default
#'   deparses the arguments, as brms does.
#' @exportS3Method loo::loo
#' @export
loo.frmtmb_draws <- function(x, ..., compare = TRUE, resp = NULL,
                             ndraws = NULL, model_names = NULL) {
  loo_criterion(x, list(...), substitute(list(...)), "loo", compare,
                resp, ndraws, model_names, substitute(x))
}


#' @rdname sample-loo
#' @exportS3Method loo::waic
#' @export
waic.frmtmb_draws <- function(x, ..., compare = TRUE, resp = NULL,
                              ndraws = NULL, model_names = NULL) {
  loo_criterion(x, list(...), substitute(list(...)), "waic", compare,
                resp, ndraws, model_names, substitute(x))
}

#' brms's `loo()` and `waic()`: one model gives the loo package's
#' object, several give a list of them and their comparison, which brms
#' calls a `loolist` (this package's class is `frmtmb_loolist`). Draws
#' passed without a name are models; a named argument is an option.
#'
#' The options are refused by name where the answer would otherwise
#' ignore them. `newdata` and the other arguments of `log_lik()` that
#' change the matrix are refused as `log_lik()` refuses them, unless
#' they hold brms's default value; `draw_ids` reaches `log_lik()`: brms
#' computes the criterion on `newdata`, and passing them on to
#' `loo::loo.matrix()` dropped them in silence (lane remeasure, R2).
#' `moment_match` and `reloo` improve brms's estimate by refitting,
#' which draws cannot do. `pointwise` is brms's memory-saving path to
#' the same estimate and `k_threshold` only matters with the two
#' refits, so both are accepted and change nothing.
#'
#' @noRd
loo_criterion <- function(x, dots, dots_expr, crit, compare, resp, ndraws,
                          model_names, x_expr) {
  what <- paste0(crit, "()")
  nms <- names(dots) %||% rep("", length(dots))
  is_model <- !nzchar(nms)
  bad <- which(is_model & !vapply(dots, inherits, NA, "frmtmb_draws"))
  if (length(bad)) {
    pa_refuse_unnamed(what, bad[1L] + 1L, dots[[bad[1L]]])
  }
  opts <- dots[!is_model]
  models <- c(list(x), dots[is_model])
  # brms's own default values ask for nothing log_lik() refuses, so a
  # call that spells them out is answered as one that leaves them out;
  # so does newdata that holds every model's fitted rows, and a subset
  # of them, which log_lik() answers with those rows' columns
  ll_args <- c("newdata", "re_formula", "re.form", draws_new_level_args,
               "nug")
  hit <- Filter(function(a) loo_arg_asks(models, a, opts[[a]], TRUE),
                intersect(names(opts), ll_args))
  if (length(hit)) {
    frm_stop(what, " cannot honor `", hit[1L], "`: the criterion is ",
             "computed from log_lik() of the draws, which takes the rows ",
             "the model was fitted on and refuses `", hit[1L], "`: its ",
             "pointwise density reads the assembled frame (the response, ",
             "the addition terms and the case weights), which newdata does ",
             "not supply. brms computes it on newdata; here, sample the ",
             "model on the data whose elpd you want.",
             if (identical(hit[1L], "newdata")) {
               c(draws_fitted_rows_note, loo_newdata_why(models, opts$newdata))
             },
             call. = FALSE)
  }
  for (a in intersect(names(opts), c("moment_match", "reloo"))) {
    check_flag(opts[[a]], a)
    if (opts[[a]]) {
      frm_stop(what, " cannot honor ", a, " = TRUE: brms refits the ",
               "model for the observations whose Pareto k is high, and ",
               "draws carry no Stan program to refit. Read the Pareto k ",
               "table of the result instead", call. = FALSE)
    }
  }
  if (!is.null(opts$pointwise)) check_flag(opts$pointwise, "pointwise")
  # the loo package's own arguments go on; the rest change nothing
  pass <- if (identical(crit, "loo")) c("r_eff", "save_psis", "cores")
  quiet <- c("pointwise", "k_threshold", "moment_match", "reloo",
             "moment_match_args", "reloo_args", "draw_ids", ll_args)
  unknown <- setdiff(names(opts), c(pass, quiet))
  if (length(unknown)) {
    frm_stop(what, " has no argument `", unknown[1L], "`", call. = FALSE)
  }
  check_flag(compare, "compare")
  one <- function(m) {
    # brms's use_stored: a criterion add_criterion() stored is returned
    # when the call asks for nothing else
    st <- if (!length(opts)) {
      draws_stored_criterion(m, crit, ndraws, resp)
    }
    if (!is.null(st)) return(st)
    ll <- loo_matrix(m, ndraws, resp, what, draw_ids = opts$draw_ids,
                     newdata = opts$newdata)
    po <- opts[intersect(names(opts), pass)]
    out <- if (identical(crit, "loo")) {
      if (is.null(po$r_eff)) po$r_eff <- loo_r_eff(ll, m)
      do.call(loo::loo.matrix, c(list(ll), po))
    } else {
      # waic needs no importance weights, so it needs no r_eff either
      loo::waic.matrix(ll)
    }
    # brms's `yhash`: loo::loo_compare() warns when two criteria were
    # computed on different responses. brms hashes them with digest;
    # the values themselves compare the same way
    fit <- draws_base_fit(m)
    # in frmtmb's spelling, as log_lik() read it, so `ya` and `y_a` hash
    # the same response
    rs <- if (length(fit$spec$responses) > 1L) {
      draws_resp_set(fit, resp)
    } else {
      resp %||% names(fit$spec$responses)
    }
    # brms hashes newdata's response; a subset's is the fitted one cut
    sub <- if (!is.null(opts$newdata) &&
                 !draws_newdata_is_fitted(m, opts$newdata)) {
      draws_newdata_rows(m, opts$newdata)
    }
    attr(out, "yhash") <- unname(lapply(rs, function(r) {
      y <- draws_observed_y(fit, r)
      if (!is.null(sub)) {
        y <- if (length(dim(y)) == 2L) y[sub, , drop = FALSE] else y[sub]
      }
      as.numeric(y)
    }))
    out
  }
  if (length(models) == 1L) return(one(x))
  n <- vapply(models, function(m) nobs(draws_base_fit(m)), 1)
  if (length(unique(n)) != 1L) {
    # brms's words
    frm_stop("Models have different number of observations.",
             call. = FALSE)
  }
  if (is.null(model_names)) {
    ex <- c(list(x_expr), as.list(dots_expr)[-1L][is_model])
    model_names <- vapply(ex, function(e) paste(deparse(e), collapse = ""),
                          "")
  } else if (!is.character(model_names) ||
               length(model_names) != length(models)) {
    frm_stop(what, ": `model_names` must name each of the ",
             length(models), " models", call. = FALSE)
  }
  loos <- lapply(models, one)
  for (i in seq_along(loos)) attr(loos[[i]], "model_name") <- model_names[i]
  names(loos) <- model_names
  out <- list(loos = loos)
  if (compare) {
    out$diffs <- loo::loo_compare(loos)
    out$ic_diffs__ <- loo_ic_diffs(loos)
  }
  structure(out, class = "frmtmb_loolist")
}

#' brms's `ic_diffs__`, the pairwise differences of the information
#' criterion (`looic` or `waic`, -2 times the elpd) and their standard
#' errors, model `i` minus model `j` for every pair, which brms keeps
#' "for backwards compatibility" beside the `loo_compare()` table.
#'
#' @noRd
loo_ic_diffs <- function(loos) {
  k <- length(loos)
  ic <- rownames(loos[[1L]]$estimates)[3L]
  col <- if (identical(ic, "looic")) "elpd_loo" else "elpd_waic"
  pts <- lapply(loos, function(l) l$pointwise[, col])
  out <- matrix(0, k * (k - 1L) / 2L, 2L)
  rn <- character(nrow(out))
  r <- 1L
  for (i in seq_len(k - 1L)) {
    for (j in (i + 1L):k) {
      d <- -2 * (pts[[i]] - pts[[j]])
      out[r, ] <- c(sum(d), sqrt(length(d) * stats::var(d)))
      rn[r] <- paste(names(loos)[i], "-", names(loos)[j])
      r <- r + 1L
    }
  }
  dimnames(out) <- list(rn, c(toupper(ic), "SE"))
  out
}

#' @export
print.frmtmb_loolist <- function(x, digits = 1, ...) {
  # brms's print.loolist(), line for line
  for (i in seq_along(x$loos)) {
    cat(paste0("Output of model '", names(x$loos)[i], "':\n"))
    print(x$loos[[i]], digits = digits, ...)
    cat("\n")
  }
  if (!is.null(x$diffs)) {
    cat("Model comparisons:\n")
    print(x$diffs, digits = digits, ...)
  }
  invisible(x)
}


#' The criterion `add_criterion()` stored, when the call asks for
#' nothing it does not hold: brms's `use_stored`, which is `TRUE`
#' exactly when no argument beyond the model is given.
#'
#' @noRd
draws_stored_criterion <- function(x, crit, ndraws, resp, ...) {
  if (!is.null(ndraws) || !is.null(resp) || ...length()) return(NULL)
  st <- x[["criteria"]][[crit]]
  if (inherits(st, "loo")) st else NULL
}

#' brms's criterion names for `add_criterion()`, in brms's order.
#'
#' @noRd
add_criterion_options <- c("loo", "waic", "kfold", "loo_subsample",
                           "bayes_R2", "loo_R2", "marglik")

#' Add model comparison criteria to draws
#'
#' brms's `add_criterion()`: compute each criterion once and store it in
#' `x$criteria`, so that a later `loo()`, `waic()` or `loo_compare()`
#' without further arguments reads it instead of computing it again, as
#' brms's do. `"loo"` and `"waic"` are computed by [loo()] and [waic()],
#' `"bayes_R2"` by [frmtmb::bayes_R2()] and `"loo_R2"` by [loo_R2()],
#' both with `summary = FALSE`, as brms stores them. `"kfold"`,
#' `"loo_subsample"` and `"marglik"` are refused with the reason their
#' own functions give. On
#' a maximum-likelihood fit, [frmtmb::add_criterion()] refuses every
#' criterion and names `AIC()` and `BIC()`.
#'
#' @param x A `frmtmb_draws` from [frm_sample()].
#' @param criterion A subset of `"loo"`, `"waic"`, `"kfold"`,
#'   `"loo_subsample"`, `"bayes_R2"`, `"loo_R2"` and `"marglik"`.
#' @param model_name The name stored with a loo-type criterion; by
#'   default the deparsed `x`, as in brms.
#' @param overwrite If `TRUE`, recompute a criterion that is already
#'   stored; otherwise it is kept, as in brms.
#' @param file A file name without its `.rds` extension. When given, the
#'   object is saved there with [saveRDS()] after a criterion is added,
#'   as in brms.
#' @param force_save If `TRUE`, save to `file` even when nothing was
#'   added.
#' @param ... Passed to the criterion's function.
#' @return `x`, with the criteria in `x$criteria`.
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     requireNamespace("loo", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(9)
#'   dd <- data.frame(x = rnorm(60))
#'   dd$y <- rnorm(60, 1 + 0.5 * dd$x, 1)
#'   ds <- frm_sample(bf(y ~ x), family = gaussian(), data = dd,
#'                    chains = 1, iter = 500, refresh = 0)
#'   ds <- add_criterion(ds, "loo")
#'   identical(loo(ds), ds$criteria$loo)
#' }
#' }
#' @exportS3Method brms::add_criterion
#' @export
add_criterion.frmtmb_draws <- function(x, criterion, model_name = NULL,
                                       overwrite = FALSE, file = NULL,
                                       force_save = FALSE, ...) {
  ok <- !missing(criterion) && is.character(criterion) &&
    length(criterion) > 0L && !anyNA(criterion)
  if (ok && any(criterion == "R2")) {
    # brms's warning and its mapping
    frm_warning("Criterion 'R2' is deprecated. Please use 'bayes_R2' ",
                "instead.", call. = FALSE)
    criterion[criterion == "R2"] <- "bayes_R2"
  }
  if (!ok || !all(criterion %in% add_criterion_options)) {
    # brms's words
    frm_stop("Argument 'criterion' should be a subset of ",
             paste(add_criterion_options, collapse = ", "), call. = FALSE)
  }
  criterion <- unique(criterion)
  check_flag(overwrite, "overwrite")
  check_flag(force_save, "force_save")
  if (is.null(model_name)) {
    model_name <- paste(deparse(substitute(x)), collapse = "")
  } else if (!is.character(model_name) || length(model_name) != 1L ||
               is.na(model_name)) {
    frm_stop("model_name must be one string, not ",
             paste(class(model_name), collapse = "/"), call. = FALSE)
  }
  new <- if (overwrite) {
    criterion
  } else {
    criterion[vapply(criterion, function(k) is.null(x$criteria[[k]]), NA)]
  }
  # refused before anything is computed, so a refusal costs nothing
  for (k in new) {
    switch(k,
      kfold = kfold(x),
      loo_subsample = loo_subsample(x),
      marglik = bridge_sampler(x),
      NULL)
  }
  # cleared first, as brms clears them: loo() and waic() return a stored
  # criterion, so overwrite = TRUE would hand back the one it replaces
  x$criteria[new] <- NULL
  args <- add_criterion_args(list(...), new)
  for (k in new) {
    val <- switch(k,
      loo = do.call(loo, c(list(x), args[[k]])),
      waic = do.call(waic, c(list(x), args[[k]])),
      bayes_R2 = do.call(bayes_R2, c(list(x, summary = FALSE), args[[k]])),
      loo_R2 = do.call(loo_R2, c(list(x, summary = FALSE), args[[k]])))
    if (inherits(val, "loo")) attr(val, "model_name") <- model_name
    x$criteria[[k]] <- val
  }
  if (!is.null(file) && (force_save || length(new))) {
    if (!is.character(file) || length(file) != 1L || is.na(file)) {
      frm_stop("file must be one string, the file name without its ",
               ".rds extension", call. = FALSE)
    }
    saveRDS(x, file = paste0(file, ".rds"))
  }
  x
}

#' `add_criterion()`'s `...`, split by the criterion that takes each
#' name. brms hands every argument to every criterion, and each ignores
#' what it does not know: `add_criterion(x, c("loo", "loo_R2"), seed =
#' 1)` seeds `loo_R2()`'s bootstrap and `loo()` never reads `seed`.
#' Here a name goes to the criteria that take it, and a name no
#' requested criterion takes is refused, so a misspelling is still
#' named. Unnamed arguments go to `loo()` and `waic()`, which take
#' further models that way.
#'
#' @noRd
add_criterion_args <- function(dots, crits) {
  # nothing is computed, so nothing is read
  if (!length(crits)) return(list())
  nms <- names(dots) %||% rep("", length(dots))
  ll_named <- c("newdata", "re_formula", "re.form", draws_new_level_args,
                "nug", "draw_ids")
  loo_opts <- c("r_eff", "save_psis", "cores", "pointwise", "k_threshold",
                "moment_match", "reloo", "moment_match_args", "reloo_args")
  takes <- list(
    loo = c("resp", "ndraws", "compare", "model_names", ll_named, loo_opts),
    waic = c("resp", "ndraws", "compare", "model_names", ll_named,
             loo_opts),
    bayes_R2 = setdiff(names(formals(bayes_R2.frmtmb_draws)),
                       c("object", "summary", "...")),
    loo_R2 = c(setdiff(names(formals(loo_R2.frmtmb_draws)),
                       c("object", "summary", "...")),
               "ndraws", "draw_ids", "dpar", "nlpar", ll_named, "r_eff",
               "cores", "pointwise", "k_threshold", "moment_match",
               "reloo", "moment_match_args", "reloo_args"))
  takes <- takes[intersect(names(takes), crits)]
  named <- nms[nzchar(nms)]
  orphan <- setdiff(named, unlist(takes))
  if (length(orphan)) {
    frm_stop("add_criterion(): no requested criterion (",
             paste(crits, collapse = ", "), ") takes the argument `",
             orphan[1L], "`", call. = FALSE)
  }
  lapply(stats::setNames(nm = names(takes)), function(k) {
    keep <- nms %in% takes[[k]] |
      (!nzchar(nms) & k %in% c("loo", "waic"))
    dots[keep]
  })
}

#' Stop on a log-likelihood cell that is not finite, before the loo
#' package sees it. The loo package refuses `+Inf` and `NaN`, and `-Inf`
#' becomes `+Inf` in the importance ratios of `loo()` and `psis()`, but
#' `waic.matrix()` takes `-Inf` and returns an elpd of `NaN` without a
#' word. brms stops in all three, because its density outside a support
#' is `NaN`. One classed error here gives the three functions, and every
#' caller of `loo_matrix()`, the same answer and says which cells.
#'
#' @noRd
loo_check_finite <- function(ll, what) {
  bad <- !is.finite(ll)
  if (!any(bad)) return(invisible(NULL))
  cols <- which(colSums(bad) > 0L)
  rows <- which(rowSums(bad) > 0L)
  unit <- if (is.null(attr(ll, "unit"))) "observations" else "units"
  some <- function(i) {
    paste0(paste(i[seq_len(min(5L, length(i)))], collapse = ", "),
           if (length(i) > 5L) ", ...")
  }
  n_minus <- sum(ll[bad] == -Inf, na.rm = TRUE)
  why <- c(
    if (n_minus > 0L) {
      paste0("A -Inf cell is an observation that the draw puts outside ",
             "the support of the response's distribution, where its ",
             "density is 0.")
    },
    if (n_minus < sum(bad)) {
      "A NaN or +Inf cell is a density that is not defined."
    })
  frm_stop(what, ": log_lik() is not finite in ", sum(bad), " cells, at ",
           length(cols), " of ", ncol(ll), " ", unit, " and ", length(rows),
           " of ", nrow(ll), " draws (", unit, " ", some(cols),
           "; draws, by row of log_lik(), ", some(rows), "). ",
           paste(why, collapse = " "),
           " A leave-one-out or WAIC estimate does not exist with such a ",
           "cell. Leave those draws out with `draw_ids`, or check how the ",
           "draws were made.",
           call. = FALSE, class = "frmtmb_loglik_not_finite")
}

#' The log-likelihood matrix with the loo package present. `...` reaches
#' log_lik(): `draw_ids`, for a caller that weights a prediction on the
#' same draws.
#'
#' @noRd
loo_matrix <- function(x, ndraws, resp, what, ...) {
  if (!requireNamespace("loo", quietly = TRUE)) {
    frm_stop(what, " needs the 'loo' package; install it, or call ",
             "log_lik() and pass the matrix to your own estimator",
             call. = FALSE)
  }
  ll <- draws_as_caller(what, re_formula = FALSE,
                        log_lik(x, ndraws = ndraws, resp = resp, ...))
  loo_check_finite(ll, what)
  # loo::loo.matrix() prints "Computed from N by K log-likelihood
  # matrix" and nothing else, so a matrix whose columns are GROUPS
  # reads exactly like a per-observation one. The attribute log_lik()
  # carries never reaches the printed object; say it here, where the
  # caller can still see which quantity they asked for.
  unit <- attr(ll, "unit")
  if (!is.null(unit)) {
    frm_message(what, " is leave-one-out over the ", ncol(ll),
                " units this family factorizes into (", unit,
                "), not over observations: the family declares that its ",
                "rows are not independently droppable.")
  }
  ll
}

#' Relative efficiency of the likelihood ratios, brms's
#' `r_eff_log_lik()`: `loo::relative_eff()` on the chains when every
#' draw is used, and on ONE chain for a subset (`ndraws`, `draw_ids`),
#' whose rows no longer have the chains' structure. It is 1 on the
#' combined chains of several imputations, as brms makes it for a
#' `brm_multiple()` fit: the chains sample different posteriors, so
#' their autocorrelation measures the imputations as well as the
#' sampler. An `NA` efficiency makes them all 1, under brms's warning.
#'
#' One function for `loo()`, `psis()`, the `loo_*()` functions and
#' `pp_check()`'s `loo_*` types, so that one set of draws gets one set
#' of weights. `chain_id` is an argument because `pp_check()` drops
#' columns, and with them the attribute.
#'
#' @noRd
loo_r_eff <- function(ll, x = NULL, chain_id = attr(ll, "chain_id"),
                      multiple = !is.null(x) && draws_multiple(x)) {
  if (multiple) return(rep(1, ncol(ll)))
  r_eff <- loo::relative_eff(exp(ll),
                             chain_id = chain_id %||% rep(1L, nrow(ll)))
  if (anyNA(r_eff)) {
    # brms's words, and its fallback
    frm_warning("Ignoring relative efficiencies as some were NA. See ",
                "argument 'r_eff' in ?loo::loo for more details.",
                call. = FALSE)
    r_eff <- rep(1, length(r_eff))
  }
  r_eff
}

#' @rdname sample-loo
#' @param criterion Which criterion `loo_compare()` computes for each
#'   draws object.
#' @param model_names Row names for the comparison; the default deparses
#'   the arguments, as loo does.
#' @exportS3Method loo::loo_compare
#' @export
loo_compare.frmtmb_draws <- function(x, ..., criterion = c("loo", "waic"),
                                     model_names = NULL) {
  criterion <- frm_match_arg(criterion)
  models <- c(list(x), list(...))
  bad <- which(!vapply(models, inherits, TRUE, "frmtmb_draws"))
  if (length(bad)) {
    frm_stop("loo_compare() on draws computes the criterion for every ",
             "model, so every argument has to be a frmtmb_draws object; ",
             "argument ", bad[1L], " is a ",
             paste(class(models[[bad[1L]]]), collapse = "/"),
             ". Compute loo() on each model first and compare those",
             call. = FALSE)
  }
  crit <- draws_as_caller("loo_compare()", re_formula = FALSE,
                          lapply(models, function(m) {
    if (identical(criterion, "loo")) loo(m) else waic(m)
  }))
  names(crit) <- model_names %||%
    loo_call_names(match.call(), length(models))
  loo::loo_compare(crit)
}

#' Row names for a comparison, deparsed from the model arguments of the
#' call (loo's own convention for the models it is handed). `UseMethod`
#' names the first argument `x` in the matched call, so the options are
#' excluded by name rather than the models being selected by position.
#'
#' @noRd
loo_call_names <- function(cl, n) {
  a <- as.list(cl)[-1L]
  nm <- names(a) %||% rep("", length(a))
  a <- a[!nm %in% c("criterion", "model_names")]
  out <- vapply(a, function(e) paste(deparse(e), collapse = ""), "")
  if (length(out) != n) paste0("model", seq_len(n)) else out
}

#' @rdname sample-loo
#' @param log_ratios For `psis()`, the draws object whose negative
#'   pointwise log-likelihood supplies the importance ratios.
#' @param newdata For `psis()`, accepted in brms's own second position
#'   and read as [frmtmb::log_lik()] reads it: data that holds exactly
#'   the fitted rows changes nothing, a subset of them gives the weights
#'   of those rows, and other data is refused.
#' @param model_name For `psis()`, brms's label for the model.
#'   Accepted and unused: a `psis` object has nothing to label.
#' @export
psis <- function(log_ratios, ...) UseMethod("psis")

#' @rdname sample-loo
#' @exportS3Method loo::psis
#' @export
psis.frmtmb_draws <- function(log_ratios, newdata = NULL, resp = NULL,
                              model_name = NULL, ndraws = NULL, ...) {
  # brms's psis.brmsfit passes newdata down to its log_lik, which this
  # log_lik() refuses; the slot is carried so that the positional call
  # asks the same question. `model_name` is brms's label for the fit
  # and loo::psis has nothing to attach it to, so it is accepted and
  # unused, exactly as it is in brms.
  if (draws_newdata_is_fitted(log_ratios, newdata)) newdata <- NULL
  # a subset of the fitted rows reaches log_lik(), which takes it
  sub <- !is.null(newdata) &&
    !is.character(draws_newdata_rows(log_ratios, newdata))
  draws_refuse_newdata(if (!sub) newdata, arg_unset(), arg_unset(),
                       "psis()",
                       "it is built from log_lik(), which does not ",
                       "take newdata: see ?log_lik.",
                       draws_fitted_rows_note,
                       if (!is.null(newdata)) {
                         draws_subset_note(draws_newdata_rows(log_ratios,
                                                              newdata))
                       })
  # the leave-one-out importance ratios are the NEGATIVE log-likelihood
  # (down-weighting the draws the held-out point likes), which is what
  # loo::loo.matrix smooths internally and what brms's psis.brmsfit
  # passes on. `...` is sorted as the loo_*() functions sort theirs:
  # `draw_ids` picks the draws, `r_eff` and `cores` reach loo::psis(),
  # and a name nothing reads is refused rather than swallowed by it
  op <- loo_draws_opts(list(...), "psis()", character())
  rows <- draws_subsample(log_ratios, ndraws, op$draw_ids)
  resp <- loo_resp_name(draws_base_fit(log_ratios), resp, "psis()")
  loo_draws_weights(log_ratios, rows, resp, "psis()", op$psis,
                    newdata = newdata)$psis
}

#' @rdname sample-loo
#' @exportS3Method brms::LOO
#' @export
LOO.frmtmb_draws <- function(x, ...) {
  frm_stop("LOO() is the deprecated brms spelling and frmtmb never had it. ",
           "Use loo(x), whose result is a loo-package object that ",
           "loo::loo_compare() and loo::pareto_k_table() read directly",
           call. = FALSE)
}


#' @rdname sample-loo
#' @exportS3Method brms::WAIC
#' @export
WAIC.frmtmb_draws <- function(x, ...) {
  frm_stop("WAIC() is the deprecated brms spelling and frmtmb never had ",
           "it. Use waic(x); note that loo(x) is the better-behaved ",
           "estimator of the same predictive quantity", call. = FALSE)
}


#' Bayesian R-squared
#'
#' The proportion of the outcome's variance the model explains, computed
#' per draw and returned as a posterior distribution, after Gelman,
#' Goodrich, Gabry and Vehtari (2019), *R-squared for Bayesian
#' regression models*, The American Statistician 73(3). For each draw
#' `s` it is `var(ypred_s) / (var(ypred_s) + var_res_s)`, with
#' `ypred_s` the [posterior_epred()] draw and its variance taken over
#' the observations. The residual variance `var_res_s` is brms 2.24.0's:
#'
#' * `method = "model"`: the variance the model gives. For a gaussian
#'   response it is the square of the mean of the draw's `sigma` over the
#'   observations (an approximation when `sigma` varies by row, Tjur
#'   2009); for a bernoulli response it is Tjur's pseudo-variance, the
#'   mean of `ypred_s (1 - ypred_s)`. Only these two families have it,
#'   as in brms.
#' * `method = "residual"`: `var(y - ypred_s)` over the observations,
#'   which is the only form brms 2.23.0 had.
#' * `method = NULL` (the default): `"model"` for gaussian and
#'   bernoulli, and `"residual"` for any other family with brms's
#'   warning that it falls back.
#'
#' frmtmb computes the same expressions on its own draws, so the two
#' agree up to Monte Carlo error on the same model, and exactly at the
#' same draws.
#'
#' Because the denominator is a per-draw variance rather than a fixed
#' total sum of squares, the value is bounded in `(0, 1)` by
#' construction and does not have the classical R-squared's habit of
#' exceeding 1 on posterior draws.
#'
#' @param object A `frmtmb_draws` from [frm_sample()].
#' @param resp For a multivariate model, which responses, in brms's
#'   spelling (`ya` for a column `y_a`). `NULL`, the default, is every
#'   response, one `R2<resp>` column each, as in brms.
#' @param method `"model"`, `"residual"` or `NULL`, the residual
#'   variance described above, in brms's third position.
#' @param summary If `TRUE` (the default, as in brms), summarize the
#'   draws into estimate, error and quantiles; if `FALSE`, return the
#'   `ndraws x responses` matrix of R-squared draws.
#' @param robust If `TRUE`, the summary is the median and MAD instead
#'   of the mean and SD, as in brms.
#' @param probs Quantiles for the summary.
#' @param ndraws Number of draws to use (default: all). It follows
#'   `...` so that brms's positional slots keep brms's meaning.
#' @param newdata,re_formula brms's arguments, which brms hands to
#'   `posterior_epred()`: with `newdata` the R-squared is of its rows,
#'   against its own response column, which it must carry under
#'   `method = "residual"`, and
#'   `re_formula` chooses the group-level terms of the prediction, as
#'   in [posterior_epred()].
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A one-row summary matrix, or the matrix of draws when
#'   `summary = FALSE`.
#' @seealso [frmtmb::log_lik()], [frmtmb::loo()]
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(9)
#'   dd <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
#'   dd$y <- rnorm(60, 1 + 0.5 * dd$x + rnorm(6, 0, 0.5)[dd$g], 1)
#'   ds <- frm_sample(bf(y ~ x + (1 | g)), family = gaussian(),
#'                    data = dd, chains = 1, iter = 500, refresh = 0)
#'   bayes_R2(ds)
#'   quantile(bayes_R2(ds, summary = FALSE), c(0.1, 0.9))
#' }
#' }
#' @name sample-bayes_R2
NULL


#' The observed response of `newdata`'s rows for `bayes_R2(newdata = )`,
#' on the scale of the fitted response, refused in brms's words when
#' newdata does not carry it.
#'
#' @noRd
bayes_R2_newdata_y <- function(fit, resp, newdata) {
  rspec <- fit$spec$responses[[resp]]
  nd <- subset_newdata(fit, resp, newdata)
  y <- tryCatch(eval(rspec$resp_expr, nd, rspec$formula_env),
                error = function(e) NULL)
  if (is.null(y) || NROW(y) != nrow(nd)) {
    frm_stop("Response variables must be specified in 'newdata'.",
             call. = FALSE)
  }
  response_codes_newdata(rspec, y, "bayes_R2(newdata = )")
}

#' brms's `validate_resp()` for the R2 functions: `NULL` is every
#' response, and a response is named as brms spells it, `y_a` as `ya`.
#' Returns the positions in `stan`, the brms spellings. frmtmb's own
#' spelling is refused here, as brms refuses it: these two functions
#' already took brms's names, and a brms pin holds them to it.
#'
#' @noRd
brms_resp_index <- function(resp, stan) {
  # brms's validate_resp() reads an empty `resp` as every response
  if (!length(resp)) return(seq_along(stan))
  s <- match(as.character(resp), stan)
  if (anyNA(s)) draws_refuse_resp(paste(stan, collapse = ", "))
  # as draws_resp_set() refuses it for every other method: bayes_R2()
  # answered two identical rows, and loo_R2() two different ones, from
  # two runs of its bootstrap
  if (anyDuplicated(s)) draws_refuse_resp_twice(stan[s[anyDuplicated(s)]])
  s
}

#' The refusal of a `resp` that names one response twice, which brms
#' refuses too (on a rescor model it looks for the correlation of a
#' response with itself); `name` is the name as the caller spells it.
#'
#' @noRd
draws_refuse_resp_twice <- function(name) {
  frm_stop("`resp` names the response '", name, "' twice. Name each ",
           "response once", call. = FALSE)
}

#' brms's refusal of a `resp` that names no response, in brms's words;
#' `valid` is the list of names, as the caller spells them.
#'
#' @noRd
draws_refuse_resp <- function(valid) {
  frm_stop("Invalid argument 'resp'. Valid response variables are: ",
           valid, call. = FALSE)
}

#' The families brms 2.24.0's `bayes_R2()` has a model-based residual
#' variance for (its `.var_res_<family>()` functions).
#'
#' @noRd
bayes_R2_model_families <- c("gaussian", "bernoulli")

#' @rdname sample-bayes_R2
#' @exportS3Method rstantools::bayes_R2
#' @export
bayes_R2.frmtmb_draws <- function(object, resp = NULL, method = NULL,
                                  summary = TRUE, robust = FALSE,
                                  probs = c(0.025, 0.975), ...,
                                  ndraws = NULL, newdata = NULL,
                                  re_formula = arg_unset()) {
  resp <- draws_resp_read(object, resp)
  # brms's slots in brms's order: `robust` is fifth, so
  # bayes_R2(ds, NULL, NULL, TRUE, TRUE) asks for a median and MAD, as
  # in brms, where it used to land in `probs` and return a Q100 column
  frm_check_dots(...)
  if (!is.null(method) &&
        !(is.character(method) && length(method) == 1L &&
            method %in% c("model", "residual"))) {
    frm_stop("bayes_R2(): `method` must be \"model\", \"residual\" or ",
             "NULL, not ", deparse1(method), call. = FALSE)
  }
  check_flag(summary, "summary")
  check_flag(robust, "robust")
  fit <- draws_base_fit(object)
  resps <- names(fit$spec$responses)
  stan <- brms_stan_name(resps)
  mv <- length(resps) > 1L
  sel <- brms_resp_index(resp, stan)
  R2 <- lapply(sel, function(r) {
    fam <- fit$spec$responses[[resps[r]]]$family[["family"]]
    how <- method %||% if (fam %in% bayes_R2_model_families) {
      "model"
    } else "residual"
    if (identical(how, "model") && !fam %in% bayes_R2_model_families) {
      frm_stop("bayes_R2(method = \"model\") has a model-based residual ",
               "variance for the gaussian and bernoulli families only, as ",
               "brms 2.24.0 does, and the response '", resps[r], "' is ",
               "'", fam, "'. Use method = \"residual\"", call. = FALSE)
    }
    # NA at a missing mi() row, so R2 is NA, as brms's is, rather than
    # scored against the frame's placeholder. With newdata, brms reads
    # the response off newdata's rows (those a subset() keeps). The
    # model-based form reads no response, as in brms
    y <- if (identical(how, "model")) {
      NULL
    } else if (is.null(newdata)) {
      draws_observed_y(fit, resps[r])
    } else {
      bayes_R2_newdata_y(fit, resps[r], newdata)
    }
    if (identical(how, "residual") && (is.null(y) || is.matrix(y))) {
      frm_stop("bayes_R2() needs a single numeric response column, and '",
               resps[r], "' is not one. A categorical, multinomial or ",
               "multivariate-item outcome has no residual variance to ",
               "decompose; brms refuses it for the same reason",
               call. = FALSE)
    }
    epred <- function(dpar = NULL) {
      draws_as_caller("bayes_R2()", re_formula = TRUE,
                      posterior_epred(object, newdata = newdata,
                                      re_formula = re_formula,
                                      resp = resps[r], dpar = dpar,
                                      ndraws = ndraws))
    }
    ep <- epred()
    if (length(dim(ep)) > 2L) {
      frm_stop("bayes_R2() is not defined for an ordinal or categorical ",
               "family: posterior_epred() gives a category DISTRIBUTION per ",
               "observation, and treating those probabilities as a ",
               "continuous prediction (which is what brms does, with a ",
               "warning) makes the ratio uninterpretable. Use log_lik() and ",
               "loo() to compare such models", call. = FALSE)
    }
    if (is.null(method) && identical(how, "residual")) {
      # brms 2.24.0's words, once the response is one it answers for
      frm_warning("No model-based residual variance is currently ",
                  "implemented for family '", fam, "'\nin 'bayes_R2'. ",
                  "Falling back to residual-based R2 computation.",
                  call. = FALSE)
    }
    # in-sample predictions are padded back to the original rows for an
    # na.exclude fit; the response is not. A newdata row that cannot be
    # predicted (a missing covariate) leaves both out
    keep <- !is.na(ep[1L, ])
    ep <- ep[, keep, drop = FALSE]
    vp <- apply(ep, 1L, stats::var)
    ve <- if (identical(how, "residual")) {
      if (!is.null(newdata)) y <- y[keep]
      y <- as.numeric(y)
      apply(sweep(ep, 2L, y), 1L, stats::var)
    } else if (identical(fam, "gaussian")) {
      # Gelman et al. (2019): the model's residual variance, with a sigma
      # that varies by row averaged first, as brms averages it (Tjur 2009)
      rowMeans(epred("sigma")[, keep, drop = FALSE])^2
    } else {
      # bernoulli: Tjur's pseudo-variance of the predicted probabilities
      rowMeans(ep * (1 - ep))
    }
    vp / (vp + ve)
  })
  # brms names the column "R2" on a univariate model and "R2<resp>" on a
  # multivariate one, one column per response
  lab <- if (mv) paste0("R2", stan[sel]) else "R2"
  R2 <- matrix(unlist(R2), ncol = length(sel),
               dimnames = list(NULL, lab))
  if (summary) posterior_summary(R2, probs = probs, robust = robust) else R2
}

# ---- refusals -------------------------------------------------------
#
# Every one of these is a brmsfit method a ported script may call. They
# fail with a reason and a pointer rather than "could not find function"
# (see the post-processing column of dev/brms-vignette-port.md), and
# each names itself so the message identifies one line of source.

#' Refusals for the refit-based and marginal-likelihood brmsfit methods
#'
#' These `brmsfit` methods have frmtmb spellings that do not exist yet.
#' They are defined so that a ported script fails with the reason and
#' the alternative rather than with "could not find function", and they
#' are documented so the reason is findable.
#'
#' * `loo_moment_match()`, `loo_subsample()`, `reloo()` and `kfold()`
#'   all need to refit the model on modified data. `frm_bootstrap()` is
#'   the resampling machinery frmtmb does have, and `AIC()` on the
#'   maximum-likelihood fits answers the comparison question directly.
#'   The generics of these four and their refusals on a fit
#'   are frmtmb's ([frmtmb::kfold()]); these are the methods for draws.
#' * `bridge_sampler()`, `bayes_factor()` and `post_prob()` are
#'   marginal-likelihood quantities. A marginal likelihood is an
#'   integral against the PRIOR, so it is undefined under
#'   `prior = "flat"`, and even under the default priors
#'   the bridge-sampling estimator needs a normalized
#'   log-posterior evaluator that the RTMB tape does not expose.
#'
#' @param x,x1,x2,samples,log,prior_prob,model_names,... Ignored; these
#'   methods always stop. The names are the formals of each generic's
#'   owner, loo or bridgesampling, which a method must carry.
#' @return These functions never return; they signal an error.
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(1)
#'   dd <- data.frame(x = rnorm(40))
#'   dd$y <- rnorm(40, 1 + 0.5 * dd$x, 1)
#'   fit <- frm(bf(y ~ x), family = gaussian(), data = dd)
#'   ds <- frm_sample(fit, chains = 1, iter = 400, refresh = 0)
#'   # each refusal names its reason and the replacement
#'   try(reloo(ds))
#'   try(bayes_factor(ds, ds))
#' }
#' }
#' @name frmtmb-loo-refusals
NULL

#' @rdname frmtmb-loo-refusals
#' @exportS3Method loo::loo_moment_match
#' @export
loo_moment_match.frmtmb_draws <- function(x, ...) {
  frm_stop("loo_moment_match() is not implemented for frmtmb draws: it ",
           "moment-matches the posterior toward each problem fold and then ",
           "falls back to refitting the ones that stay bad, and ",
           "frm_sample() has no stored program to refit. Read loo()'s ",
           "Pareto k table instead; if the flagged points are few, ",
           "frm_bootstrap() answers the influence question directly",
           call. = FALSE)
}

#' @rdname frmtmb-loo-refusals
#' @exportS3Method loo::loo_subsample
#' @export
loo_subsample.frmtmb_draws <- function(x, ...) {
  frm_stop("loo_subsample() is not implemented for frmtmb draws: its ",
           "point is a cheap approximation for models too large to hold a ",
           "full log_lik() matrix, and it needs a per-observation ",
           "likelihood callback plus the refit machinery to correct the ",
           "subsample. log_lik() builds the whole matrix here, so compute ",
           "loo() on it; thin the draws with loo(ndraws =) if memory is ",
           "the problem", call. = FALSE)
}

#' @rdname frmtmb-loo-refusals
#' @exportS3Method brms::reloo
#' @export
reloo.frmtmb_draws <- function(x, ...) {
  frm_stop("reloo() is not implemented for frmtmb draws: it re-runs the ",
           "sampler once per observation with a high Pareto k, and ",
           "frm_sample() has no stored program to re-run on modified ",
           "data. Read loo()'s Pareto k table and treat a bad k as the ",
           "diagnostic it is (usually many group-level parameters left to ",
           "the data alone; see the prior section of ?loo), or compare the ",
           "maximum-likelihood fits with AIC()", call. = FALSE)
}

#' @rdname frmtmb-loo-refusals
#' @exportS3Method loo::kfold
#' @export
kfold.frmtmb_draws <- function(x, ...) {
  frm_stop("kfold() is not implemented for frmtmb draws: K refits of the ",
           "sampler are exactly the refit machinery that is out of scope ",
           "here, and a partial version that silently used the ML fits ",
           "instead would not be the cross-validation the name promises. ",
           "Use loo() for the importance-sampling approximation, or ",
           "frm_bootstrap() for a resampling answer", call. = FALSE)
}

#' @rdname frmtmb-loo-refusals
#' @export
bridge_sampler <- function(samples, ...) UseMethod("bridge_sampler")

#' @rdname frmtmb-loo-refusals
#' @exportS3Method bridgesampling::bridge_sampler
#' @export
bridge_sampler.frmtmb_draws <- function(samples, ...) {
  frm_stop("bridge_sampler() is not available for frmtmb draws. A marginal ",
           "likelihood is an integral of the likelihood against the PRIOR, ",
           "so it does not exist at all under prior = \"flat\"; and even ",
           "under the default priors ",
           "the estimator needs to evaluate the normalized log posterior ",
           "at arbitrary points, which the RTMB tape does not expose. Use ",
           "loo() for predictive comparison", call. = FALSE)
}

#' @rdname frmtmb-loo-refusals
#' @export
bayes_factor <- function(x1, x2, log = FALSE, ...) {
  UseMethod("bayes_factor")
}

#' @rdname frmtmb-loo-refusals
#' @exportS3Method bridgesampling::bayes_factor
#' @export
bayes_factor.frmtmb_draws <- function(x1, x2, log = FALSE, ...) {
  frm_stop("bayes_factor() is not available for frmtmb draws: it is a ",
           "ratio of the marginal likelihoods bridge_sampler() would have ",
           "to estimate, and those are undefined under prior = \"flat\" ",
           "and unavailable from the tape. hypothesis() gives the posterior ",
           "probability of a directional claim, and loo() the predictive ",
           "comparison", call. = FALSE)
}

#' @rdname frmtmb-loo-refusals
#' @export
post_prob <- function(x, ..., prior_prob = NULL, model_names = NULL) {
  UseMethod("post_prob")
}

#' @rdname frmtmb-loo-refusals
#' @exportS3Method bridgesampling::post_prob
#' @export
post_prob.frmtmb_draws <- function(x, ..., prior_prob = NULL,
                                   model_names = NULL) {
  frm_stop("post_prob() is not available for frmtmb draws: a posterior ",
           "model probability is normalized marginal likelihoods, which ",
           "bridge_sampler() would have to estimate and cannot here. ",
           "Compare models with loo() and loo::loo_compare()",
           call. = FALSE)
}
