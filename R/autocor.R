# Within-group residual correlation: brms's "R-side" autocorrelation
# terms ar(), ma(), arma(), cosy() and unstr().
#
# WHAT THIS IS. A random-effect (G-side) structure such as
# `ar1(week + 0 | subj)` gives every subject a latent AR(1) curve and
# leaves the residual iid. An R-side term instead makes the RESIDUAL of
# one group a single multivariate draw,
#
#   y_g ~ N(mu_g, D_g R(phi) D_g),   D_g = diag(sigma_i, i in g),
#
# with R a correlation matrix over the group's time points. Nothing is
# added to the linear predictor and no new latent vector appears; the
# likelihood itself changes shape. That is what nlme::gls(correlation =
# corAR1()) fits, and what brms fits under `cov = TRUE`.
#
# brms's DEFAULT for ar(), ma() and arma() is `cov = FALSE`, which is a
# different likelihood: a regression of mu on the group's earlier
# residuals, with the family's own per-row density. It lives in the
# "cov = FALSE" section below and shares only the parsing and the time
# and group bookkeeping with the covariance form.
#
# PARAMETERIZATION OF sigma. R is UNIT-DIAGONAL here and D holds the
# MARGINAL residual sds. Under `cosy()` and `unstr()` that is `sigma`,
# as in brms. Under `ar()`, `ma()` and `arma()` `sigma` is the
# INNOVATION sd, as in brms, whose `cholesky_cor_ar1(ar, n)` returns
# `chol(rho^|i-j| / (1 - rho^2))` and `cholesky_cor_ma1` `chol(...)`
# with `1 + ma^2` on the diagonal; the marginal sd is
#
#   sigma_marginal = sigma / sqrt(1 - phi^2)      (AR(1))
#   sigma_marginal = sigma * sqrt(1 + theta^2)    (MA(1))
#
# (autocor_log_marg(), autocor_marg_sigma()). Up to frmtmb 0.76.0
# `sigma` was the marginal sd under every structure, nlme's reading; the
# model was the same, but the parameter, its standard error and the
# meaning of `sigma ~ x` were not brms's.
#
# LAGS COME FROM THE TIME LEVELS. The correlation between two rows is
# read off their positions in the GLOBAL set of time levels, so a group
# missing week 3 gets cor(week2, week4) = rho^2, not rho. brms indexes
# `ar`/`ma`/`arma`/`cosy` by position WITHIN the group (its Stan code
# takes `chol_cor[1:nobs[i], 1:nobs[i]]`, with no time index at all;
# only `unstr` carries `Jtime_tg`), so on ragged data brms treats a
# missing row as no gap. The gap-aware reading is nlme's
# (`corAR1(form = ~ week | subj)`) and is what the validation suite
# pins against gls(); on complete balanced groups the two coincide.
#
# COST. The density is evaluated one PATTERN at a time, a pattern being
# a distinct set of present time levels. Groups sharing a pattern share
# one k x k correlation submatrix and are done in a single vectorized
# `dmvnorm` over a k x G matrix of standardized residuals, so a
# balanced design costs exactly one on-tape Cholesky per evaluation.
# Ragged data costs one per distinct pattern. Nothing ever builds an
# n x n matrix.

#' Within-group residual correlation (R-side autocorrelation)
#'
#' `ar()`, `ma()`, `arma()`, `cosy()` and `unstr()` are written as terms
#' of the model formula, next to the fixed and random effects. They come
#' in two forms. The covariance form (`cov = TRUE`, and always for
#' `cosy()` and `unstr()`) makes the residuals of one group a single
#' correlated draw instead of independent ones:
#'
#' \deqn{y_g \sim N(\mu_g,\; D_g R D_g), \qquad
#'       D_g = \mathrm{diag}(\sigma_i, i \in g).}
#'
#' `R` is a unit-diagonal correlation matrix over the time points and
#' \eqn{\sigma_i} is the marginal residual standard deviation of row
#' \eqn{i}. Under `cosy()` and `unstr()` that is `sigma`. Under `ar()`,
#' `ma()` and `arma()` `sigma` is the standard deviation of the
#' INNOVATIONS, as in brms, and the marginal one is larger: for an
#' AR(1), \eqn{\sigma_i = \sigma / \sqrt{1 - \phi^2}}{sigma_i = sigma /
#' sqrt(1 - phi^2)}; see "The scale of `sigma`". A `sigma ~ ...`
#' distributional model enters through the diagonal. Nothing is added
#' to the linear predictor, so [fitted()], [predict.frmtmb_fit()] and
#' `se.fit` are unchanged; what changes is the likelihood. This is the
#' model `nlme::gls(correlation = corAR1())` fits, and the one brms fits
#' under `cov = TRUE`.
#'
#' The residual-regression form is brms's DEFAULT for `ar()`, `ma()`
#' and `arma()`, so it is what those terms mean without `cov = TRUE`.
#' It is described in its own section below.
#'
#' @section Structures:
#' \describe{
#'   \item{`ar(time, gr, p = 1, cov = TRUE)`}{Stationary AR(`p`)
#'     correlation. `p = 1` gives \eqn{R_{ij} = \rho^{|i-j|}}.}
#'   \item{`ma(time, gr, q = 1, cov = TRUE)`}{Invertible MA(`q`):
#'     correlation dies after lag `q`.}
#'   \item{`arma(time, gr, p = 1, q = 1, cov = TRUE)`}{Stationary,
#'     invertible ARMA(`p`, `q`).}
#'   \item{`cosy(time, gr)`}{Compound symmetry - one correlation shared
#'     by every pair. Equivalent in fit to a random intercept per group,
#'     but the correlation may also be negative (down to
#'     `-1 / (d - 1)`), which a variance component cannot express.}
#'   \item{`unstr(time, gr)`}{One free correlation per pair of time
#'     levels, through the same Cholesky parameterization the `us()`
#'     random-effect structure uses.}
#'   \item{`fcor(M)`}{A FIXED residual matrix over all the observations,
#'     with no parameter; see "A fixed residual matrix".}
#' }
#' brms's `sar()`, the spatial simultaneous autoregressive term, is in
#' the extension package frmtmb.spatial.
#' The AR and MA coefficients are estimated through partial
#' autocorrelations (the Monahan/Jones transform `nlme::corARMA` also
#' uses), so every parameter value is a stationary and invertible
#' process and the optimizer cannot leave the parameter space. The
#' ARMA autocorrelation function is exact, not a truncated MA(\eqn{\infty})
#' expansion.
#'
#' @section Arguments:
#' The argument order is brms's, so the FIRST positional argument is
#' `time` and the second is `gr`: write `cosy(gr = subj)`, not
#' `cosy(subj)`.
#' \describe{
#'   \item{`time`}{ONE variable name, whose levels index the
#'     correlation. Omit it (brms's `time = NA`) to use each row's
#'     position within its group. An expression is refused rather than
#'     evaluated, as it is in brms: the distinct values of the index are
#'     the time points and the distance between them is the lag, so
#'     `ar(x + t, g)` would be indexed by the sum. Compute the column
#'     first and name it.}
#'   \item{`gr`}{The grouping variable the residual factorizes over, or
#'     several crossed with `:`. Omit it to treat the whole data set as
#'     one series. `gr = a:b` crosses the two, on numeric codes as well
#'     as on factors; every other operator is refused rather than
#'     evaluated, again as in brms ("It may contain only variable names
#'     combined by the symbol ':'"), because `gr = a/b` would otherwise
#'     group by the quotient. `gr = factor(g)` and
#'     `gr = interaction(a, b)` are refused for the same reason: the
#'     grouping variable is made a factor here anyway, so write
#'     `gr = g` and `gr = a:b`. The crossing PASTES the levels with an
#'     underscore, as brms's `combine_groups()` does, so it is not
#'     injective: levels `("x_1", "2")` and `("x", "1_2")` both become
#'     `"x_1_2"` and share one series, where `interaction()` would keep
#'     them apart. brms merges them too; make the column yourself if the
#'     labels can collide.}
#'   \item{`p`, `q`}{Autoregressive and moving-average orders.}
#'   \item{`cov`}{`FALSE`, the default as in brms, gives the
#'     residual-regression form; `TRUE` gives the covariance form. They
#'     are different likelihoods, not two implementations of one.}
#' }
#'
#' @section The residual-regression form (`cov = FALSE`):
#' This is the model brms 2.24.0 fits for `ar()`, `ma()` and `arma()`
#' when `cov` is not set. Within each group, in time order, let
#' \eqn{r_t = y_t - \mu_t} and
#' \deqn{e_t = r_t - \sum_{i=1}^{q} \theta_i e_{t-i},}
#' with \eqn{e_s = 0} before the group's first row. The mean of row
#' \eqn{t} becomes
#' \deqn{\mu^*_t = \mu_t + \sum_{i=1}^{q} \theta_i e_{t-i} +
#'       \sum_{i=1}^{p} \phi_i e_{t-i},}
#' and every row keeps the family's own density at \eqn{\mu^*_t}. The
#' MA part enters \eqn{e} and the AR part does not, exactly as in
#' brms's Stan code. So:
#' \itemize{
#'   \item It is a CONDITIONAL likelihood. A group starts with no
#'     residuals behind it, so lag \eqn{i} first reaches the row at
#'     within-group position \eqn{i + 1}: the FIRST row of a group gets
#'     no lagged term, a row at position \eqn{k} gets only the lags up
#'     to \eqn{k - 1}, and from position \eqn{\max(p, q) + 1}{max(p,
#'     q) + 1} onward a row gets all of them. None of the opening rows
#'     gets the stationary distribution the covariance form gives them.
#'     For one series this is the conditional sum of squares of
#'     `stats::arima(method = "CSS")`.
#'   \item The coefficients `ar[i]` and `ma[i]` are unconstrained reals,
#'     as in brms, because nothing in this likelihood needs a stationary
#'     or invertible process. A prior or a bound with `set_prior(class =
#'     "ar")` acts on them directly, at any order.
#'   \item `sigma` is the sd of each row around \eqn{\mu^*_t}, which for
#'     a correct model is the innovation sd.
#'   \item The lag is counted in ROWS of the group, sorted by `time`, as
#'     brms counts it: a group that skips a time point treats the next
#'     row as one step later. The covariance form counts levels instead
#'     (see below).
#'   \item Families: `gaussian()` and `student()`, the two families brms
#'     gives a residual `y - mu`. A predicted `nu ~ ...` works. Every other
#'     family has the model of "Latent residuals" instead. With a
#'     non-identity link the term is added to `mu` on the response
#'     scale, after the inverse link, as brms's Stan code adds it.
#'   \item It combines with `weights()`, `cens()`, `trunc()`, `mi()` on
#'     the response (the residual is then taken against the imputed
#'     value), random effects and `rescor = TRUE`, as in brms. `se()` is
#'     refused, as brms refuses it.
#'   \item After the fit, [fitted()], [frm_linpred()] and
#'     `predict(type = "response")` give brms's one-step mean
#'     \eqn{\mu^*_t}, which reads the OBSERVED earlier residuals; so
#'     `residuals()` are against it. `newdata` must then carry the
#'     response, and its rows form their own groups in their own time
#'     order. [predict.frmtmb_fit()] draws each row around its one-step
#'     mean, as brms's `posterior_predict()` does. [simulate()] instead
#'     runs the recursion over its own draws, so a replicate carries the
#'     fitted serial dependence; on `newdata` it starts each group from
#'     an empty past and needs no response, which makes it the
#'     forecasting route. `conditional_effects()` and `emmeans()` drop
#'     the term, as brms's do. [autocor_matrix()] and
#'     `residuals(type = "osa")` are refused: this form defines no
#'     correlation matrix, and its tape reads the response as data.
#'     The pointwise log-density of this form is each row's own
#'     density given its group's observed past, which is what brms's
#'     `log_lik()` returns. `arma_cond_resp()` and `arma_cond_dpars()`
#'     ([frmtmb-sampling-api]) are what a sampling extension reads to
#'     build it.
#' }
#'
#' @section The pointwise log-density:
#' A residual covariance term (the covariance form of `ar()`, `ma()` and
#' `arma()`, `cosy()`, `unstr()`, `fcor()` and the terms of
#' [frmtmb_register_autocor()]) has no density per row. brms's
#' `log_lik()` gives the leave-one-out conditional density instead, the
#' density of one row given the other rows of its group, after the loo
#' package's vignette on non-factorized models, and
#' `frmtmb.sample::log_lik()` gives the same, through
#' `autocor_row_loglik()` ([frmtmb-sampling-api]). With \eqn{Q} the
#' precision matrix of a group's response and \eqn{e} its residual, row
#' \eqn{i} is normal with mean \eqn{y_i - (Qe)_i / Q_{ii}} and variance
#' \eqn{1 / Q_{ii}}, or for `student()` a t with \eqn{\nu + k - 1}
#' degrees of freedom, \eqn{k} the size of the group. The values are
#' brms's, so the row sum is NOT the log-likelihood of the fit, and
#' `loo()` on them leaves out one row with the rest of its group kept.
#' A group missing a time point gives the conditional of the model this
#' page describes (lags from the time levels), which differs from
#' brms's for `ar()`, `ma()` and `arma()` (lags by position) exactly as
#' the two likelihoods differ.
#'
#' @section A fixed residual matrix, `fcor(M)`:
#' `fcor(M)` makes the residuals of all the rows one draw with
#' covariance \eqn{\sigma^2 M}, or \eqn{D M D} with
#' \eqn{D = \mathrm{diag}(\sigma_i)} under a predicted `sigma ~ ...`, as
#' brms 2.24.0 fits it. `student()` gets the multivariate-t analog, with
#' a constant `nu`. `M` is a known matrix in `data2` over every row of
#' the data, and the rows the model drops (missing values) are dropped
#' from it, as brms drops them. `M` may be a correlation or a
#' covariance; for a covariance, `sigma` is a scale factor, as in brms.
#' A vector is the diagonal. `M` must be symmetric and positive
#' definite. brms 2.24.0 checks the second with
#' `min(eigen(M)$values <= 0)`, which refuses only a matrix whose
#' eigenvalues are all non-positive; frmtmb refuses every matrix that is
#' not positive definite. `se()` is refused beside it, as brms refuses it
#' ("Invalid addition arguments for this model"). `mi()` on the response
#' works, as in brms: each missing value is a coordinate of the joint
#' draw. When no other density reads it, the fit takes the exact margin of
#' the observed rows, on `gaussian()` and `student()`, with random effects
#' or `REML` too: the fit over the observed rows with `M` cut to them. Its
#' `K_m'K_m` is `[M^-1]_mm` read once. Measured on 400 rows with 300
#' missing and a random effect, a `student()` fit took 12 s against 49 s
#' for the latent values it replaces, which were not exact there.
#'
#' The term has no parameter, and the mean of the response is `mu`.
#' [fitted()], [predict()] and [simulate()] take `newdata` with one row
#' per row of `M`, read in their order, as brms takes it, so a
#' counterfactual such as `x + 1` everywhere works; when the fit dropped
#' rows for missing values, `newdata` covers them too, and a row with a
#' missing predictor gives `NA`. Other `newdata` is refused; brms
#' refuses it too unless a matrix over the new rows comes in its
#' `newdata2`. [frm_linpred()] gives `mu` on any new data. Pearson
#' residuals divide by the marginal sd, \eqn{\sigma \sqrt{M_{ii}}}. [autocor_matrix()] returns `M` over
#' the fitted rows.
#'
#' @section Families:
#' This section and the two after it describe the covariance form on
#' `gaussian()` and `student()`, the two families with a residual
#' `y - mu`, and exactly the two brms treats this way. `student()` gets
#' the multivariate-t analog, with one `nu` per group, so a predicted
#' `nu ~ ...` is refused. Every other family has the model of "Latent
#' residuals".
#'
#' @section Time points, gaps and ragged groups:
#' The lag between two rows is the distance between their positions in
#' the GLOBAL set of time levels, so a group missing week 3 gets
#' `cor(week2, week4) = rho^2`. That is `nlme`'s reading
#' (`corAR1(form = ~ week | subj)`) and what the agreement tests pin
#' down; brms instead indexes `ar()`/`ma()`/`arma()`/`cosy()` by
#' position within the group and treats a missing row as no gap (only
#' its `unstr()` carries a time index). On complete balanced groups the
#' two coincide. Time levels that are whole numbers but not consecutive
#' warn, because the lag is then not the one the labels suggest. Under
#' `ar()`, `ma()` and `arma()`, a group that skips a level other groups
#' have gives a message of class `frmtmb_autocor_gap`, since a brms fit
#' of the same formula counts that gap as one step. For brms's model,
#' use each row's position within its group, in time order, as the time
#' variable.
#'
#' Groups of different sizes are handled by construction: the density is
#' evaluated one PATTERN at a time (a pattern being a distinct set of
#' present time levels), so a balanced design costs one Cholesky per
#' gradient evaluation and ragged data costs one per distinct pattern.
#' Duplicate `(gr, time)` pairs are refused, as they are in brms.
#'
#' @section What cannot be combined with it:
#' The likelihood is a joint density over each group, so it no longer
#' factorizes into per-row contributions. `weights()`, `cens()` and
#' `trunc()` on the same response are therefore refused, as are
#' `rescor = TRUE`, mixture families, `quadrature = TRUE`,
#' `frm_simulate()` and `residuals(type = "osa")`. brms refuses
#' `weights()`, `cens()`, `trunc()` and `rescor = TRUE` too. Random
#' effects ARE allowed and are the point of the feature: the marginal
#' likelihood is a Laplace approximation over the modes with the
#' correlated residual density inside, which reproduces
#' `nlme::lme(random = ~ 1 | subj, correlation = corAR1())`.
#'
#' Two addition terms keep the joint density, as in brms 2.24.0:
#' \itemize{
#'   \item `se(s, sigma = TRUE)` adds \eqn{s_i^2}{s_i^2} to the diagonal of
#'     each group's covariance, \eqn{D R D + \mathrm{diag}(s^2)}{D R D +
#'     diag(s^2)}, as brms's `normal_time_hom_se_lpdf()` and its relatives
#'     do. `sigma` stays the innovation sd under `ar()`, `ma()` and
#'     `arma()`. Each group then has a covariance of its own, so the
#'     density costs one factorization per group rather than one per
#'     pattern. `se()` without `sigma = TRUE` is refused, as brms refuses
#'     it: the covariance would be `diag(s^2)` alone, which the
#'     correlation does not enter. [simulate()] and [predict()] add the
#'     known error to each draw, and the pointwise log-density reads the
#'     summed covariance.
#'   \item `mi()` on the response makes a missing value a coordinate of its
#'     group's draw. A missing value that no other density reads
#'     integrates out exactly: the density of the observed rows is the
#'     margin of the joint one, the same block over the time points the
#'     group still has, on `student()` as on `gaussian()`. One that another
#'     density reads (`mi(y)` as a predictor) stays latent, under the
#'     Laplace approximation, which is exact on `gaussian()`.
#'     `frmtmb.sample::frm_sample()` samples every missing value, as brms
#'     does.
#' }
#'
#' @section Latent residuals:
#' On a family with no residual `y - mu`, these terms add a latent residual
#' to the linear predictor of `mu`, one per row, as brms 2.24.0 does:
#' \deqn{\eta_i = \dots + err_i.}
#' `sderr` is the standard deviation of the latent residuals, with brms's
#' prior class `"sderr"`. The terms give `err` its law:
#' \describe{
#'   \item{`ar()`, `ma()`, `arma()` with `cov = TRUE`}{Order one only. Each
#'     group is one draw of the stationary process, and `sderr` is the sd of
#'     its innovations, as `sigma` is on `gaussian()`. brms refuses a higher
#'     order, and so does [frm()].}
#'   \item{`ar()` with `cov = FALSE`}{Any order. The latents `z` are
#'     independent, and \eqn{err_i = sderr (z_i + \sum_j ar_j z_{i-j})}{err_i
#'     = sderr (z_i + sum_j ar_j z_(i-j))}. Each `ar[j]` is in (-1, 1). This is
#'     a moving average of the latents, by brms's own program. On a family
#'     whose density brms writes on the response scale (`Gamma()`, `Beta()`, a
#'     non-canonical link, a `cens()` or `trunc()` response), brms adds the sum
#'     to `mu` after the inverse link, and only `frm_sample()` fits it; see
#'     "Where the Laplace approximation fails". `ma()` and `arma()` are refused,
#'     in brms's words, because AR and MA structures cannot be distinguished on
#'     one vector of latents.}
#'   \item{`cosy()`, `unstr()`}{`sderr` is the marginal sd. `cosy` is in
#'     (0, 1), as brms bounds it. `unstr()` reads the time levels of each
#'     row.}
#' }
#' `fcor()` and `sar()` are refused, in brms's words, and so are the
#' multi-category families and the mixtures, where the term would not sit on
#' `mu`, and a nonlinear `mu`. A nonlinear `shape` or `zi` beside a linear `mu`
#' fits, as brms builds it. The lag counts rows of a group, as in brms, and not
#' time levels as under the covariance form on `gaussian()`. If every group has
#' one row, [frm()] refuses the term: brms builds it, but the correlation is not
#' seen in the data, so its chains walk a ridge.
#'
#' The latents are integrated by the Laplace approximation, on sparse
#' coordinates that leave the approximation unchanged, so a long series costs
#' a banded inner Hessian and not a dense one. They are not random effects
#' of a group: [ranef()] and [VarCorr()] do not list them, and `re_formula =
#' NA` keeps them, as brms keeps `err`. `summary()` and [confint_varcorr()]
#' report `sderr` and the coefficients, and [variables()] names them as brms
#' does. Under `frm_sample()` the draws of the latents of `ar(cov = FALSE)`
#' are brms's `zerr[k]`, one standard normal per row in row order, which
#' brms's program declares and does not save. Under any other term they
#' are named `latent_state[k]`: these are the chain's own states and not
#' `err` or `zerr`, and `ma()`, `arma()` and `cosy()` have one extra state
#' per group, so 60 rows in 12 groups have 72 states. Beside the states,
#' the draws carry brms's `err[k]`, one per row: `sderr * zerr[k]` under
#' `ar(cov = FALSE)` and the latent residual itself under the other
#' terms, which is what brms saves.
#'
#' After the fit, [fitted()], [frm_linpred()], [residuals()], [predict()] and
#' [simulate()] read the conditional mode of `err` on the fitted rows. On new
#' rows, under `cov = TRUE`:
#' \itemize{
#'   \item [predict()] and [simulate()] draw new latents per group of the new
#'     data, as brms does, at the estimates of `sderr` and the coefficients.
#'   \item [fitted()] is the mean over the latent, as brms's
#'     `posterior_epred()` is, by Gauss-Hermite quadrature at each row's
#'     marginal sd. With a log link and a marginal sd of 1.15 this is 1.95 times
#'     the value at `err = 0`. `marginaleffects` reads the same mean. Its delta
#'     method moves `beta` and holds `sderr` and the coefficients at their
#'     estimates, so its standard error leaves the latent's draw out, as on
#'     any fit with a group-level term: `predictions()` conditions on what
#'     `get_coef()` does not hold. `Est.Error` of [fitted()] holds the draw
#'     beside the coefficients', as on a new `me()` row, and its `Q` columns
#'     read that draw: on poisson `Est.Error` 0.133 became the draws' 1.005.
#'   \item [frm_linpred()] stays at `err = 0`, because it is the predictor.
#' }
#' Under `cov = FALSE` new rows are refused, in brms's words.
#' [conditional_effects()] and `emmeans()` drop the term, as brms's do.
#'
#' The joint covariance of the estimates and the latents is held as the sparse
#' Cholesky factor of their joint precision, which is banded along a chain, so
#' a standard error reads it at a cost that grows with the rows, not with
#' their square. [fitted()], [residuals()] and `frm_linpred(se.fit = TRUE)` on
#' the fitted rows read each row's variance through the selected inverse of
#' the factor: on one poisson series, 0.4 s at 8000 rows and 1.7 s at 32000.
#' A hurdle or zero-inflated mean reads the latent of `mu` and a level of
#' `hu ~ (1 | id)` or `zi ~ (1 | id)` on one row, a pair that no row's
#' likelihood couples; that pair is read from a column of the inverse solved
#' once per level, 3.3 s at 32000 rows. Rows in `newdata` read the estimates
#' and the levels of any other group-level block alone, [frm_curve()] and
#' [conditional_effects()] too.
#'
#' A dense block of the joint covariance is formed only where a function
#' returns one or must form one: [frm_joint_cov()], [frm_lp_basis()] on the
#' fitted rows, and the category probabilities of an ordinal family's fitted
#' rows. A block of more than `getOption("frmtmb.latres_dense_rows", 20000L)^2`
#' numbers is refused, with its size in the message. The same option bounds a
#' wider block: on any fit with group-level effects, latent or not, a `vcov =`
#' that marginaleffects carries into those effects inverts the inner block, one
#' row per effect, densely, and past that many inner rows the effects are held
#' at their estimates with a warning ([frmtmb-marginaleffects]). Above 3000
#' rows the category probabilities' standard errors are `NA`, with a message of
#' class `frmtmb_latres_se_skipped`; `options(frmtmb.latres_se_rows = )` moves
#' that limit. A fit whose covariance of the estimates is held as a factor,
#' which an ill-conditioned design gives, keeps the dense joint covariance, and
#' both limits apply to every standard error of its fitted rows.
#'
#' A coefficient near an end of its range, or an `sderr` near 0 against the
#' response's scale, is at a limit only if the fit's numbers say that end is not
#' determined: the standard error of log `sderr` is above 1, or the row's own is
#' not finite. `ar[1]` at 0.9992 on 2000 rows has a small standard error, and
#' reports it. At a limit the fit says so with a message of class
#' `frmtmb_cert_edge`, `summary()` gives `NA` for `Est.Error` and the
#' interval, and [diagnose()] lists the limit. At `ar[1] = 1` with `sderr = 0`
#' the data read as `cosy()` or `(1 | group)`, and only the marginal sd is
#' known. At `ar[1] = -1` they read as one size per group whose sign alternates
#' by row, which `(1 | group)` does not fit. When `ar[1]` and `ma[1]` cancel,
#' the data show no correlation and neither coefficient is known.
#'
#' One decision that differs from brms 2.24.0, under `cov = FALSE` only: brms's
#' `posterior_epred()`, `log_lik()` and `predict()` read `err` and leave out the
#' AR sum of its own Stan program, so their row densities do not add up to the
#' model. Summed over the rows, brms's `log_lik()` misses the program's
#' `log_prob` by -6.78 nats on poisson and -113.48 on Gamma(log). The methods
#' here read the model, whose row densities add up to `log_prob`. At `ar` 0.6
#' and `sderr` 0.5, the two means differ by up to a factor of 1.62 on poisson
#' and 5.18 on Gamma(log).
#'
#' @section Where the Laplace approximation fails:
#' The inner problem of a latent residual reads what one row tells its latent.
#' The share of a row is \eqn{d v / (1 + d v)}{d v / (1 + d v)}, with `d` the
#' curvature of the row's log density in its linear predictor and `v` the
#' latent's variance. It has no units. Where it is small, or where a dispersion
#' trades off against the latent, the approximation is biased. Median over 40
#' data sets, against the exact maximum likelihood estimate by forward
#' recursion:
#'
#' | Design | Share | `sderr` | Exact |
#' |---|---|---|---|
#' | bernoulli, 20 groups of 10 | 0.11 | 0.46 | 1.71 |
#' | cumulative, 5 categories | 0.13 | 0.43 | 0.73 |
#' | poisson, mean about 0.25 | 0.11 | 0.55 | 0.33 |
#' | binomial, 3 trials | 0.34 | 0.67 | 0.81 |
#' | `Beta()`, phi 4 | 0.18 | 0.26 | 0.42 |
#' | `beta_binomial()`, 10 trials, phi 10 | 0.16 | 0.26 | 0.65 |
#' | `zero_one_inflated_beta()`, phi 10 | 0.24 | 0.28 | 0.59 |
#' | negbinomial, mean 1, shape 2 | 0.19 | 0.46 | 0.57 |
#' | negbinomial, mean 5, shape 2 | 0.28 | 0.43 | 0.55 |
#' | `Gamma(link = "log")`, shape 5, `sderr` 0.05 | 0.12 | 0.12 | 0.05 |
#' | binomial, 5 trials | 0.49 | 0.74 | 0.80 |
#' | poisson, mean about 1, `sderr` 0.5 | 0.25 | 0.47 | 0.44 |
#' | negbinomial, mean 20, shape 4 | 0.48 | 0.47 | 0.52 |
#' | `Gamma()`, shape 50 | 0.66 | 0.31 | 0.31 |
#' | `poisson("identity")`, mean 50 | 0.27 | 3.79 | 3.73 |
#' | lognormal, sigma 2, where Laplace is exact | 0.28 | 0.95 | 0.95 |
#'
#' [frm()] warns, with class `frmtmb_latres_laplace`, when the rows are ordinal,
#' whose error is not local, or when the first-order Laplace correction moves log
#' `sderr` or `ar[1]` by more than 0.15, or cannot be read. The correction is
#' `C = -1/8 sum(h4 v^2) + 1/8 sum(h3 h3 v v v) + 1/12 sum(h3 h3 v^3)`, with `h3`
#' and `h4` the third and fourth derivatives of a row's negative log density in
#' its predictor and `v` the covariance of the latents at the mode. The exact value
#' is about Laplace plus `C`: the median error falls from 0.340 to 0.012 on designs
#' the rule was not read on, and the fit moved by that correction falls from a
#' median of 0.106 to 0.010 in log `sderr`. Over 84 designs and 3130 fits, with a
#' fit wrong when `sderr` is off the exact estimate by more than a factor of 1.25
#' or `ar` by more than 0.3:
#'
#' | Set of designs | Rule | Warns on a wrong fit | Warns on a right fit |
#' |---|---|---|---|
#' | designs no side had seen | this rule | 0.816 | 0.169 |
#' | designs the rule was read on | this rule | 0.960 | 0.147 |
#' | all | this rule | 0.865 | 0.157 |
#'
#' Above `frmtmb.latres_se_rows` rows, where the correction's dense `v` is the
#' cost that limit avoids, the warning goes by the share above instead. It reads
#' the rows' share of the latent, a row's trials and the dispersion's trade-off.
#' `suppressWarnings(expr, classes = "frmtmb_latres_laplace")` silences it, and
#' `check_se` does not reach it. `frmtmb.sample::frm_sample()` samples the same
#' model and agrees
#' with brms.
#'
#' [frm()] refuses `skew_normal()` with `ar(cov = FALSE)`, and
#' `frmtmb.sample::frm_sample()` samples it. Data were simulated with `ar(t, g)`
#' in 60 or 150 groups of 3 rows, and the fits were compared with the exact
#' marginal likelihood. Of 39 fits with `cov = FALSE`, 36 gave the warning
#' above. Their log-likelihood was 7 above the exact value at the same
#' estimates in the median, and at most 34, and the slope was up to 5 standard
#' errors from the exact estimate.
#'
#' On `skew_normal()` with `cov = TRUE` expect the warning: 37 of 47 fits gave
#' it. In those, the log-likelihood was 5.9 too high in the median, and at most
#' 32. The skewness ran past 10 in 21 of them, where it was simulated at
#' 1 to 10.
#' In 25, `sderr` was off the exact estimate by more than a factor of 1.25 or
#' `ar` by more than 0.3. `frm_sample()` samples this model too. Of the 10 fits
#' without a warning, 7 were within 0.2 of the exact maximum and 3 were 0.4 to
#' 1.2 below it. Where the intervals of such fits covered at 0.725,
#' the exact estimate with this fit's standard error covered at 0.725 too, so the
#' fault there is the Wald interval and not the approximation.
#'
#' [frm()] refuses `cov = FALSE` after the inverse link before the fit, with its
#' reason: no number from a fit says whether it reads true. `frm_sample()`
#' samples it. On benign designs, 25 groups of 6, 20 data sets each:
#'
#' | `ar()` on | Margin | `sderr` | Exact | `ar[1]` | Exact | Read true |
#' |---|---|---|---|---|---|---|
#' | `Gamma("log")`, mean 20 | 23.6 | 0.41 | 0.50 | -0.86 | 0.47 | 2 |
#' | `inverse.gaussian("log")` | 33.7 | 0.28 | 0.40 | -0.55 | 0.52 | 3 |
#' | `weibull()` | 27.4 | 0.35 | 0.40 | -1.00 | -0.04 | 6 |
#' | `exponential()` | 52.2 | 0.29 | 0.25 | -0.55 | 0.37 | 13 |
#' | `poisson("sqrt")`, mean 49 | 72.5 | 0.50 | 0.50 | -0.34 | 0.40 | 14 |
#' | `Beta()`, phi 50 | 6.6 | 0.11 | 0.12 | 0.49 | 0.48 | 16 |
#'
#' `beta_binomial()` at 10 trials and phi 10 stops at a nonzero code on 20 of
#' 20, with a gap of 9.0 nats to the exact value, and `zero_one_inflated_beta()`
#' at phi 10 reads `sderr` 0.28 for 0.38 with code 0.
#'
#' On a link that does not hold the mean under `cov = TRUE` (identity, inverse,
#' `1/mu^2`), the margin is the smallest distance of `eta` from the link's edge,
#' in marginal sds of the latent. [frm()] refuses after the fit below a margin
#' of 2. On 680 fits against the exact marginal:
#'
#' | Margin | Fits | Read true | Coverage of log `sderr` | A start reads NaN |
#' |---|---|---|---|---|
#' | below 1 | 62 | 0.00 | 0.00 | 0.89 |
#' | 1 to 2 | 88 | 0.16 | 0.13 | 0.09 |
#' | 2 to 3 | 82 | 0.50 | 0.61 | 0 |
#' | 3 to 5 | 182 | 0.62 | 0.81 | 0 |
#' | 5 and above | 266 | 0.55 | 0.98 | 0 |
#'
#' A dispersion the rows do not ask for can run off beside a latent per row, and
#' past a log of about 25 the objective is rounding: logLik read +6.5e17 on
#' `beta_binomial()`. A constant dispersion is held at a log of 15, where the
#' value agrees with the fit without the box to 1e-3, and a dispersion with a
#' predictor reads `NaN` above 25. A fit at the box warns with class
#' `frmtmb_latres_dispersion`.
#'
#' [frm()] also refuses `mi()` on the response beside a latent residual, whose
#' approximation has not been measured.
#' @section Where the parameters appear:
#' On the internal (unconstrained) scale they are the `thetaac_*` rows
#' of [confint.frmtmb_fit()] and of `vcov(full = TRUE)`. On the natural
#' scale, `summary()` prints them under "Within-group residual
#' correlation" and [confint_varcorr()] reports one row per parameter
#' under brms's names - `ar[1]`, `ma[1]`, `cosy`,
#' `cortime__<t1>__<t2>` - with a delta-method interval (Fisher-z for
#' the bounded ones, the identity for the coefficients of a
#' higher-order AR/MA process). [hypothesis()] sees them under the
#' same names, `ar[1]` included, which brms's renaming lets an
#' expression carry. [autocor_matrix()] returns
#' the fitted `R`. They are NOT part of [VarCorr()], which reports
#' random-effect blocks. [set_prior()] targets them by brms's classes,
#' `"ar"`, `"ma"`, `"cosy"` and `"cortime"`, one prior slot per
#' parameter as in brms; see its section Residual correlation.
#'
#' @section The scale of `sigma`:
#' Under the covariance form of `ar()`, `ma()` and `arma()`, `sigma` is
#' the standard deviation of the innovations, as in brms 2.24.0, whose
#' `cholesky_cor_ar1()`, `cholesky_cor_ma1()` and `cholesky_cor_arma1()`
#' are the autocovariance of the process at unit innovation variance.
#' The marginal residual standard deviation is `sigma` times
#' \eqn{1 / \sqrt{1 - \phi^2}}{1 / sqrt(1 - phi^2)} for an AR(1),
#' \eqn{\sqrt{1 + \theta^2}}{sqrt(1 + theta^2)} for an MA(1), and
#' \eqn{\sqrt{(1 + \theta^2 + 2\phi\theta) / (1 - \phi^2)}}{sqrt((1 +
#' theta^2 + 2 phi theta) / (1 - phi^2))} for an ARMA(1, 1); at a higher
#' order the factor is the square root of the process variance at unit
#' innovation variance. So [sigma()], [VarCorr()], `summary()`, the
#' standard errors, `frm_linpred(dpar = "sigma")`, a prior on class
#' `"sigma"` and the coefficients of a `sigma ~ x` model are about the
#' innovation sd, as brms's are, and pearson residuals, [simulate()]
#' and the pointwise log-density read the marginal one. Under `sigma ~
#' x` the marginal sd of row \eqn{i} is \eqn{\sigma_i} times the same
#' factor, as in brms's `normal_time_het_lpdf()`. Under `cosy()`,
#' `unstr()` and the `cov = FALSE` form, `sigma` is what it is in brms
#' too: the marginal sd, and the sd of a row around its one-step mean.
#'
#' A fit saved by frmtmb 0.76.0 or earlier with one of these terms held
#' the marginal sd as `sigma`. A method whose answer reads `sigma` or
#' its coefficients refuses it; one that reads only the mean, such as
#' [fitted()] or [logLik()], answers, since the model is the same.
#' `update()` fits it again.
#'
#' [conditional_effects()] with `method = "posterior_predict"` draws its
#' band at `sigma`, so here at the innovation sd, as brms draws it:
#' brms's `conditional_effects()` drops every autocorrelation term.
#'
#' @section Divergence from brms:
#' brms limits `cov = TRUE` to order one ("Covariance formulation of
#' ARMA structures is only possible for effects of maximal order one");
#' higher `p` and `q` are supported here, with `sigma` the innovation sd
#' there too.
#'
#' On a nonlinear body with `cov = FALSE`, brms 2.24.0's post-processing does
#' not follow its own model. Its Stan program carries the ARMA term in `mu`,
#' but `predictor.bprepnl()` has no `predictor_ac()`, so its `posterior_epred()`
#' is the body alone and its `log_lik()` is the density at an ARMA coefficient
#' of 0: on one model with a real AR part, -185.87 against -150.99 from its own
#' `log_prob()`. `fitted()`, `predict()` and `logLik()` here follow the model,
#' as they do for a linear `mu`, where brms and frmtmb agree.
#'
#' @return `ar()`, `ma()`, `arma()`, `cosy()` and `unstr()` are formula
#'   terms, not free-standing functions: `bf()` reads them at parse
#'   time, and the value they contribute is the fitted autocorrelation
#'   block of the model, reachable through [autocor_matrix()],
#'   [VarCorr()] and [confint_varcorr()]. This page itself documents
#'   the term grammar and returns nothing.
#' @name frmtmb-autocor
#' @seealso [autocor_matrix()] for the fitted correlation matrix,
#'   [confint_varcorr()] for natural-scale intervals, and
#'   `vignette("brms-migration")` for the porting notes.
#' @examples
#' set.seed(1)
#' d <- expand.grid(week = 1:5, subj = factor(1:30))
#' d$x <- rnorm(150)
#' e <- as.vector(vapply(1:30, function(i) {
#'   as.vector(stats::filter(rnorm(5), 0.6, "recursive"))
#' }, numeric(5)))
#' d$y <- 1 + 0.5 * d$x + e
#'
#' fit <- frm(bf(y ~ x + ar(week, subj, cov = TRUE)) + gaussian(),
#'            data = d)
#' summary(fit)
#' autocor_matrix(fit)
#'
#' # brms's default residual-regression form: mu gains ar * (y - mu) of
#' # the previous row of the same subject
#' fit0 <- frm(bf(y ~ x + ar(week, subj)) + gaussian(), data = d)
#' summary(fit0)
#' head(fitted(fit0))
#'
#' # compound symmetry, and the unstructured correlation over the five
#' # weeks
#' frm(bf(y ~ x + cosy(week, subj)) + gaussian(), data = d)
#' frm(bf(y ~ x + unstr(week, subj)) + gaussian(), data = d)
#'
#' # a random intercept alongside the correlated residual is allowed
#' frm(bf(y ~ x + (1 | subj) + ar(week, subj, cov = TRUE)) + gaussian(),
#'     data = d)
#'
#' # a family with no residual: brms's latent residual, with its SD sderr
#' d$cnt <- rpois(150, exp(0.5 + 0.3 * d$x + e))
#' summary(frm(bf(cnt ~ x + ar(week, subj, cov = TRUE)), family = poisson(),
#'             data = d))
#' @family autocorrelation
NULL

# The brms spellings this file understands.
autocor_structs <- c("ar", "ma", "arma", "cosy", "unstr")

# Largest number of time levels a residual block may carry. The density
# factorizes a dense d x d Cholesky on every tape evaluation, so this
# caps the per-gradient cost; it is also the size at which a "one group
# holding the whole data set" mistake stops being cheap.
autocor_max_dim <- 300L

# unstr() estimates d (d - 1) / 2 free correlations, so its cap is much
# lower than the density's: 50 levels is already 1225 parameters.
autocor_max_unstr <- 50L

#' Evaluate an `ar()`/`ma()`/`arma()` tuning argument (`p`, `q`, `cov`).
#'
#' @noRd
autocor_arg <- function(expr, nm, env, fn) {
  val <- tryCatch(eval(expr, env), error = function(e) {
    frm_stop(fn, "(): the argument ", nm, " = ", deparse1(expr),
             " could not be evaluated in the formula environment: ",
             conditionMessage(e), call. = FALSE)
  })
  if (nm == "cov") {
    if (!is.logical(val) || length(val) != 1L || is.na(val)) {
      frm_stop(fn, "(): cov must be TRUE or FALSE", call. = FALSE)
    }
    return(isTRUE(val))
  }
  if (!is.numeric(val) || length(val) != 1L || !is.finite(val) ||
      val < 0 || val != trunc(val)) {
    frm_stop(fn, "(): ", nm, " must be a single non-negative whole number ",
             "(got ", deparse1(expr), ")", call. = FALSE)
  }
  as.integer(val)
}

#' The `time` argument of an autocorrelation term, which must be ONE
#' variable name.
#'
#' brms reads it as `as_one_variable(deparse(substitute(time)))` and
#' refuses anything else: "Cannot coerce '...' to a single variable
#' name". frmtmb used to EVALUATE whatever was written against the model
#' frame, so `ar(x + t, g, cov = TRUE)` indexed the correlation by the
#' sum and fitted a different likelihood with nothing said, logLik
#' -30.33421 against -30.88513 for `ar(t, g, cov = TRUE)` on the same
#' data. The refusal loses no model: the
#' distinct values of the index are the time points and their spacing is
#' the lag, so an expression has to become a column before it can be one.
#'
#' @noRd
autocor_time_name <- function(e, fn) {
  if (is.name(e)) return(e)
  frm_stop(fn, "(): the time index must be ONE variable name, not the ",
           "expression `", deparse1(e), "`. Its distinct values are the ",
           "time points and the distance between them is the lag, so an ",
           "expression would be indexed by its own value rather than by ",
           "time. Compute the column first (d$tt <- ", deparse1(e),
           ") and write ", fn, "(tt, ...). brms refuses the same call",
           call. = FALSE)
}

#' The `gr` argument of an autocorrelation term, as the variable names
#' it crosses.
#'
#' brms checks the DEPARSED text (`stopif_illegal_group()`: "It may
#' contain only variable names combined by the symbol ':'"), so
#' `gr = g1/g2`, `gr = g1 + g2`, `gr = g1 * g2` and `gr = factor(g)` are
#' all refused there, and `gr = a:b` means CROSSING. frmtmb evaluated the
#' expression instead, so `ar(t, gr = g1/g2, cov = TRUE)` on numeric
#' group codes grouped the residual by the quotient and merged the series
#' (1, 1) and (2, 2) with nothing said, logLik -30.87554 against
#' -30.88513, while `gr = g1:g2` on numeric codes was R's sequence
#' operator.
#'
#' @noRd
autocor_gr_vars <- function(e, fn) {
  if (is.name(e)) return(as.character(e))
  if (is.call(e) && identical(e[[1L]], as.name(":")) && length(e) == 3L) {
    return(c(autocor_gr_vars(e[[2L]], fn), autocor_gr_vars(e[[3L]], fn)))
  }
  frm_stop(fn, "(): the grouping term must be variable names combined by ",
           "`:`, not the expression `", deparse1(e), "`. `", fn,
           "(gr = a:b)` crosses two factors; any other operator would be ",
           "EVALUATED, so `gr = a/b` would group by the quotient. Compute ",
           "the column first (d$gg <- ", deparse1(e), ") and write ", fn,
           "(gr = gg). brms refuses the same call", call. = FALSE)
}

#' brms's `ar(time, gr, p, cov)` and relatives, parsed into the spec
#' entry the frame builds a residual block from.
#'
#' The argument ORDER is brms's: the first positional argument is
#' `time`, the second is `gr`. `cosy(g)` therefore names a time
#' variable, not a group - the same trap brms has - so the duplicate
#' check below points at `cosy(gr = g)`.
#'
#' @noRd
parse_autocor_call <- function(tm, env) {
  fn <- as.character(tm[[1L]])[1L]
  argn <- switch(fn,
                 ar = c("time", "gr", "p", "cov"),
                 ma = c("time", "gr", "q", "cov"),
                 arma = c("time", "gr", "p", "q", "cov"),
                 c("time", "gr"))
  a <- match_special_args(tm, argn, fn)
  na_arg <- function(e) is.null(e) || identical(e, quote(NA)) ||
    (is.logical(e) && length(e) == 1L && is.na(e))
  time_expr <- if (na_arg(a$time)) NULL else autocor_time_name(a$time, fn)
  gr_expr <- if (na_arg(a$gr)) NULL else a$gr
  gr_vars <- if (is.null(gr_expr)) character(0) else {
    autocor_gr_vars(gr_expr, fn)
  }
  if (fn == "unstr" && (is.null(time_expr) || is.null(gr_expr))) {
    frm_stop("unstr() needs both a time variable and a grouping variable: ",
             "unstr(week, subj)", call. = FALSE)
  }
  p <- if (fn %in% c("ar", "arma")) {
    if (is.null(a$p)) 1L else autocor_arg(a$p, "p", env, fn)
  } else 0L
  q <- if (fn %in% c("ma", "arma")) {
    if (is.null(a$q)) 1L else autocor_arg(a$q, "q", env, fn)
  } else 0L
  if (fn %in% c("ar", "ma", "arma")) {
    if (p + q < 1L) {
      frm_stop(fn, "(): at least one of p and q must be greater than zero",
               call. = FALSE)
    }
    # brms's default. cov = FALSE is a different likelihood, not a
    # different implementation of the same one (see ?frmtmb-autocor), so
    # the flag travels with the block and every consumer branches on it
    cov <- if (is.null(a$cov)) FALSE else {
      autocor_arg(a$cov, "cov", env, fn)
    }
  } else {
    cov <- TRUE
  }
  list(fn = fn, struct = fn, time_expr = time_expr, gr_expr = gr_expr,
       gr_vars = gr_vars, p = p, q = q, cov = cov, label = deparse1(tm))
}

#' Whether a residual block is brms's `cov = FALSE` ARMA, the
#' residual-regression form. A block built before the flag existed is a
#' covariance block, so only an explicit `FALSE` counts.
#'
#' @noRd
autocor_is_cond <- function(ac) !is.null(ac) && isFALSE(ac[["cov"]])

#' Free correlations of a `d x d` unstructured matrix.
#'
#' Its own function because `d * (d - 1L) %/% 2L` does NOT say this:
#' `%/%` binds tighter than `*`, so that expression is
#' `d * ((d - 1) %/% 2)`, which is right for odd `d` and wrong for even
#' `d` - a block that then silently carries too few parameters.
#'
#' @noRd
autocor_n_cor <- function(d) as.integer(d * (d - 1L) / 2L)

#' Number of `thetaac` entries a residual block needs.
#'
#' @noRd
autocor_npar <- function(ac) {
  if (autocor_is_seam(ac)) return(ac[["npar"]])
  switch(ac[["struct"]],
         ar = ac[["p"]], ma = ac[["q"]], arma = ac[["p"]] + ac[["q"]],
           cosy = 1L,
         unstr = autocor_n_cor(ac[["d"]]))
}

#' Starting `thetaac`: white noise for the ARMA family and the identity
#' for unstr; `cosy` starts where its own homcs-style transform puts a
#' zero, as the `homcs` random-effect block does.
#'
#' @noRd
autocor_start <- function(ac) {
  if (autocor_is_seam(ac)) {
    return(ac_block_entry(ac)[["start"]](ac[["aux"]]))
  }
  numeric(autocor_npar(ac))
}

# ------------------------------------------------------- ACF machinery
#
# All AD-safe: arithmetic and one small linear solve, no branching on
# parameter values, no base matrix()/c().

#' Unconstrained reals -> partial autocorrelations in (-1, 1). The same
#' bounded transform the ar1() and toep() random-effect structures use,
#' so a rho reads the same wherever it appears.
#'
#' @noRd
autocor_pacf <- function(th) th / sqrt(1 + th^2)

#' Partial autocorrelations -> AR (or MA) coefficients, by the
#' Levinson-Durbin recursion. Every input maps onto a stationary AR
#' polynomial (an invertible MA polynomial), which is the
#' Monahan/Jones parameterization nlme's corARMA also uses, so the
#' optimizer cannot step outside the parameter space.
#'
#' @noRd
autocor_levinson <- function(pac) {
  "c" <- RTMB::ADoverload("c")
  phi <- pac[1]
  k <- 1L
  while (k < length(pac)) {
    k <- k + 1L
    pk <- pac[k]
    prev <- seq_len(k - 1L)
    phi <- c(phi[prev] - pk * phi[rev(prev)], pk)
  }
  phi
}

#' Autocorrelation function of a stationary ARMA(p, q) process at lags
#' `0..lagmax`, exactly; see `autocor_arma_acv()`. Verified against
#' `stats::ARMAacf()` to 1e-16.
#'
#' @noRd
autocor_arma_acf <- function(phi, th, lagmax) {
  acv <- autocor_arma_acv(phi, th, lagmax)
  acv / acv[1L]
}

#' Autocovariance function of a stationary ARMA(p, q) process with unit
#' innovation variance at lags `0..lagmax`, exactly (Brockwell & Davis
#' 3.3.1): the psi weights of the MA(inf) expansion up to lag q, then
#' the `m x m` linear system with `m = max(p, q) + 1` for
#' gamma(0..m-1), then the AR recursion for the rest. No truncation and
#' no infinite sum, so the tape carries the exact values.
#'
#' @noRd
autocor_arma_acv <- function(phi, th, lagmax) {
  "[<-" <- RTMB::ADoverload("[<-")
  p <- length(phi)
  q <- length(th)
  zero <- if (p) phi[1] * 0 else th[1] * 0
  m <- max(p, q) + 1L
  # psi weights psi_0 .. psi_q (psi[j + 1] is psi_j)
  psi <- rep(zero, q + 1L)
  psi[1] <- zero + 1
  if (q) {
    for (j in seq_len(q)) {
      s <- th[j]
      if (p) {
        for (i in seq_len(min(j, p))) s <- s + phi[i] * psi[j - i + 1L]
      }
      psi[j + 1L] <- s
    }
  }
  # gamma(k) - sum_j phi_j gamma(|k - j|) = sum_{j >= k} theta_j psi_{j-k}
  Av <- rep(zero, m * m)
  rhs <- rep(zero, m)
  for (k in 0:(m - 1L)) {
    Av[k * m + k + 1L] <- Av[k * m + k + 1L] + 1
    if (p) {
      for (j in seq_len(p)) {
        pos <- abs(k - j) * m + k + 1L
        Av[pos] <- Av[pos] - phi[j]
      }
    }
    s <- if (k == 0L) psi[1L] else zero
    if (q) {
      for (j in seq_len(q)) {
        if (j >= k) s <- s + th[j] * psi[j - k + 1L]
      }
    }
    rhs[k + 1L] <- s
  }
  # RTMB::solve, not base's: the S4 advector method is not imported
  g <- RTMB::solve(RTMB::matrix(Av, m, m)) %*% RTMB::matrix(rhs, m, 1)
  acv <- rep(zero, lagmax + 1L)
  for (k in 0:min(m - 1L, lagmax)) acv[k + 1L] <- g[k + 1L, 1]
  if (lagmax > m - 1L) {
    for (k in m:lagmax) {
      s <- zero
      if (p) for (j in seq_len(p)) s <- s + phi[j] * acv[k - j + 1L]
      acv[k + 1L] <- s
    }
  }
  acv
}

#' Banded correlation matrix from an autocorrelation vector (lag 0
#' first). The gather keeps the advector class that `matrix()` would
#' strip.
#'
#' @noRd
autocor_band <- function(acv, d) {
  M <- abs(outer(seq_len(d), seq_len(d), "-")) + 1L
  RTMB::matrix(acv[as.vector(M)], d, d)
}

#' The `d x d` unit-diagonal correlation matrix of a residual block at
#' one `thetaac` segment. AD-safe; also correct on plain numerics, which
#' is what the reporting and simulation paths feed it.
#'
#' @noRd
autocor_cor <- function(theta, ac) {
  d <- ac[["d"]]
  if (autocor_is_seam(ac)) {
    # the residual covariance over sigma^2, from the term's map at a
    # unit sigma; the mean does not enter it
    B <- autocor_seam_B(ac, theta, numeric(d), 1)
    return(tcrossprod(B))
  }
  if (ac[["struct"]] == "unstr") return(us_chol_cor(theta, d))
  if (ac[["struct"]] == "cosy") {
    # bounded on (-1/(d-1), 1), the widest range that keeps every
    # sub-block positive definite - nlme's corCompSymm range. brms
    # bounds cosy on [0, 1] instead, so a negative estimate here has no
    # brms counterpart.
    a <- 1 / (d - 1)
    rho <- -a + (1 + a) / (1 + exp(-theta[1]))
    return(diag(d) * (1 - rho) + rho)
  }
  pac <- autocor_pacf(theta)
  phi <- if (ac[["p"]]) autocor_levinson(pac[seq_len(ac[["p"]])]) else pac[0]
  mth <- if (ac[["q"]]) autocor_levinson(pac[ac[["p"]] +
                                         seq_len(ac[["q"]])]) else pac[0]
  autocor_band(autocor_arma_acf(phi, mth, d - 1L), d)
}

#' Whether `sigma` of a residual block is the INNOVATION sd: the
#' covariance form of `ar()`, `ma()` and `arma()`, at every order.
#'
#' brms 2.23.0's `cholesky_cor_ar1()`, `cholesky_cor_ma1()` and
#' `cholesky_cor_arma1()` are Cholesky factors of covariances with
#' diagonal `1 / (1 - ar^2)`, `1 + ma^2` and
#' `(1 + ma^2 + 2 ar ma) / (1 - ar^2)`, the process's autocovariance at
#' unit innovation variance, and `normal_time_het_lpdf()` scales them by
#' `sigma` row by row. So brms's
#' `sigma` is the sd of the innovations, under `sigma ~ x` too, and the
#' marginal sd of a residual is `sigma` times `exp(autocor_log_marg())`.
#' brms has no covariance form above order one; the same reading holds
#' there, so that `sigma` has one meaning under these terms. `cosy()`
#' and `unstr()` are correlations, and `fcor()` and the registered terms
#' covariances over `sigma^2`, in brms as here.
#'
#' @noRd
autocor_is_innov <- function(ac) {
  !is.null(ac) && !autocor_is_seam(ac) && !autocor_is_cond(ac) &&
    isTRUE(ac[["struct"]] %in% c("ar", "ma", "arma"))
}

#' The log of the marginal sd of a residual over `sigma`, the innovation
#' sd, for an `autocor_is_innov()` block at its internal parameters
#' `theta`: half the log of gamma(0) at unit innovation variance.
#' Tape-safe. Order one has closed forms, in which `1 - ar^2` is
#' `1 / (1 + theta^2)` exactly, so they keep their digits where `ar`
#' rounds to 1; a higher order reads gamma(0) off `autocor_arma_acv()`.
#'
#' @noRd
autocor_log_marg <- function(theta, ac) {
  p <- ac[["p"]]
  q <- ac[["q"]]
  if (p <= 1L && q <= 1L) {
    if (!q) return(0.5 * log(1 + theta[1] * theta[1]))
    ma <- autocor_pacf(theta[p + 1L])
    if (!p) return(0.5 * log(1 + ma * ma))
    ar <- autocor_pacf(theta[1])
    return(0.5 * log(1 + theta[1] * theta[1]) +
             0.5 * log(1 + ma * ma + 2 * ar * ma))
  }
  pac <- autocor_pacf(theta)
  phi <- if (p) autocor_levinson(pac[seq_len(p)]) else pac[0]
  mth <- if (q) autocor_levinson(pac[p + seq_len(q)]) else pac[0]
  0.5 * log(autocor_arma_acv(phi, mth, 0L)[1L])
}

#' `sigma` of a response with a residual block, carried to the marginal
#' sd of a residual, which the density, the draws and the residuals of
#' the block read: `sigma` itself unless `autocor_is_innov()`. `theta`
#' is the block's own segment of `thetaac`. Tape-safe, and a block that
#' is not `autocor_is_innov()` gets `sigma` back untouched, so its tape
#' is the one it had before sigma was the innovation sd.
#'
#' @noRd
autocor_marg_sigma <- function(sigma, theta, ac) {
  if (!autocor_is_innov(ac)) return(sigma)
  autocor_check_block(ac)
  sigma * exp(autocor_log_marg(theta, ac))
}

#' Every response's `sigma` in a list of dpar values (`eval_dpars()`'s
#' shape) carried to the marginal sd of a residual
#' (`autocor_marg_sigma()`), at the fit's own `thetaac`, for a post-fit
#' reader that wants the scale of one row: pearson residuals, the
#' standard-error check's grid.
#'
#' @noRd
autocor_marg_dpars <- function(fit, resp, dp) {
  ac <- fit$frame[["autocor"]][[resp]]
  if (!autocor_is_innov(ac) || is.null(dp[["sigma"]])) return(dp)
  dp[["sigma"]] <- autocor_marg_sigma(
    dp[["sigma"]], fit$estimates[["thetaac"]][ac[["theta_idx"]]], ac)
  dp
}

#' Refuse a block that frmtmb 0.76.0 or earlier built: its `sigma` was
#' the marginal sd, so the estimates, draws and priors stored with it
#' are of another parameter than the one this version reads. A block
#' built since carries `sigma_is = "innovation"`.
#'
#' @noRd
autocor_check_block <- function(ac) {
  if (identical(ac[["sigma_is"]], "innovation")) return(invisible(TRUE))
  frm_stop(ac[["label"]], " of this fit was built by frmtmb 0.76.0 or ",
           "earlier, where sigma under this term was the marginal sd of ",
           "a residual. sigma is now the innovation sd, as in brms, so ",
           "the stored estimates are of another parameter. Fit the model ",
           "again with this version of frmtmb; update() refits it",
           call. = FALSE)
}

#' Refuse a fit with a block of `autocor_check_block()` in a method whose
#' answer reads `sigma`'s value or its coefficients: the old fit's model
#' is the same, so a method that reads only the mean (`fitted()`,
#' `emmeans()` on `mu`, `residuals(type = "response")`, `logLik()`)
#' answers correctly and is not refused. With `predicted = TRUE` only a
#' response whose `sigma` has a formula is refused, for a method whose
#' output holds `sigma`'s coefficients only then (`fixef()`, `coef()`,
#' `vcov()`). The density, the draws and the residual scale refuse at
#' the point of use (`autocor_marg_sigma()`).
#'
#' @noRd
autocor_check_fit <- function(x, predicted = FALSE) {
  frame <- if (!is.null(x[["frame"]])) x[["frame"]] else x
  for (ac in frame[["autocor"]] %||% list()) {
    if (!autocor_is_innov(ac)) next
    if (predicted) {
      rs <- x[["spec"]][["responses"]][[ac[["resp"]]]]
      if (is.null(rs) || !dpar_spec_predicted(rs, "sigma")) next
    }
    autocor_check_block(ac)
  }
  invisible(TRUE)
}

#' Which outer parameters (`outer_par_map()`'s order) are `sigma`'s
#' coefficients, on a fit with a residual correlation block: the ones
#' whose meaning changed for a fit `autocor_check_block()` refuses.
#'
#' @noRd
autocor_outer_sigma <- function(x) {
  m <- outer_par_map(x)
  out <- logical(length(m$comp))
  if (!length(x$frame[["autocor"]])) return(out)
  tpl <- x$frame[["par_template"]]
  for (lp in x$frame[["linpreds"]]) {
    if (!identical(lp[["dpar"]], "sigma")) next
    cp <- lp[["par"]]
    # outer_par_map() leaves a mapped constant's betad slot out
    kept <- seq_along(tpl[[cp]])
    if (identical(cp, "betad")) {
      kept <- setdiff(kept, x$frame[["betad_fixed_idx"]])
    }
    pos <- which(m$comp == cp)[match(lp[["idx"]], kept)]
    out[pos[!is.na(pos)]] <- TRUE
  }
  out
}

#' `autocor_check_fit()` for a method asked for one dpar: only `sigma`
#' reads the parameter whose meaning changed.
#'
#' @noRd
autocor_check_dpar <- function(x, dpar) {
  if (is.character(dpar) && "sigma" %in% dpar) autocor_check_fit(x)
  invisible(TRUE)
}

#' Natural-scale parameters of a residual block, named as brms names
#' them (`ar[1]`, `ma[1]`, `cosy`, `cortime__<t1>__<t2>`).
#'
#' @noRd
autocor_natural <- function(theta, ac) {
  if (autocor_is_seam(ac)) {
    f <- ac_block_entry(ac)[["natural"]]
    return(if (is.null(f)) numeric(0) else f(theta, ac[["aux"]]))
  }
  if (autocor_is_cond(ac)) {
    cf <- autocor_cond_coefs(theta, ac)
    # paste0() of an empty order would still give one name, "ma[]"
    nm <- c(sprintf("ar[%d]", seq_len(ac[["p"]])),
            sprintf("ma[%d]", seq_len(ac[["q"]])))
    return(stats::setNames(c(cf$ar, cf$ma), nm))
  }
  if (ac[["struct"]] == "unstr") {
    C <- us_chol_cor(theta, ac[["d"]])
    pr <- which(lower.tri(C), arr.ind = TRUE)
    return(stats::setNames(
      C[lower.tri(C)],
      paste0("cortime__", ac[["time_levels"]][pr[, 2]], "__",
             ac[["time_levels"]][pr[, 1]])))
  }
  if (ac[["struct"]] == "cosy") {
    a <- 1 / (ac[["d"]] - 1)
    return(c(cosy = -a + (1 + a) / (1 + exp(-theta[1]))))
  }
  pac <- autocor_pacf(theta)
  out <- numeric(0)
  if (ac[["p"]]) {
    out <- c(out, stats::setNames(autocor_levinson(pac[seq_len(ac[["p"]])]),
                                  paste0("ar[", seq_len(ac[["p"]]), "]")))
  }
  if (ac[["q"]]) {
    out <- c(out, stats::setNames(
      autocor_levinson(pac[ac[["p"]] + seq_len(ac[["q"]])]),
      paste0("ma[", seq_len(ac[["q"]]), "]")))
  }
  out
}

#' Which reporting transform each natural-scale parameter of a block
#' takes: Fisher-z for anything that lives inside (-1, 1), and the
#' identity for the AR/MA coefficients of a higher-order process, which
#' do not (a stationary AR(2) has phi_1 in (-2, 2)).
#'
#' @noRd
autocor_types <- function(ac) {
  # a registered term's bounded parameter keeps the raw-scale Wald
  # interval, with its ends held inside the parameter's interval: sar()'s
  # rho past 1 / max eigenvalue makes |I - rho W| change sign. The Wald
  # interval on the logit of that interval covered 0.665 at rho = 0.9 on
  # a 5 x 5 lattice, the raw one 0.935 (ML biases rho low there, and the
  # logit squeezes the upper side). Its others are raw
  if (autocor_is_seam(ac)) {
    out <- rep("raw", length(autocor_natural(numeric(ac[["npar"]]), ac)))
    out[vapply(autocor_seam_bounded(ac), `[[`, 0L, "idx")] <- "clamped"
    return(out)
  }
  # unconstrained coefficients under cov = FALSE, so no interval
  # transform: a Fisher-z would clamp an estimate that may leave (-1, 1)
  if (autocor_is_cond(ac)) return(rep("raw", ac[["p"]] + ac[["q"]]))
  if (ac[["struct"]] == "unstr") {
    return(rep("cor", autocor_n_cor(ac[["d"]])))
  }
  if (ac[["struct"]] == "cosy") return("cor")
  c(rep(if (ac[["p"]] <= 1L) "cor" else "raw", ac[["p"]]),
    rep(if (ac[["q"]] <= 1L) "cor" else "raw", ac[["q"]]))
}

# ---------------------------------------------------------- assembly
#
# Everything below runs off the tape, once, at frame assembly.

#' What brms's `cov = FALSE` ARMA can be combined with.
#'
#' The term shifts `mu` by a regression on earlier residuals and keeps
#' the family's own per-row density, so the addition terms that reshape
#' a per-row contribution (`weights()`, `cens()`, `trunc()`, `mi()`)
#' and `rescor` all still apply: brms 2.23.0 generates Stan code for
#' each of them. What it refuses is taken over with its own words:
#' `se()` (`stan_ac()`: "Please set cov = TRUE in ARMA structures when
#' including known standard errors"), and every family without a
#' residual `y - mu`, which brms 2.23.0 marks with the "residuals"
#' special on gaussian and student only.
#'
#' @noRd
check_autocor_cond <- function(resp, av, yv) {
  ac <- resp$autocor
  fn <- ac[["fn"]]
  if (is.matrix(yv)) {
    frm_stop(fn, "(): cov = FALSE regresses each row on its own ",
             "residual, so the response must be a numeric vector",
             call. = FALSE)
  }
  if (!is.null(av[["se"]])) {
    frm_stop(fn, "(): se() cannot be combined with cov = FALSE. brms ",
             "refuses the same call (\"Please set cov = TRUE in ARMA ",
             "structures when including known standard errors\"). With ",
             "cov = TRUE, se(..., sigma = TRUE) adds se^2 to the diagonal ",
             "of each group's residual covariance, as in brms",
             call. = FALSE, class = "frmtmb_autocor_se_latent")
  }
  if (!is.null(resp$family[["mix"]])) {
    frm_stop(fn, "(): a mixture likelihood has no single residual to ",
             "regress on", call. = FALSE)
  }
  ac
}

#' Everything a residual correlation term cannot be combined with.
#'
#' Each refusal is a likelihood that stops factorizing over rows once
#' the residual is a joint density, so accepting the pair would fit a
#' different model in silence. brms refuses the same set from
#' `stan_log_lik_gaussian_time()`, which rejects `weights()`, `cens()`
#' and `trunc()` outright ("Invalid addition arguments for this model")
#' and `rescor` from `frame_ac()` ("Explicit covariance terms cannot be
#' modeled when 'rescor' is estimated at the same time").
#'
#' @noRd
check_autocor_response <- function(resp, spec, av, yv) {
  ac <- resp$autocor
  if (autocor_is_latent_on(ac, resp$family)) {
    return(check_autocor_latent(resp, ac, av))
  }
  if (autocor_is_cond(ac)) return(check_autocor_cond(resp, av, yv))
  fam <- resp$family[["family"]]
  if (!fam %in% c("gaussian", "student")) {
    frm_stop(ac[["fn"]], "(): ", toupper(ac[["fn"]]), " terms are not ",
             "implemented for this family. brms refuses the same call: the ",
             "term is a residual covariance, and '", fam, "' has no residual",
             call. = FALSE)
  }
  if (is.matrix(yv)) {
    frm_stop(ac[["fn"]], "(): the response must be a numeric vector",
             call. = FALSE)
  }
  if (isTRUE(spec$rescor)) {
    frm_stop(ac[["fn"]],
             "(): residual correlation within a response cannot be ",
             "combined with rescor = TRUE. Both describe the residual ",
             "covariance - one across time, one across responses - and the ",
             "joint structure is their Kronecker product, which is not ",
             "implemented. brms refuses the same pair. Fit rescor = FALSE, ",
             "or drop the time term", call. = FALSE)
  }
  if (!is.null(resp$family[["mix"]])) {
    frm_stop(ac[["fn"]], "(): a mixture likelihood has no single residual to ",
             "correlate", call. = FALSE)
  }
  # se() and mi() keep a joint density, so they are not in this list: a
  # known standard error adds se^2 to the diagonal of the group's
  # covariance (brms's normal_time_hom_se_lpdf()), and a missing value
  # is a coordinate of the joint draw. brms 2.23.0 fits both; it refuses
  # se() beside fcor() and writes code stanc rejects for it beside sar(),
  # so a registered term still refuses se().
  bad <- c(if (!is.null(av[["weights"]])) "weights()",
           if (!is.null(av[["cens"]])) "cens()",
           if (!is.null(av[["trunc_lb"]]) ||
             !is.null(av[["trunc_ub"]])) "trunc()",
           if (!is.null(av[["se"]]) && autocor_is_seam(ac)) "se()")
  if (length(bad)) {
    frm_stop(ac[["fn"]], "(): ", paste(bad, collapse = ", "),
             " cannot be combined with a residual correlation term. The ",
             "likelihood is a joint density over each group, so it no ",
             "longer factorizes into per-row contributions that a ",
             "frequency weight could repeat, a censoring indicator could ",
             "replace with a tail probability, a truncation bound could ",
             "renormalize, or a known standard error could be added to. ",
             "brms refuses weights(), cens() and trunc() here for the same ",
             "reason", call. = FALSE)
  }
  if (!is.null(av[["se"]]) && !isTRUE(av[["se_sigma"]])) {
    # without sigma the covariance is diag(se^2), which the correlation
    # does not enter, so the term's parameters would be unidentified
    frm_stop(ac[["fn"]], "(): se() beside a residual correlation term ",
             "needs se(..., sigma = TRUE): the correlation acts on the ",
             "residual sd sigma, and with sigma = FALSE the covariance is ",
             "the known diag(se^2) alone. brms refuses the same call ",
             "(\"Please set argument 'sigma' of function 'se' to TRUE when ",
             "modeling time-series covariance matrices\")", call. = FALSE)
  }
  if (autocor_is_seam(ac) && dpar_spec_predicted(resp, "sigma") &&
        !isTRUE(ac_block_entry(ac)[["sigma_varies"]])) {
    frm_stop(ac[["fn"]], "(): this term needs a constant sigma; a ",
             "predicted 'sigma ~ ...' is refused, as brms refuses it (\"",
             toupper(ac[["fn"]]), " models are not implemented when ",
             "predicting 'sigma' or 'nu'\")", call. = FALSE)
  }
  if (fam == "student") {
    # brms's student_t_time_*_lpdf takes `real nu`: the multivariate t
    # has one shape for the whole group, so a row-varying nu has no
    # multivariate counterpart
    if (dpar_spec_predicted(resp, "nu")) {
      frm_stop(ac[["fn"]], "(): student() with a residual correlation needs a ",
               "constant nu; a predicted 'nu ~ ...' has no multivariate-t ",
               "counterpart, because the group shares one shape parameter",
               call. = FALSE)
    }
  }
  ac
}

#' Whether a response's spec models `dp` with a formula (a fixed term
#' other than the intercept, a random effect or a smooth) rather than
#' leaving it constant.
#'
#' @noRd
dpar_spec_predicted <- function(resp, dp) {
  d <- resp$dpars[[dp]]
  !is.null(d) && is.null(d$constant) &&
    (length(d$re %||% list()) || length(d$smooth %||% list()) ||
       !identical(deparse1(reformulas::RHSForm(d$fixed)), "1"))
}

#' The grouping value of every row, as one label per row.
#'
#' `gr = a:b` is CROSSED here rather than evaluated. R's `:` gives the
#' interaction for two factors and the sequence operator for anything
#' else, so on numeric group codes `eval(quote(g1:g2))` used to return a
#' vector of the wrong length, which the duplicate-time check then
#' reported as repeated times. brms pastes the levels of an interaction
#' group with `_` (`combine_groups()`); that is what this does, and the
#' components are checked for missing values BEFORE the paste, because
#' `paste(NA, 1, sep = "_")` is the string `"NA_1"` and would hide one.
#'
#' @noRd
autocor_gr_value <- function(ac, mf, env) {
  fn <- ac[["fn"]]
  vars <- ac[["gr_vars"]] %||% all.vars(ac[["gr_expr"]])
  vals <- lapply(vars, function(v) {
    x <- eval(as.name(v), mf, env)
    if (anyNA(x)) {
      frm_stop(fn, "(): the residual factorizes over gr = ",
               deparse1(ac[["gr_expr"]]),
               ", so every row needs a group; `", v, "` has ",
               sum(is.na(x)), " missing value(s)", call. = FALSE)
    }
    x
  })
  # one variable keeps its own type, so that factor(gv) orders numeric
  # codes numerically and the group labels read as they were written
  if (length(vals) == 1L) return(vals[[1L]])
  do.call(paste, c(lapply(vals, as.character), list(sep = "_")))
}

#' Time-level index of every row plus the level labels.
#'
#' With no `time` variable the index is the row's POSITION within its
#' group (brms's default when `time = NA`); with one, it is the row's
#' position in the global, sorted set of levels, so a gap in a group is
#' a gap in the lag.
#'
#' @noRd
autocor_time_index <- function(ac, mf, gidx, env, n) {
  if (is.null(ac[["time_expr"]])) {
    idx <- integer(n)
    for (g in split(seq_len(n), gidx)) idx[g] <- seq_along(g)
    return(list(idx = idx, levels = as.character(seq_len(max(idx)))))
  }
  tv <- eval(ac[["time_expr"]], mf, env)
  if (anyNA(tv)) {
    frm_stop(ac[["fn"]], "(): the time variable '", deparse1(ac[["time_expr"]]),
             "' has missing values", call. = FALSE)
  }
  if (is.factor(tv)) {
    lv <- levels(droplevels(tv))
    idx <- match(as.character(tv), lv)
  } else if (is.numeric(tv)) {
    lv <- sort(unique(as.numeric(tv)))
    idx <- match(as.numeric(tv), lv)
    lv <- format(lv, trim = TRUE)
  } else {
    lv <- sort(unique(as.character(tv)))
    idx <- match(as.character(tv), lv)
  }
  list(idx = idx, levels = lv)
}

#' Non-consecutive whole-number time levels mean the lag counted here
#' (one step per level) is not the lag the labels suggest.
#'
#' Unlike the `ar1()` random-effect warning this one CAN be acted on:
#' the gap is only invisible because the missing level is missing from
#' every group. Say so rather than let cor(t6, t10) be fitted as rho.
#'
#' @noRd
autocor_warn_gaps <- function(ac, lv) {
  pos <- suppressWarnings(as.numeric(lv))
  if (anyNA(pos) || any(pos != trunc(pos))) return(invisible(NULL))
  gap <- which(abs(diff(pos)) != 1)
  if (!length(gap)) return(invisible(NULL))
  i <- gap[1L]
  frm_warning(ac[["fn"]],
              "(): the time levels present are whole numbers but not ",
              "consecutive ('", lv[i], "' is followed by '", lv[i + 1L],
              "'), and the lag is counted in LEVELS, so that gap counts as ",
              "a single step. Pad the level set (a row per missing time, ",
              "with an NA response and na.action = na.exclude, is enough) ",
              "or use ou(num_factor(", deparse1(ac[["time_expr"]]),
              ") + 0 | ...) for a continuous-position structure",
              call. = FALSE)
  invisible(NULL)
}

#' Say when a group skips a time level that other groups have: the lag
#' here is counted in levels, so the rows on either side of the gap are
#' two steps apart, where brms 2.23.0 counts rows within the group
#' (`chol_cor[1:nobs[i], 1:nobs[i]]`, no time index) and puts them one
#' step apart. Both are models of the data; the message is for a brms
#' script ported as it is, whose fit would otherwise differ in silence.
#' A message rather than a warning, because the levels reading is
#' nlme's and is a correct model. `cosy()` has one correlation for every
#' pair and `unstr()` reads the time index in brms as well, so neither
#' has anything to say.
#'
#' @noRd
autocor_note_gaps <- function(ac, gidx, ti) {
  if (!isTRUE(ac[["struct"]] %in% c("ar", "ma", "arma"))) {
    return(invisible(NULL))
  }
  for (g in split(ti$idx, gidx)) {
    s <- sort(g)
    i <- which(diff(s) > 1L)
    if (!length(i)) next
    i <- i[1L]
    frm_message(ac[["fn"]], "(): a group skips a time level (one goes ",
                "from '", ti$levels[s[i]], "' to '", ti$levels[s[i + 1L]],
                "'). The lag is counted in time levels, so those rows are ",
                s[i + 1L] - s[i], " steps apart, as in nlme; brms counts ",
                "rows within a group and puts them one step apart, so a ",
                "brms fit of the same formula differs. To fit brms's ",
                "model, use as the time variable each row's position ",
                "within its group in time order",
                class = "frmtmb_autocor_gap")
    return(invisible(NULL))
  }
  invisible(NULL)
}

#' Turn one parsed autocorrelation term plus the model frame into the
#' residual block the objective evaluates.
#'
#' The returned entry carries the structure, the number of time levels,
#' and one entry per PATTERN (a distinct set of present time levels):
#' the flat row-index vector of a `k x G` matrix of residuals, and the
#' gather that lifts the pattern's `k x k` correlation submatrix out of
#' the full `d x d` one.
#'
#' @noRd
autocor_block <- function(ac, resp, mf, env, n) {
  fn <- ac[["fn"]]
  gv <- if (is.null(ac[["gr_expr"]])) NULL else {
    autocor_gr_value(ac, mf, env)
  }
  gidx <- if (is.null(gv)) rep(1L, n) else as.integer(factor(gv))
  ti <- autocor_time_index(ac, mf, gidx, env, n)
  ac[["d"]] <- length(ti$levels)
  ac[["time_levels"]] <- ti$levels
  ac[["group_levels"]] <- if (is.null(gv)) "1" else levels(factor(gv))
  if (ac[["d"]] < 2L) {
    frm_stop(fn, "(): the residual correlation needs at least 2 time ",
             "points; '",
             if (is.null(ac[["time_expr"]])) "(row order)" else
               deparse1(ac[["time_expr"]]), "' gives ", ac[["d"]],
             call. = FALSE)
  }
  # cov = FALSE builds no matrix at all, so the cap does not apply to it
  if (!autocor_is_cond(ac) && !autocor_block_sparse(ac) &&
        ac[["d"]] > autocor_max_dim) {
    frm_stop(fn, "(): ", ac[["d"]], " time points would build a dense ",
             ac[["d"]], " x ", ac[["d"]],
             " residual covariance on every gradient ",
             "evaluation (cap ", autocor_max_dim,
             "). Name a grouping variable - ", fn, "(",
             if (!is.null(ac[["time_expr"]]))
               paste0(deparse1(ac[["time_expr"]]), ", ")
             else "", "gr = subject) - so the density factorizes over ",
             "groups", call. = FALSE)
  }
  if (ac[["struct"]] == "unstr" && ac[["d"]] > autocor_max_unstr) {
    frm_stop("unstr(): ", ac[["d"]], " time points means ",
             autocor_n_cor(ac[["d"]]), " free correlations (cap ",
             autocor_max_unstr, " levels). Use ar(), arma() or cosy() for a ",
             "structure that does not grow with the number of time points",
             call. = FALSE)
  }
  key <- paste(gidx, ti$idx, sep = "\r")
  if (anyDuplicated(key)) {
    dup <- key[duplicated(key)][1L]
    parts <- strsplit(dup, "\r", fixed = TRUE)[[1L]]
    frm_stop(fn, "(): time points within groups must be unique; group '",
             ac[["group_levels"]][as.integer(parts[1L])], "' has ",
             sum(key == dup), " rows at time '",
             ti$levels[as.integer(parts[2L])], "'. ",
             if (is.null(ac[["gr_expr"]])) {
               paste0("The first argument of ", fn,
                      "() is the TIME variable and the second is the ",
                      "grouping variable, so ", fn, "(g) reads g as time; ",
                      "write ", fn, "(gr = g) if g is the group.")
             } else {
               "Aggregate the repeated rows, or add the replicate to the grouping variable."
             }, call. = FALSE)
  }
  # a latent residual counts lags in rows of the group, as brms does, and
  # builds no matrix over the time levels
  if (isTRUE(ac[["latent"]])) {
    return(latres_block(ac, resp, gidx, ti, n, ac[["on_response"]]))
  }
  # cov = FALSE counts lags in ROWS, as brms does, so a gap in the time
  # levels is not a gap in the lag and the warning below would be false
  if (autocor_is_cond(ac)) {
    return(autocor_cond_block(ac, resp, gidx, ti$idx, n))
  }
  if (!is.null(ac[["time_expr"]])) {
    autocor_warn_gaps(ac, ti$levels)
    autocor_note_gaps(ac, gidx, ti)
  }
  # one pattern per distinct set of present time levels
  by_g <- split(seq_len(n), gidx)
  pkeys <- vapply(by_g, function(rows) {
    paste(sort(ti$idx[rows]), collapse = ",")
  }, "")
  ac[["patterns"]] <- lapply(split(seq_along(by_g), pkeys), function(gs) {
    tset <- sort(ti$idx[by_g[[gs[1L]]]])
    k <- length(tset)
    rows <- vapply(gs, function(g) {
      r <- by_g[[g]]
      r[order(ti$idx[r])]
    }, integer(k))
    list(k = k, G = length(gs), rows = as.vector(rows),
         gather = as.vector(outer(tset, tset, function(a, b) {
           (b - 1L) * ac[["d"]] + a
         })))
  })
  names(ac[["patterns"]]) <- NULL
  ac[["npar"]] <- autocor_npar(ac)
  ac[["resp"]] <- resp
  ac[["n_groups"]] <- length(by_g)
  # what this version's sigma is, so that a fit saved by a version whose
  # sigma was the marginal sd is refused (autocor_check_block())
  if (autocor_is_innov(ac)) ac[["sigma_is"]] <- "innovation"
  ac
}

# ------------------------------------------- cov = FALSE (brms's default)
#
# brms 2.23.0's Stan code for `arma(time, gr)` without cov = TRUE, for
# gaussian and student, is, per row n in (gr, time) order:
#
#   mu[n] += Err[n, 1:Kma] * ma;
#   err[n] = Y[n] - mu[n];
#   for (i in 1:J_lag[n]) Err[n + 1, i] = err[n + 1 - i];
#   mu[n] += Err[n, 1:Kar] * ar;
#
# then the family's own density of every row at the shifted mu. So
#
#   err_t = r_t - sum_i ma_i err_{t-i},   r_t = y_t - mu_t,
#   mu*_t = mu_t + sum_i ma_i err_{t-i} + sum_i ar_i err_{t-i},
#
# with err_s = 0 before a group's first row. The MA part enters err and
# the AR part does not. This is a CONDITIONAL likelihood: lag i first
# reaches within-group position i + 1, so only the FIRST row of a group
# gets no lagged term and positions 2..max(p, q) get some of the lags
# but not all, rather than the stationary
# distribution the cov = TRUE form gives them. The coefficients are
# unconstrained reals, as they are in brms (`vector[Kar] ar;`) and in
# the conditional sum of squares of stats::arima(method = "CSS"),
# because nothing in this likelihood needs stationarity.
#
# brms's J_lag counts ROWS: data_ac() compares the group of row n + 1
# with the groups of rows n, n - 1, ..., n + 1 - max_lag after sorting
# by (gr, time), so a missing time point is no gap. The cov = TRUE form
# here reads lags off the GLOBAL time levels instead (nlme's reading);
# the two readings agree only when no group skips a level.
#
# COST. For pure AR the lagged residuals are data minus mu, so the
# shift is p gathers of one vector. For MA the error recursion is
# sequential in time, so it runs over the within-group POSITION: at
# position t one vector operation covers every group still that long,
# and the loop has max-group-length iterations, not n.

#' The within-group positions of a `cov = FALSE` block.
#'
#' `pos_rows[[t]]` holds the row at position `t` of every group that
#' has one, longest group first, so the groups present at position `t`
#' are a PREFIX of those present at any earlier position and a lagged
#' error vector is read by truncation. `lag_idx[[i]]` holds, for every
#' row, the row `i` positions earlier in its group, or `n + 1` (a zero
#' pad) where there is none.
#'
#' @noRd
autocor_cond_positions <- function(gidx, tidx, n, p) {
  by_g <- split(seq_len(n), gidx)
  by_g <- lapply(by_g, function(r) r[order(tidx[r])])
  names(by_g) <- NULL
  len <- lengths(by_g)
  go <- order(-len)
  by_g <- by_g[go]
  len <- len[go]
  pos_rows <- lapply(seq_len(max(len)), function(t) {
    vapply(by_g[len >= t], function(r) r[t], 1L)
  })
  lag_idx <- lapply(seq_len(p), function(i) {
    out <- rep(n + 1L, n)
    for (r in by_g[len > i]) {
      k <- length(r)
      out[r[(i + 1L):k]] <- r[seq_len(k - i)]
    }
    out
  })
  list(pos_rows = pos_rows, lag_idx = lag_idx, len = len)
}

#' Refuse a lag no group is long enough for: its coefficient would not enter
#' the likelihood.
#'
#' @noRd
autocor_check_lag <- function(fn, longest, kmax) {
  if (longest > kmax) return(invisible(NULL))
  frm_stop(fn, "(): the longest group has ", longest,
           " row(s), so a lag of ", kmax, " never reaches an earlier ",
           "row and its coefficient does not enter the likelihood. ",
           "Lower the order, or check the grouping variable",
           call. = FALSE)
}

#' The `cov = FALSE` block: positions instead of patterns.
#'
#' @noRd
autocor_cond_block <- function(ac, resp, gidx, tidx, n) {
  ps <- autocor_cond_positions(gidx, tidx, n, ac[["p"]])
  kmax <- max(ac[["p"]], ac[["q"]])
  autocor_check_lag(ac[["fn"]], max(ps$len), kmax)
  ac[["pos_rows"]] <- ps$pos_rows
  ac[["lag_idx"]] <- ps$lag_idx
  ac[["patterns"]] <- list()
  ac[["npar"]] <- autocor_npar(ac)
  ac[["resp"]] <- resp
  ac[["n_groups"]] <- length(ps$len)
  ac
}

#' The AR and MA coefficients of a `cov = FALSE` block, which ARE its
#' `thetaac` segment: AR first, as brms orders `ar` before `ma`.
#'
#' @noRd
autocor_cond_coefs <- function(theta, ac) {
  list(ar = theta[seq_len(ac[["p"]])],
       ma = theta[ac[["p"]] + seq_len(ac[["q"]])])
}

#' The ARMA shift `mu* - mu` of a `cov = FALSE` block, from the
#' residuals `res = y - mu` in row order. AD-safe, and correct on plain
#' numerics, which is what the post-fit paths feed it.
#'
#' @noRd
autocor_cond_shift <- function(res, theta, ac) {
  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")
  cf <- autocor_cond_coefs(theta, ac)
  ar <- cf$ar
  ma <- cf$ma
  p <- length(ar)
  q <- length(ma)
  if (!q) {
    # err is the residual itself, so every lag is one gather
    rz <- c(res, 0 * res[1L])
    s <- 0 * res
    for (i in seq_len(p)) s <- s + ar[i] * rz[ac[["lag_idx"]][[i]]]
    return(s)
  }
  pos <- ac[["pos_rows"]]
  err <- vector("list", length(pos))
  out <- 0 * res
  for (t in seq_along(pos)) {
    rows <- pos[[t]]
    k <- seq_along(rows)
    sma <- 0
    for (i in seq_len(min(q, t - 1L))) sma <- sma + ma[i] * err[[t - i]][k]
    sar <- 0
    for (i in seq_len(min(p, t - 1L))) sar <- sar + ar[i] * err[[t - i]][k]
    err[[t]] <- res[rows] - sma
    if (t > 1L) out[rows] <- sma + sar
  }
  out
}

#' `mu` shifted by a `cov = FALSE` block at a fit's estimates, on plain
#' numerics: what the post-fit paths add to the family's `mu` so that
#' they report brms's conditional mean, the one-step prediction from the
#' observed earlier residuals. `y` is the observed (or, under `mi()`,
#' the observed-or-imputed) response on the fitted rows.
#'
#' @noRd
autocor_cond_mu <- function(fit, ac, mu, y) {
  th <- fit$estimates[["thetaac"]][ac[["theta_idx"]]]
  mu <- rep_len(as.numeric(mu), length(y))
  mu + autocor_cond_shift(y - mu, th, ac)
}

# ---------------------------------------------------------- likelihood

#' Log-density of one response under a residual correlation block.
#'
#' Standardizing by `sigma` first is what keeps this vectorized when
#' `sigma` varies by row: `z_g = (y_g - mu_g) / sigma_g` has correlation
#' matrix R whatever the diagonal is, so one `dmvnorm` covers every
#' group sharing a pattern and the scale re-enters as `-sum(log sigma)`.
#'
#' `nu` (student) is a scalar: the multivariate t has one shape for the
#' whole group, which is also why a predicted `nu` is refused upstream.
#'
#' @noRd
autocor_loglik <- function(z, R, ac, log_sigma_sum, nu = NULL, w = NULL) {
  ll <- -log_sigma_sum
  for (pt in ac[["patterns"]]) {
    k <- pt$k
    Rp <- if (k == ac[["d"]]) R else {
      RTMB::matrix(as.vector(R)[pt$gather], k, k)
    }
    zs <- z[pt$rows]
    wg <- autocor_group_w(w, pt)
    if (is.null(nu)) {
      lg <- if (k == 1L) {
        RTMB::dnorm(zs, 0, 1, log = TRUE)
      } else {
        RTMB::dmvnorm(t(RTMB::matrix(zs, k, pt$G)), 0, Rp, log = TRUE)
      }
      ll <- ll + if (is.null(wg)) sum(lg) else sum(wg * lg)
      next
    }
    ll <- ll + mvt_std_loglik(t(RTMB::matrix(zs, k, pt$G)), Rp, nu, wg)
  }
  ll
}

#' The weight of each group of a pattern, read off its first row: a
#' cluster weight (R/sandwich.R) is constant over a group, because
#' `vcov_cluster()` refuses a clustering that splits one. `NULL` for no
#' weights.
#'
#' @noRd
autocor_group_w <- function(w, pt) {
  if (is.null(w)) return(NULL)
  w[pt$rows[(seq_len(pt$G) - 1L) * pt$k + 1L]]
}

#' Log-density of one response under a residual correlation block with a
#' known standard error per row: brms's `normal_time_hom_se_lpdf()` and
#' its relatives, where each group's covariance is `D R D + diag(se^2)`.
#' `res` is `y - mu`, `sg` the marginal sds (one, or one per row) and
#' `se2` the squared standard errors. The added diagonal differs from row
#' to row, so every group has a covariance of its own and is taken alone,
#' at the cost of one `k x k` factorization per group.
#'
#' @noRd
autocor_loglik_se <- function(res, sg, se2, R, ac, nu = NULL, w = NULL) {
  ll <- 0
  one_sg <- length(sg) == 1L
  for (pt in ac[["patterns"]]) {
    k <- pt$k
    Rp <- if (k == ac[["d"]]) R else {
      RTMB::matrix(as.vector(R)[pt$gather], k, k)
    }
    wg <- autocor_group_w(w, pt)
    for (j in seq_len(pt$G)) {
      ix <- pt$rows[(j - 1L) * k + seq_len(k)]
      S <- if (one_sg) sg * sg * Rp else {
        s <- RTMB::matrix(sg[ix], k, 1)
        Rp * (s %*% t(s))
      }
      S <- S + diag(se2[ix], k)
      lg <- if (!is.null(nu)) {
        mvt_std_loglik(RTMB::matrix(res[ix], 1, k), S, nu)
      } else if (k == 1L) {
        RTMB::dnorm(res[ix], 0, sqrt(S[1, 1]), log = TRUE)
      } else {
        RTMB::dmvnorm(RTMB::matrix(res[ix], 1, k), 0, S, log = TRUE)
      }
      ll <- ll + if (is.null(wg)) lg else wg[j] * lg
    }
  }
  ll
}

#' The series of each row of an ar() family block, as an integer per
#' row (`NA` for a row no series holds), read off the block's own
#' bookkeeping: the patterns under the covariance form, the within-group
#' positions under `cov = FALSE`. What `vcov_cluster()` checks a
#' clustering against.
#'
#' @noRd
autocor_row_groups <- function(ac, n) {
  out <- rep(NA_integer_, n)
  if (autocor_is_cond(ac)) {
    # pos_rows[[t]] holds the row at position t of every group that long,
    # in one group order, so its j-th entry is always group j
    for (rows in ac[["pos_rows"]]) out[rows] <- seq_along(rows)
    return(out)
  }
  g0 <- 0L
  for (pt in ac[["patterns"]]) {
    out[pt$rows] <- g0 + rep(seq_len(pt$G), each = pt$k)
    g0 <- g0 + pt$G
  }
  out
}

#' A block with the rows `gone` taken out of its patterns: the density
#' of the rows left is the marginal of the joint one, which is the same
#' block over the time points that remain. That is how a missing
#' response no other density reads integrates out exactly
#' (`mi_ml_frame()`), on `student()` as on `gaussian()`, since a margin
#' of a multivariate t is a multivariate t with the same `nu`. A group
#' with no row left drops out.
#'
#' @noRd
autocor_drop_rows <- function(ac, gone) {
  if (!length(gone) || autocor_is_seam(ac) || autocor_is_cond(ac)) {
    return(ac)
  }
  d <- ac[["d"]]
  cols <- list()
  tsets <- list()
  for (pt in ac[["patterns"]]) {
    k <- pt$k
    # the time index of each position, off the diagonal of the gather
    tset <- (pt$gather[(seq_len(k) - 1L) * (k + 1L) + 1L] - 1L) %/%
      (d + 1L) + 1L
    M <- matrix(pt$rows, k, pt$G)
    for (j in seq_len(pt$G)) {
      keep <- !(M[, j] %in% gone)
      if (!any(keep)) next
      cols[[length(cols) + 1L]] <- M[keep, j]
      tsets[[length(tsets) + 1L]] <- tset[keep]
    }
  }
  key <- vapply(tsets, paste, "", collapse = ",")
  ac[["patterns"]] <- unname(lapply(split(seq_along(cols), key), function(ix) {
    ts <- tsets[[ix[1L]]]
    list(k = length(ts), G = length(ix),
         rows = as.integer(unlist(cols[ix], use.names = FALSE)),
         gather = as.vector(outer(ts, ts, function(a, b) (b - 1L) * d + a)))
  }))
  ac
}

#' Summed log-density of the rows of `tZ` under a standard multivariate
#' Student-t with scale matrix `R` and shape `nu`: brms's
#' `multi_student_t_lpdf(z | nu, 0, R)`, one row per independent draw.
#' The residual scales are NOT in it; a caller that standardized its
#' residuals subtracts their log once. Shared by the within-group
#' residual correlation above and the across-response one (`rescor`).
#' AD-safe.
#'
#' @noRd
mvt_std_loglik <- function(tZ, R, nu, w = NULL) {
  k <- ncol(R)
  G <- nrow(tZ)
  # log|R| comes from the gaussian density at the origin, which avoids
  # needing a Cholesky of an advector matrix
  l0 <- RTMB::dmvnorm(0 * tZ[1, ], 0, R, log = TRUE)
  half_ldet <- -(l0 + 0.5 * k * log(2 * pi))
  qv <- as.vector(((tZ %*% RTMB::solve(R)) * tZ) %*% rep(1, k))
  # both halves have to survive a large nu, which is how this block
  # reduces to its gaussian limit: lgamma_shift_diff() for the head,
  # where the two lgamma() values agree in every leading digit, and
  # log1p() for the tail, which is multiplied by (nu + k) / 2 and so
  # amplifies the rounding of 1 + qv/nu by that same factor
  # `w` weights each draw, a cluster weight of the sandwich's scores
  if (!is.null(w)) {
    return(sum(w) * (lgamma_shift_diff(nu / 2, k / 2) -
                       0.5 * k * (log(nu) + log(pi)) - half_ldet) -
             0.5 * (nu + k) * sum(w * log1p(qv / nu)))
  }
  G * (lgamma_shift_diff(nu / 2, k / 2) -
         0.5 * k * (log(nu) + log(pi)) - half_ldet) -
    0.5 * (nu + k) * sum(log1p(qv / nu))
}

# ---------------------------------------------------------- reporting

#' `varcorr_trans_rows()` for the residual blocks: one row per natural
#' scale parameter, on the scale its interval is built on (Fisher-z for
#' the correlations, the identity for higher-order AR/MA coefficients and
#' for a registered term's bounded parameter, type `"clamped"`), with
#' delta-method standard errors from the `thetaac` block of the outer
#' covariance. Columns `lo` and `hi` hold a clamped parameter's interval,
#' `NA` on every other row, where `varcorr_untrans()` holds its ends.
#'
#' @noRd
autocor_trans_rows <- function(fit) {
  acs <- fit$frame[["autocor"]]
  if (!length(acs)) return(NULL)
  sdr <- sdr_of(fit)
  Vfull <- sdr$cov.fixed
  pos <- which(rownames(Vfull) == "thetaac")
  th <- fit$estimates[["thetaac"]]
  rows <- list()
  for (ac in acs) {
    # a term with no parameter, fcor(), has no row to report
    if (!length(ac[["theta_idx"]])) next
    t0 <- th[ac[["theta_idx"]]]
    Vth <- Vfull[pos[ac[["theta_idx"]]], pos[ac[["theta_idx"]]], drop = FALSE]
    types <- autocor_types(ac)
    lo <- hi <- rep(NA_real_, length(types))
    for (b in autocor_seam_bounded(ac)) {
      lo[b$idx] <- b$lower
      hi[b$idx] <- b$upper
    }
    gfun <- function(tt) {
      v <- unname(autocor_natural(tt, ac))
      ifelse(types == "cor",
             atanh(pmin(pmax(v, -varcorr_cor_clamp), varcorr_cor_clamp)),
             v)
    }
    est0 <- unname(autocor_natural(t0, ac))
    bd <- types == "cor" & abs(est0) >= varcorr_cor_clamp
    est_t <- ifelse(types == "cor", atanh(est0), est0)
    g0 <- gfun(t0)
    J <- vapply(seq_along(t0), function(i) {
      h <- 1e-5 * max(abs(t0[i]), 1)
      tp <- t0; tp[i] <- tp[i] + h
      tm <- t0; tm[i] <- tm[i] - h
      (gfun(tp) - gfun(tm)) / (2 * h)
    }, numeric(length(g0)))
    J <- matrix(J, nrow = length(g0))
    se_t <- sqrt(pmax(diag(J %*% Vth %*% t(J)), 0))
    se_t[bd | !is.finite(est_t) | !is.finite(se_t)] <- NA_real_
    rows[[length(rows) + 1L]] <- data.frame(
      block = ac[["block_label"]], term = names(autocor_natural(t0, ac)),
      type = types, est_t = est_t, se_t = se_t, lo = lo, hi = hi,
      stringsAsFactors = FALSE
    )
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ------------------------------------------- cov = FALSE after the fit
#
# brms's fitted() and predict() under cov = FALSE report the ONE-STEP
# conditional mean: its predictor_ac() runs the same recursion over the
# observed response (prep$ac$Y), so mu at row t carries the observed
# residuals of the rows before it. These helpers give the post-fit
# paths that mean. simulate() does not use them: a fresh replicate has
# no observed past, so it runs the recursion over its own draws
# (sim_autocor_cond()).

#' The response of `newdata`'s rows, which a `cov = FALSE` mean reads:
#' brms's fitted() and predict() on newdata run the recursion over
#' newdata's own response. A missing value is `NA`, and so is every row
#' when newdata has no response column, which brms fills with `NA` too
#' (`validate_newdata(check_response = FALSE)`).
#'
#' @noRd
autocor_cond_newdata_y <- function(ac, rspec, newdata, what) {
  n <- nrow(newdata)
  if (!all(all.vars(rspec$resp_expr) %in% names(newdata))) {
    return(rep(NA_real_, n))
  }
  y <- tryCatch(eval(rspec$resp_expr, newdata, rspec$formula_env),
                error = function(e) NULL)
  if (is.logical(y) && all(is.na(y))) y <- as.numeric(y)
  if (is.null(y) || !is.numeric(y) || length(y) != n) {
    frm_stop(what, " with ", ac[["label"]], " reads the response '",
             deparse1(rspec$resp_expr), "' of newdata: under cov = FALSE ",
             "the mean of a row is a regression on the residuals of the ",
             "rows before it in its group. The response must be numeric, ",
             "with NA where it is not known", call. = FALSE)
  }
  as.numeric(y)
}

#' brms's `.predictor_arma()` on plain numerics: `mu` shifted by the
#' ARMA term of a `cov = FALSE` block, running the recursion in each
#' group's time order. A row whose response is `NA` still leaves a
#' residual for the rows after it: brms fills it with a draw from the
#' family at the row's shifted mean, and `draw(rows, m)` does that here.
#' Without `draw`, the fill is that mean itself, which is the
#' expectation of brms's filled recursion at fixed parameters for the
#' two families `cov = FALSE` takes, gaussian and student, since the
#' shift is linear in the residuals.
#'
#' @noRd
autocor_cond_mu_fill <- function(fit, ac, mu, y, draw = NULL) {
  th <- fit$estimates[["thetaac"]][ac[["theta_idx"]]]
  cf <- autocor_cond_coefs(th, ac)
  n <- length(y)
  mu <- rep_len(as.numeric(mu), n)
  out <- mu
  err <- vector("list", length(ac[["pos_rows"]]))
  for (t in seq_along(ac[["pos_rows"]])) {
    rows <- ac[["pos_rows"]][[t]]
    k <- seq_along(rows)
    sma <- 0
    for (i in seq_len(min(length(cf$ma), t - 1L))) {
      sma <- sma + cf$ma[i] * err[[t - i]][k]
    }
    sar <- 0
    for (i in seq_len(min(length(cf$ar), t - 1L))) {
      sar <- sar + cf$ar[i] * err[[t - i]][k]
    }
    m <- mu[rows] + sma + sar
    yt <- y[rows]
    na <- is.na(yt)
    if (any(na)) {
      yt[na] <- if (is.null(draw)) m[na] else draw(rows[na], m[na])
    }
    err[[t]] <- yt - mu[rows] - sma
    out[rows] <- m
  }
  out
}

#' The distributional parameters of one response on `newdata` for a
#' predictive draw, with brms's treatment of a missing response under
#' `cov = FALSE`: the recursion runs in each group's time order, and a
#' row whose response is `NA` is filled with a draw from the family at
#' its shifted mean before the rows after it read its residual
#' (`.predictor_arma()`). `dpars_fn(fit)` returns the parameters on
#' `newdata` for a fit; it is called on the fit without its
#' `cov = FALSE` terms for the unshifted mean. With no missing response,
#' or no `cov = FALSE` term, it is `dpars_fn(fit)` unchanged, whose
#' mean already reads the observed residuals.
#'
#' Exported for the sampling extension, whose `posterior_predict()` on
#' draws runs the same recursion once per draw.
#'
#' @noRd
arma_cond_fill_dpars <- function(fit, rspec, newdata, dpars_fn) {
  ac <- fit$frame[["autocor"]][[rspec$resp_name]]
  if (is.null(newdata) || !autocor_is_cond(ac)) return(dpars_fn(fit))
  y <- autocor_cond_newdata_y(ac, rspec, newdata,
                              "A prediction on newdata")
  if (!anyNA(y)) return(dpars_fn(fit))
  dpv <- dpars_fn(autocor_cond_strip(fit))
  n <- length(y)
  acn <- autocor_for_newdata(fit, ac, rspec, newdata)
  # every term the filling draw reads, not only trunc(): the fit refuses
  # se() beside cov = FALSE, so trunc() is all a gaussian or student
  # draw can read here today, but a subset is how predict() lost
  # trials() and se() on newdata
  av <- aterms_for_newdata(rspec, newdata)
  extra <- fit_extras(fit, rspec$resp_name)
  draw <- function(rows, m) {
    dpt <- subset_obs(dpv, rows, n)
    dpt[["mu"]] <- m
    sim_response(rspec$family, dpt, subset_obs(av, rows, n),
                 length(rows), extra = extra)
  }
  dpv[["mu"]] <- autocor_cond_mu_fill(fit, acn, dpv[["mu"]], y, draw)
  dpv
}

#' The expected response of one response on `newdata` for ONE posterior
#' draw, filled as brms's `posterior_epred()` fills it under
#' `cov = FALSE`: each missing response is a draw from the family at its
#' shifted mean, so the epred draws carry the spread of the unobserved
#' past. `NULL` when nothing needs filling (no `cov = FALSE` term, or no
#' missing response), and the caller keeps its own route. `dpar = "mu"`
#' returns the filled `mu` itself. Exported for frmtmb.sample: a maximum
#' likelihood fit has no draws to carry the fill through, so `fitted()`
#' fills with the expected value instead.
#'
#' @noRd
arma_cond_fill_epred <- function(fit, rspec, newdata, re_formula,
                                 dpar = NULL) {
  if (is.null(rspec) || is.null(newdata)) return(NULL)
  ac <- fit$frame[["autocor"]][[rspec$resp_name]]
  if (!autocor_is_cond(ac) ||
        !(is.null(dpar) || identical(dpar, "mu"))) {
    return(NULL)
  }
  y <- autocor_cond_newdata_y(ac, rspec, newdata, "A prediction on newdata")
  if (!anyNA(y)) return(NULL)
  dp <- arma_cond_fill_dpars(fit, rspec, newdata, function(f) {
    dpars_natural(f, rspec, newdata, re_formula)
  })
  if (identical(dpar, "mu")) return(dp[["mu"]])
  response_mean(rspec$family, dp, aterms_for_newdata(rspec, newdata))
}

#' A response's in-sample dpars with the `cov = FALSE` shift applied
#' to `mu`, or unchanged for any other response.
#'
#' @noRd
autocor_cond_dpars <- function(fit, resp, dp) {
  lat <- frame_latres(fit$frame)[[resp]]
  if (isTRUE(lat[["aux"]][["on_response"]])) {
    dp[["mu"]] <- as.numeric(dp[["mu"]]) + latres_shift_of(fit, lat)
    return(dp)
  }
  ac <- fit$frame[["autocor"]][[resp]]
  if (!autocor_is_cond(ac)) return(dp)
  dp[["mu"]] <- autocor_cond_mu(fit, ac, dp[["mu"]], mi_values(fit, resp))
  dp
}

#' A response's in-sample dpars with `mu` moved to the mean of the
#' response under its residual term: the `cov = FALSE` shift, or a
#' registry term's mean, `unwhiten()` at zero innovations, which for
#' brms's lag SAR is its `posterior_epred()`, `(I - rho W)^-1 mu`. The
#' draws keep `mu` itself (`autocor_cond_dpars()`), because a registry
#' term's draw applies its own map.
#'
#' @noRd
autocor_mean_dpars <- function(fit, resp, dp) {
  ac <- fit$frame[["autocor"]][[resp]]
  if (autocor_is_seam(ac)) {
    dp[["mu"]] <- autocor_seam_mean(ac, autocor_seam_theta(fit, ac),
                                    dp[["mu"]], dp[["sigma"]])
    return(dp)
  }
  autocor_cond_dpars(fit, resp, dp)
}

#' The responses whose autocorrelation term is brms's default
#' `cov = FALSE` residual regression.
#'
#' Exported for the sampling extension, which has to tell the two forms
#' apart to decide which pointwise log-density a row gets: under
#' `cov = FALSE` a row keeps the family's own density, while a
#' covariance block's row gets the conditional given the rest of its
#' group (`autocor_row_loglik()`). The alternative was for the
#' extension to read `frame$autocor[[r]]$cov` itself, which would make
#' every field of a block into API.
#'
#' @noRd
arma_cond_resp <- function(fit) {
  acs <- fit$frame[["autocor"]] %||% list()
  # a latent term whose AR part joins mu after the inverse link is shifted
  # by the same readers, and has no other reason to appear here
  lats <- Filter(function(bk) isTRUE(bk[["aux"]][["on_response"]]),
                 frame_latres(fit$frame))
  c(character(0), names(acs)[vapply(acs, autocor_is_cond, TRUE)], names(lats))
}

#' Every response's dpar values with the `cov = FALSE` ARMA shift of
#' `mu` applied, and any other response left alone.
#'
#' This is the ONE definition of the shift that the row density reads.
#' The taped objective applies it in the same place, from the same
#' `autocor_cond_shift()`, so a per-draw pointwise log-density built on
#' top of this reproduces the objective rather than approximating it.
#' Safe to call on any fit: with no `cov = FALSE` block it gives `dpv`
#' back unchanged.
#'
#' @noRd
arma_cond_dpars <- function(fit, dpv) {
  for (r in arma_cond_resp(fit)) {
    dpv[[r]] <- autocor_cond_dpars(fit, r, dpv[[r]])
  }
  dpv
}

#' In-sample `mu` of a `cov = FALSE` response on the fitted rows,
#' shifted by its ARMA term, with or without the random effects.
#'
#' @noRd
autocor_cond_mu_values <- function(fit, lp, rspec, ac, use_re) {
  ed <- lp_eta_or_body(fit, lp, NULL, use_re, FALSE)
  mu <- lp[["link"]]$linkinv(ed[["eta"]])
  autocor_cond_mu(fit, ac, mu, mi_values(fit, rspec$resp_name))
}

#' Delta-method standard errors of an in-sample `cov = FALSE` quantity,
#' by central differences.
#'
#' The shifted mean depends on the coefficients twice, through `mu` and
#' through every earlier residual `y - mu`, and on the ARMA
#' coefficients, so the analytic route of `frm_linpred(se.fit = TRUE)`
#' (one design row per prediction) does not describe it. The group
#' effects are differenced one level at a time, never in batches: the
#' shift of a row reads the residuals of other rows, which may belong to
#' other levels, so a row's value is not owned by its own level alone.
#'
#' @noRd
autocor_cond_fd_se <- function(object, f, use_re) {
  # every smooth is in the estimate whatever re_formula says, so its
  # coefficients are differenced whatever re_formula says
  # (smooth_b_idx()); `use_re` still governs the group-level blocks
  b_idx <- if (length(object$estimates[["b"]])) {
    ids <- smooth_b_idx(object)
    if (use_re) ids <- sort(unique(c(ids, re_governed_b(object))))
    if (length(ids)) ids
  }
  se <- fit_fd_se(object, f, b_idx = b_idx)
  if (is.null(se)) {
    return(rep(NA_real_, length(f(object))))
  }
  as.vector(se)
}

#' `frm_linpred()` for the `mu` of a `cov = FALSE` response: brms's
#' one-step mean, in sample or on newdata, where a missing response is
#' filled with its expected value (autocor_cond_mu_fill()).
#'
#' @noRd
linpred_arma_cond <- function(object, lp, rspec, ac, newdata, type, use_re,
                              se.fit, allow_new_levels) {
  if (!is.null(newdata)) {
    ynew <- autocor_cond_newdata_y(ac, rspec, newdata,
                                   "A prediction on newdata")
    # the groups and their time order are newdata's own, as brms reads
    # them from the new Stan data
    acn <- autocor_for_newdata(object, ac, rspec, newdata)
  }
  val_of <- function(fit) {
    m <- if (is.null(newdata)) {
      autocor_cond_mu_values(fit, lp, rspec, ac, use_re)
    } else {
      ed <- lp_eta_or_body(fit, lp, newdata, use_re, allow_new_levels)
      mu_ <- lp[["link"]]$linkinv(ed[["eta"]])
      # a missing response is filled with its expected value, where
      # brms's fitted() averages over filling it with draws; with none
      # missing, the objective's own shift, to the bit
      if (anyNA(ynew)) {
        autocor_cond_mu_fill(fit, acn, mu_, ynew)
      } else {
        autocor_cond_mu(fit, acn, mu_, ynew)
      }
    }
    if (type == "response") m else lp[["link"]]$linkfun(m)
  }
  pad <- function(v) if (is.null(newdata)) napred(object, v) else v
  v <- val_of(object)
  if (!se.fit) return(pad(v))
  se <- autocor_cond_fd_se(object, val_of, use_re)
  if (!is.null(newdata)) {
    # a new row's me() draw reaches this row and, through its residual, the row
    # after it, and each latent is a draw of its own: moved one at a time.
    # brms's
    # draws read sd 0.364, 0.478, 0.479, 0.476 on a four-row series
    ed <- lp_eta_design(object, lp, newdata, use_re, allow_new_levels)
    key <- linpred_key(lp[["resp"]], lp[["dpar"]])
    move <- function(h) {
      sh <- object
      sh[["eta_shift"]] <- list(by_key = stats::setNames(list(h), key))
      val_of(sh)
    }
    for (e in ed[["me_parts"]]) {
      for (l in unique(e$J)) {
        h <- ifelse(e$J == l, e$g * e$sd, 0)
        se <- sqrt(se^2 + ((move(h) - move(-h)) / 2)^2)
      }
    }
  }
  list(fit = pad(v), se.fit = pad(se))
}

#' A fit with its `cov = FALSE` terms removed, which is brms's
#' `incl_autocor = FALSE`: conditional_effects() and emmeans() in brms
#' 2.23.0 both pass it, so their curves are the regression part of `mu`
#' alone, over a grid that has no response to regress on. A covariance
#' term of `ar()`, `ma()`, `arma()`, `cosy()` or `unstr()` stays in the
#' frame; a grid path never reads it, so its draws are iid at the dpar
#' `sigma`, which under `ar()`, `ma()` and `arma()` is the innovation
#' sd, as brms draws them.
#'
#' @noRd
autocor_cond_strip <- function(fit) {
  fit <- autocor_cond_strip_latent(fit)
  acs <- fit$frame[["autocor"]]
  if (!length(acs)) return(fit)
  # brms's incl_autocor = FALSE drops every autocorrelation term, so a
  # registry term goes too: its mean on a grid is mu, with no matrix
  # over the grid's rows
  cond <- vapply(acs, function(ac) {
    autocor_is_cond(ac) || autocor_is_seam(ac)
  }, TRUE)
  if (!any(cond)) return(fit)
  fit$frame[["autocor"]] <- acs[!cond]
  fit
}

#' Estimated within-group residual correlation matrix
#'
#' The correlation matrix `R` of the `ar()`, `ma()`, `arma()`, `cosy()`
#' or `unstr()` term of a fit, over the model's time levels. The
#' residual covariance of a group is `D R D` restricted to the time
#' points that group has, with `D` the diagonal matrix of that group's
#' marginal residual sds: its `sigma` values (from [sigma()] or
#' `frm_linpred(dpar = "sigma")`) under `cosy()` and `unstr()`, and
#' those values times the square root of the process variance at unit
#' innovation variance under `ar()`, `ma()` and `arma()`, whose `sigma`
#' is the innovation sd ([frmtmb-autocor], "The scale of `sigma`").
#' For `fcor()` and a term
#' another package registers (frmtmb.spatial's `sar()`), it is the
#' residual covariance divided by `sigma^2`, over the fitted rows: `M`
#' for `fcor()`, \eqn{((I - \rho W)'(I - \rho W))^{-1}} for `sar()`.
#' On a family with no residual it is the correlation of the latent
#' residuals ([frmtmb-autocor], "Latent residuals"), at the lag of each pair
#' of positions in a group. Under `cov = FALSE` there the latents are a moving
#' average of independent ones, so it is 0 beyond lag `p`.
#'
#' @param fit A `frmtmb_fit`.
#' @param resp Response name, for a multivariate fit.
#' @return A correlation matrix with the time levels as dimnames, or
#'   `NULL` when the fit has no residual correlation term.
#' @seealso [rescor_matrix()] for the ACROSS-response residual
#'   correlation of a `rescor = TRUE` fit, which is a different
#'   structure and cannot be combined with this one.
#' @examples
#' set.seed(1)
#' d <- expand.grid(week = 1:5, subj = factor(1:25))
#' e <- as.vector(apply(matrix(rnorm(125), 5, 25), 2, function(z) {
#'   as.vector(stats::filter(z, 0.6, "recursive"))
#' }))
#' d$x <- rnorm(125)
#' d$y <- 1 + 0.5 * d$x + e
#' fit <- frm(bf(y ~ x + ar(week, subj, cov = TRUE)) + gaussian(),
#'            data = d)
#' autocor_matrix(fit)
#' @export
autocor_matrix <- function(fit, resp = NULL) {
  acs <- frame_ac_terms(fit$frame)
  if (!length(acs)) return(NULL)
  require_fit_packages(fit)
  ac <- if (is.null(resp)) acs[[1L]] else acs[[resp]]
  if (is.null(ac)) {
    frm_stop("autocor_matrix(): no residual correlation term for response '",
             resp, "'", call. = FALSE)
  }
  if (autocor_is_cond(ac) && !isTRUE(ac[["latent"]])) {
    frm_stop("autocor_matrix(): ", ac[["label"]], " is the cov = FALSE ",
             "form, a regression of each row on the earlier residuals of ",
             "its group. It conditions on each group's first rows and ",
             "so defines no correlation matrix over the time points. The ",
             "coefficients are in summary() and confint_varcorr(); fit ",
             "cov = TRUE for the marginal correlation matrix",
             call. = FALSE)
  }
  th <- fit$estimates[[ac_comp(ac)]][ac[["theta_idx"]]]
  # a latent cosy reads its own chart, on (0, 1)
  R <- if (isTRUE(ac[["latent"]]) && identical(ac[["struct"]], "cosy")) {
    rho <- latres_coefs(th, list(kind = "cosy"))$rho
    diag(1 - rho, ac[["d"]]) + rho
  } else if (autocor_is_cond(ac)) {
    # a moving average of independent latents, by lag
    cf <- c(1, latres_coefs(th, list(kind = "condar"))$ar)
    acv <- vapply(0:(ac[["d"]] - 1L), function(k) {
      if (k >= length(cf)) return(0)
      sum(cf[seq_len(length(cf) - k)] * cf[(k + 1L):length(cf)])
    }, 0)
    matrix(acv[abs(outer(seq_len(ac[["d"]]), seq_len(ac[["d"]]), "-")) + 1L],
           ac[["d"]], ac[["d"]]) / acv[1L]
  } else {
    autocor_cor(th, ac)
  }
  R <- as.matrix(R)
  dimnames(R) <- list(ac[["time_levels"]], ac[["time_levels"]])
  R
}

#' Per-group residual draws for `simulate()`: the group's correlation
#' submatrix, Cholesky-factorized off the tape, applied to standard
#' normal (or scaled-t) innovations and scattered back to the rows.
#'
#' @noRd
autocor_draw_resid <- function(ac, R, sigma, n, nu = NULL, se = NULL) {
  if (!is.null(se)) return(autocor_draw_resid_se(ac, R, sigma, n, nu, se))
  e <- numeric(n)
  for (pt in ac[["patterns"]]) {
    k <- pt$k
    Rp <- if (k == ac[["d"]]) R else {
      matrix(as.vector(R)[pt$gather], k, k)
    }
    L <- t(chol(Rp))
    Z <- L %*% matrix(stats::rnorm(k * pt$G), k, pt$G)
    if (!is.null(nu)) {
      # multivariate t: one chi-square scaling per GROUP, not per row
      Z <- Z * rep(sqrt(nu / stats::rchisq(pt$G, nu)), each = k)
    }
    e[pt$rows] <- as.vector(Z)
  }
  e * sigma
}

#' `autocor_draw_resid()` with a known standard error per row: each
#' group's covariance is `D R D + diag(se^2)`, the sum of the correlated
#' residual and an independent error of sd `se`. Under `student()` the
#' one chi-square of the group scales both, because brms's
#' `multi_student_t()` takes the summed matrix as its scale.
#'
#' @noRd
autocor_draw_resid_se <- function(ac, R, sigma, n, nu, se) {
  e <- numeric(n)
  sigma <- rep_len(sigma, n)
  se <- rep_len(se, n)
  for (pt in ac[["patterns"]]) {
    k <- pt$k
    Rp <- if (k == ac[["d"]]) R else {
      matrix(as.vector(R)[pt$gather], k, k)
    }
    L <- t(chol(Rp))
    Z <- (L %*% matrix(stats::rnorm(k * pt$G), k, pt$G)) * sigma[pt$rows] +
      se[pt$rows] * matrix(stats::rnorm(k * pt$G), k, pt$G)
    if (!is.null(nu)) {
      Z <- Z * rep(sqrt(nu / stats::rchisq(pt$G, nu)), each = k)
    }
    e[pt$rows] <- as.vector(Z)
  }
  e
}

# ------------------------------------ autocorrelation terms as objects

#' Autocorrelation terms outside a formula
#'
#' `ar()`, `ma()`, `arma()`, `cosy()`, `unstr()` and `fcor()` are read
#' inside a model formula, as in `bf(y ~ x + ar(week, subj))`, and the
#' formula is where they belong. The functions also exist on their own,
#' as they do in brms, so that a call outside a formula returns the term
#' rather than an error that the function does not exist.
#' [frmtmb-autocor] describes what each term fits.
#'
#' brms gives two ways to write the terms apart from the location
#' formula, and frmtmb reads both: the `autocor` argument of [bf()],
#' `bf(y ~ x, autocor = ~ ar(week, subj))`, and `acformula()` added to
#' a formula, `bf(y ~ x) + acformula(~ ar(week, subj))`. Each adds the
#' terms to the location formula, so both fit the model
#' `bf(y ~ x + ar(week, subj))`. They are also the only way to give a
#' nonlinear model a term, `bf(y ~ a * exp(b * x), a + b ~ 1, nl = TRUE,
#' autocor = ~ ar(week, subj))`: the body's value is the mean the term
#' reads, and a term written in the body is refused, because a body is
#' evaluated and not read as terms. On a body, a later term replaces an
#' earlier one, as in brms, where a linear formula refuses two. A term
#' object added to a formula, as in
#' `bf(y ~ x) + ar(week, subj)`, is refused with brms's own message,
#' because brms refuses it.
#'
#' @param time The time variable. `NA` takes the row order within each
#'   group.
#' @param gr The grouping variable. `NA` puts all rows in one group.
#' @param p,q The autoregressive and moving-average orders.
#' @param cov `FALSE`, the brms default, for the regression on earlier
#'   residuals; `TRUE` for the residual covariance matrix. See
#'   [frmtmb-autocor].
#' @param M For `fcor()`, the name of the known residual correlation or
#'   covariance matrix over the observations, which belongs in `data2`.
#' @param autocor A one-sided formula of autocorrelation terms.
#' @param resp The response the terms belong to, for a multivariate
#'   formula.
#' @return `ar()`, `ma()`, `arma()`, `cosy()`, `unstr()` and `fcor()`
#'   return an object of class `frmtmb_ac_term` holding the term as a
#'   call. `acformula()` returns the one-sided formula with class
#'   `frmtmb_acformula`.
#' @examples
#' ar(week, subj, p = 2)
#' f <- bf(y ~ x) + acformula(~ ar(week, subj))
#' f$formula
#' bf(y ~ x, autocor = ~ cosy(week, subj))$formula
#' try(bf(y ~ x) + ar(week, subj))
#' @family autocorrelation
#' @name autocor-terms
NULL

#' An autocorrelation term object: the call as a formula would hold it.
#'
#' @noRd
ac_term_object <- function(fn, cl) {
  cl[[1L]] <- as.name(fn)
  structure(list(term = cl, label = deparse1(cl)),
            class = "frmtmb_ac_term")
}

#' @rdname autocor-terms
#' @export
ar <- function(time = NA, gr = NA, p = 1, cov = FALSE) {
  ac_term_object("ar", sys.call())
}

#' @rdname autocor-terms
#' @export
ma <- function(time = NA, gr = NA, q = 1, cov = FALSE) {
  ac_term_object("ma", sys.call())
}

#' @rdname autocor-terms
#' @export
arma <- function(time = NA, gr = NA, p = 1, q = 1, cov = FALSE) {
  ac_term_object("arma", sys.call())
}

#' @rdname autocor-terms
#' @export
cosy <- function(time = NA, gr = NA) {
  ac_term_object("cosy", sys.call())
}

#' @rdname autocor-terms
#' @export
unstr <- function(time, gr) {
  ac_term_object("unstr", sys.call())
}

#' @rdname autocor-terms
#' @export
fcor <- function(M) {
  ac_term_object("fcor", sys.call())
}

#' @export
print.frmtmb_ac_term <- function(x, ...) {
  frm_check_dots(...)
  cat("Autocorrelation term ", x[["label"]], "\n", sep = "")
  invisible(x)
}

#' @rdname autocor-terms
#' @export
acformula <- function(autocor, resp = NULL) {
  terms_ <- ac_formula_terms(autocor)
  if (!is.null(resp) &&
        (!is.character(resp) || length(resp) != 1L || is.na(resp))) {
    frm_stop("acformula(resp = ) takes one response name", call. = FALSE)
  }
  out <- stats::as.formula(call("~", Reduce(function(a, b) {
    call("+", a, b)
  }, terms_)), env = environment(autocor) %||% parent.frame())
  structure(out, resp = resp, class = c("frmtmb_acformula", "formula"))
}

#' The autocorrelation terms of a one-sided formula, refused in brms's
#' words when it holds none, and by name when it holds anything else,
#' which brms would drop without a word.
#'
#' @noRd
ac_formula_terms <- function(autocor) {
  if (!inherits(autocor, "formula") || length(autocor) != 2L) {
    frm_stop("'autocor' must be a one-sided formula of autocorrelation ",
             "terms, e.g. ~ ar(week, subj)", call. = FALSE)
  }
  split_ <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("+")) && length(e) == 3L) {
      c(split_(e[[2L]]), split_(e[[3L]]))
    } else list(e)
  }
  tms <- split_(autocor[[2L]])
  # a term an extension supplies (sar()), written while it is not
  # loaded, is refused by its package's name, as in the formula itself
  for (t in tms) check_extension_specials(t)
  is_ac <- vapply(tms, function(t) {
    is.call(t) && as.character(t[[1L]])[1L] %in% autocor_term_names()
  }, NA)
  if (!any(is_ac)) {
    frm_stop("'autocor' must contain at least one autocorrelation term.",
             call. = FALSE)
  }
  if (!all(is_ac)) {
    frm_stop("'autocor' takes autocorrelation terms only (",
             paste0(autocor_term_names(), "()", collapse = ", "), "); '",
             paste(vapply(tms[!is_ac], deparse1, ""), collapse = "', '"),
             "' belongs in the model formula", call. = FALSE)
  }
  tms
}

#' A formula with autocorrelation terms added to its right-hand side,
#' which is what brms's `autocor` argument does to the formula of `mu`.
#'
#' @noRd
add_ac_terms <- function(f, autocor) {
  tms <- ac_formula_terms(autocor)
  rhs <- f[[length(f)]]
  for (t in tms) rhs <- call("+", rhs, t)
  f[[length(f)]] <- rhs
  f
}

#' Autocorrelation structures of a fit (deprecated)
#'
#' brms's deprecated accessor. brms has stored the autocorrelation
#' terms in the formula since version 2.11, and `autocor()` on such a
#' fit returns `NULL` with a deprecation warning. frmtmb returns the
#' same. The terms are in [formula()]; [autocor_matrix()] gives the
#' estimated residual correlation matrix.
#'
#' @param object A `frmtmb_fit`.
#' @param resp Response names, checked against the fit's responses.
#' @param ... Refused by name: the method takes no other argument.
#' @return `NULL`, with a warning.
#' @examples
#' set.seed(1)
#' d <- expand.grid(week = 1:4, subj = factor(1:10))
#' d$y <- rnorm(40)
#' fit <- frm(bf(y ~ 1 + ar(week, subj)), data = d)
#' suppressWarnings(autocor(fit))
#' @export
autocor <- function(object, ...) UseMethod("autocor")

#' @rdname autocor
#' @exportS3Method brms::autocor
#' @export
autocor.frmtmb_fit <- function(object, resp = NULL, ...) {
  frm_check_dots(...)
  frm_warning("Method 'autocor' is deprecated and will be removed in the ",
              "future.", call. = FALSE)
  brms_validate_resp(object, resp)
  NULL
}
