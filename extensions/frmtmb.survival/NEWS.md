# frmtmb.survival 0.6.2

* The error of `cox()` for a response with too few times now says "fewer
  distinct observed times", since the count includes censored times.

# frmtmb.survival 0.6.1

Needs frmtmb 0.90.0. The families state their tier with the `tier`
argument of `frmtmb_family()`, which frmtmb 0.90.0 adds.

* `cox()` and `royston_parmar()` state tier T2. Without the statement,
  frmtmb 0.90.0 reads an extension family as tier U, and the
  certificate's scope says less than it can.

# frmtmb.survival 0.6.0

Needs frmtmb 0.89.0. The code calls `frm_warning()` with the `cert`
argument, which frmtmb 0.89.0 adds. The tests catch the condition
classes of the certificate of a fit (`frmtmb_cert_edge`), which replace
the classes they caught before.

* BREAKING: a `royston_parmar()` fit with observed rows where no hazard
  exists is now "short" in its certificate (reason "rp_floored"). The
  estimate is a maximum of the floored pseudo-likelihood, not of a
  density. Before, the fit warned but read "certified". The warning
  text is unchanged, and it is now of class `frmtmb_cert_short`.

# frmtmb.survival 0.5.0

Needs frmtmb 0.87.0: `refit()` of a `cox()` fit reads that core's
`refit()`, which builds a family's rows again from the new response.

* BREAKING: `cox()` places the default internal knots of its baseline
  hazard on quantiles of the event times only, as brms 2.24.0 does
  (brms#1898). Before, the quantiles were of all times, censored ones too,
  so heavy censoring, or censoring far past the last event, moved the
  knots to where no event is. The boundary knots still span all times.
  The basis equals brms 2.24.0's `standata()` (`Zbhaz`, `Zcbhaz` and
  the knots), and the log likelihood equals brms 2.24.0's `log_lik()`
  at brms's draws, on designs with most rows censored and with
  censoring times far past the last event.
* BREAKING: the quantiles are computed as `splines2::mSpline()`
  computes them, which brms uses. Where they repeat exactly, which
  tied event times can make them do, or where one reaches a boundary
  knot, `cox()` spaces the internal knots evenly between the boundary
  knots and warns, as brms does. Before, it kept the repeated knots.
  Some tied times, such as three events at 1.7, cannot be stored
  exactly in binary. There, splines2's arithmetic can give two
  quantiles that differ in the last stored digit. They are then
  distinct, and are kept, as brms keeps them.
* Where no row is an exact event, `cox()` places the knots on
  quantiles of all the times and warns, as brms 2.24.0 does.
* BREAKING: `refit()` of a `cox()` fit builds the baseline's rows
  again from the new response, on the fit's knots. Before, it kept the
  old times' rows, so the refit was silently another model. A new time outside
  the fit's boundary knots is refused.

# frmtmb.survival 0.4.1

Needs frmtmb 0.85.0: its tests read `ranef()` in
brms's shape, one array per grouping factor. No change to the
package's code.

# frmtmb.survival 0.4.0

* BREAKING: Needs frmtmb 0.84.0, which renames the CDF slot of
  `frmtmb_family()` from `lcdf` to `cdf`. `cox()` and `royston_parmar()`
  fill `cdf`. A read of `cox()$lcdf` now stops with an error that names
  `cdf`.

# frmtmb.survival 0.3.0

* BREAKING: The upper boundary knot of `cox()`'s baseline covers every
  upper bound the likelihood reads: the upper bound of an
  interval-censored row and a `trunc(ub = )` bound, not only the
  response. The default upper knot widens to such a bound, and
  `Boundary.knots` (or `bhaz(Boundary.knots = )`) whose upper knot
  misses one are refused. Before, a bound past the knot was held at the
  knot without a word, which says that no hazard accrues after it. A
  `trunc(lb = )` bound, as in delayed entry, does not move the knots:
  below the lower knot the model has no hazard, so the cumulative
  hazard there is exactly 0. A fit without an upper bound past the data
  keeps brms's default knots.

# frmtmb.survival 0.2.3

* `royston_parmar()` takes `trunc(lb = )` at or below 0, which is no
  truncation for a survival time: the fit is the one without the bound.
  Before, the fit stopped with a `NaN` gradient, because the
  distribution function read `log(lb)`.

# frmtmb.survival 0.2.2

* The package code does not use the global assignment operator `<<-`,
  which rOpenSci's pkgcheck refuses. `bhaz()`'s argument reader passes
  the arguments it has read from one step to the next. The results do
  not change.

# frmtmb.survival 0.2.1

## Other changes

* `frm_compat()` by `nl`: `cox` and `royston_parmar` are "works". A body
  with a level of its own reaches the linear maximum.

# frmtmb.survival 0.2.0

Needs frmtmb 0.75.0, whose `frmtmb_register_aterm(option =)` this
package calls when it loads.

## New features

* **brms's `bhaz()` addition term.** `time | cens(c) + bhaz(df = 6) ~ x`
  with `family = cox()` is the model of `cox(df = 6)`: the two fits have
  `identical()` log likelihoods, estimates and covariance matrices.
  `bhaz()` takes brms 2.23.0's arguments `df`, `degree`, `intercept`,
  `knots` and `Boundary.knots`, and sets the argument of the same name
  of `cox()`. Its basis equals the `Zbhaz` and `Zcbhaz` of brms's
  `standata()` to 6.7e-16 of their size or less (the largest difference
  over the largest entry). At each of 1000 posterior draws of three brms
  fits, the log likelihood equals the sum of brms's `log_lik()` to
  1.5e-16 of its size.

* **`cox(knots =, Boundary.knots =)`** set the internal and the boundary
  knots of the baseline basis, which only `bhaz()` could set in brms.
  With `knots`, `df` is `length(knots) + degree + intercept` and need
  not be given.

### Where `bhaz()` differs from brms

* An argument that `bhaz()` and `cox()` both set must have one value.
  `bhaz(df = 6)` with `family = cox(df = 5)` stops and names the two.
  `df` and `knots` that disagree stop too, in either place: brms ignores
  `df` when `knots` is given. The basis is checked after the two are
  merged, so `cox(df = 3)` with `bhaz(intercept = FALSE)` fits.

* `bhaz(gr = g)`, brms's stratified Cox model with one baseline per
  level of `g`, stops. The message says that `cox()` has one baseline.
  It tells you to fit each stratum as a model of its own, or to add `g`
  to the formula. An unnamed first argument, `bhaz(g)`, is `gr` as in
  brms; `bhaz(6)`, which brms reads as one stratum named 6, stops and
  suggests `bhaz(df = 6)`.

* A shortened argument name that brms reads is read the same way:
  `bhaz(d = 6)` is `df = 6`, `kn =` is `knots`, `deg =` is `degree`. A
  name that brms drops without a message stops and names the argument
  that was probably meant: `bhaz(int = FALSE)` and `bhaz(inter = FALSE)`
  (brms keeps the intercept), `bhaz(Bound = c(0, 30))` (brms keeps the
  default boundary knots). Other names brms does not document, such as
  `bhaz(foo = 1)`, stop too. `warn.outside` is taken and has no effect,
  as in brms.

* Boundary knots that do not cover every observed time stop. brms
  extrapolates the basis past them. With `Boundary.knots = c(0.5, 10)`
  on times from 0.0044 to 14.4, 62 rows lie below the lower knot and 1
  above. At equal weights, brms's cumulative baseline hazard reaches -1.08
  there, so the survivor function exceeds one. The hazard is negative
  for some weights.

## Other changes

* `cox(bhaz = list(df = 6))`, the spelling of brms before 2.22.0, stops
  with the spellings to use instead. Before, it stopped with "unused
  argument". brms 2.23.0's `cox()` has no `bhaz` argument either.

* A `df` below `degree + intercept` is still refused when the model is
  fitted, and the message now gives the right minimum without an
  intercept: "df must be at least degree (3) without an intercept".

# frmtmb.survival 0.1.0

The first release. It holds the survival families that were in two
other packages, so that each has one home. Needs frmtmb 0.74.0, whose
`frmtmb_family()` takes `simplex_pars =` and `aterm_data =`.

## Breaking changes

* **`cox()` and `cox_baseline()` moved here from frmtmb.** Load this
  package with `library(frmtmb.survival)`, which attaches frmtmb as
  well. `family = "cox"` and `brmsfamily("cox")` reach this package's
  `cox()` once it is loaded, and without it stop with a message that
  names it. A `cox()` fit is `identical()` to one from frmtmb 0.73.0, in
  its log likelihood, estimates and standard errors.

* **`royston_parmar()` and `rp_floored()` moved here from
  frmtmb.spline**, which is retired, with the article "How to fit a
  flexible parametric survival model". A fit is `identical()` to one
  from frmtmb.spline 0.10.2. The curve functions that read a fit,
  `frm_curve()`, `frm_curve_deriv()` and `frm_curve_feature()`, are in
  frmtmb now. They still refuse a fit whose cumulative hazard is not
  monotone, through the family's `post$curve_check` hook.

* The refusals of these functions carry the class
  `frmtmb_survival_error`. They carried `frmtmb_error` (`cox()`) and
  `frmtmb_spline_error` (`royston_parmar()`) before. All of them still
  carry `frmtmb_error`.

* frmtmb.spline's NEWS, the history of `royston_parmar()` before the
  move, is the article "History of frmtmb.spline" on this package's
  site.
