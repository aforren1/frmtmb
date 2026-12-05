# brms's bhaz() addition term. brms 2.24.0 writes the basis of the
# cox() baseline on the response side, time | bhaz(df = 6) ~ x, and
# this package takes it as an option of cox() through
# frmtmb_register_aterm(option =). Each spelling must give the fit of
# the cox() argument of the same name, and what brms takes and this
# family cannot fit, bhaz(gr = ), must be refused by name.

bhaz_data <- function(seed = 11, n = 200) {
  set.seed(seed)
  x <- stats::rnorm(n)
  tt <- stats::rexp(n, exp(-0.5 + 0.7 * x))
  ct <- stats::rexp(n, 0.2)
  data.frame(time = pmin(tt, ct), cens = as.numeric(tt > ct), x = x,
             g = factor(rep(c("a", "b", "c", "d"), length.out = n)),
             z = stats::rnorm(n))
}

# the two spellings are one model: the same objective, so the same fit
# to the last bit
expect_same_fit <- function(a, b) {
  expect_identical(logLik(a), logLik(b))
  expect_identical(a$estimates, b$estimates)
  expect_identical(vcov(a), vcov(b))
}

test_that("bhaz() gives the fit of the cox() argument of the same name", {
  dd <- bhaz_data()
  pairs <- list(
    list(time | cens(cens) + bhaz(df = 6) ~ x, cox(df = 6)),
    list(time | cens(cens) + bhaz(knots = c(0.5, 1.1),
                                  Boundary.knots = c(0, 16)) ~ x,
         cox(knots = c(0.5, 1.1), Boundary.knots = c(0, 16))),
    list(time | cens(cens) + bhaz(Boundary.knots = c(0, 16)) ~ x,
         cox(Boundary.knots = c(0, 16))),
    list(time | cens(cens) + bhaz(df = 5, degree = 2,
                                  intercept = FALSE) ~ x,
         cox(df = 5, degree = 2, intercept = FALSE)))
  for (p in pairs) {
    a <- frm(bf(p[[1L]]), family = cox(), data = dd)
    b <- frm(bf(time | cens(cens) ~ x), family = p[[2L]], data = dd)
    expect_same_fit(a, b)
  }
  # and the basis is what was asked for, not the default one
  a <- frm(bf(time | cens(cens) + bhaz(df = 6) ~ x), family = cox(),
           data = dd)
  expect_length(cox_baseline(a), 6L)
  k <- frm(bf(time | cens(cens) + bhaz(knots = c(0.5, 1.1)) ~ x),
           family = cox(), data = dd, dry_run = "frame")
  sp <- k$aterm_values$time$bhaz_spec
  expect_identical(sp$internal, c(0.5, 1.1))
  expect_identical(ncol(k$aterm_values$time$Zbhaz), 6L)
})

test_that("without bhaz(), or with only its defaults, cox() is unchanged", {
  # the absent case: the term must change nothing it does not name
  dd <- bhaz_data(seed = 12)
  ref <- frm(bf(time | cens(cens) ~ x), family = cox(), data = dd)
  expect_same_fit(frm(bf(time | cens(cens) + bhaz() ~ x), family = cox(),
                      data = dd), ref)
  expect_same_fit(frm(bf(time | cens(cens) + bhaz(gr = NA) ~ x),
                      family = cox(), data = dd), ref)
  expect_same_fit(frm(bf(time | cens(cens) + bhaz(df = 5) ~ x),
                      family = cox(), data = dd), ref)
  expect_length(cox_baseline(ref), 5L)
  # a cox() argument bhaz() does not name is kept
  r6 <- frm(bf(time | cens(cens) ~ x), family = cox(df = 6), data = dd)
  expect_same_fit(frm(bf(time | cens(cens) + bhaz() ~ x),
                      family = cox(df = 6), data = dd), r6)
  # and one it names with the same value agrees
  expect_same_fit(frm(bf(time | cens(cens) + bhaz(df = 6) ~ x),
                      family = cox(df = 6), data = dd), r6)
  # the string and brmsfamily() spellings of the family take it too
  expect_same_fit(frm(bf(time | cens(cens) + bhaz(df = 6) ~ x),
                      family = "cox", data = dd), r6)
  expect_same_fit(frm(bf(time | cens(cens) + bhaz(df = 6) ~ x),
                      family = brmsfamily("cox"), data = dd), r6)
})

test_that("bhaz() reads its arguments in the formula's environment", {
  dd <- bhaz_data(seed = 13)
  kn <- c(0.5, 1.1)
  a <- frm(bf(time | cens(cens) + bhaz(knots = kn) ~ x), family = cox(),
           data = dd)
  b <- frm(bf(time | cens(cens) ~ x), family = cox(knots = c(0.5, 1.1)),
           data = dd)
  expect_same_fit(a, b)
  # the knots are not a data column
  expect_false("kn" %in% a$frame$data_vars)
  expect_error(frm(bf(time | cens(cens) + bhaz(df = nope) ~ x),
                   family = cox(), data = dd),
               "bhaz(): cannot evaluate df = nope", fixed = TRUE)
})

test_that("a bhaz() fit survives update() and new data", {
  dd <- bhaz_data(seed = 14)
  a <- frm(bf(time | cens(cens) + bhaz(df = 6) ~ x), family = cox(),
           data = dd)
  up <- update(a, . ~ . + z)
  ref <- frm(bf(time | cens(cens) ~ x + z), family = cox(df = 6),
             data = dd)
  expect_same_fit(up, ref)
  nd <- dd[1:5, ]
  expect_identical(frm_linpred(a, newdata = nd, type = "link"),
                   frm_linpred(frm(bf(time | cens(cens) ~ x),
                                   family = cox(df = 6), data = dd),
                               newdata = nd, type = "link"))
})

test_that("bhaz() and cox() that disagree are refused by name", {
  dd <- bhaz_data(seed = 15)
  fo <- function(lhs) stats::as.formula(paste(lhs, "~ x"))
  expect_error(frm(bf(fo("time | cens(cens) + bhaz(df = 6)")),
                   family = cox(df = 5), data = dd),
               "bhaz(df = 6) and cox(df = 5) set the baseline basis twice",
               fixed = TRUE)
  expect_error(frm(bf(fo("time | bhaz(degree = 2)")),
                   family = cox(degree = 3), data = dd),
               "bhaz(degree = 2) and cox(degree = 3)", fixed = TRUE)
  expect_error(frm(bf(fo("time | bhaz(knots = c(0.5, 1.1))")),
                   family = cox(knots = c(0.5, 1.2)), data = dd),
               "bhaz(knots = c(0.5, 1.1)) and cox(knots = c(0.5, 1.2))",
               fixed = TRUE)
  # df and knots size one basis, so the two must agree wherever each
  # is written; brms ignores df when knots is given
  expect_error(frm(bf(fo("time | bhaz(df = 8, knots = c(0.5, 1.1))")),
                   family = cox(), data = dd),
               "bhaz(df =) is 8, and bhaz(knots =) gives 2 internal knots",
               fixed = TRUE)
  expect_error(frm(bf(fo("time | bhaz(knots = c(0.5, 1.1))")),
                   family = cox(df = 4), data = dd),
               "cox(df =) is 4, and bhaz(knots =) gives 2", fixed = TRUE)
  expect_error(cox(df = 4, knots = c(0.5, 1.1)),
               "cox(df =) is 4, and cox(knots =) gives 2", fixed = TRUE)
  # the absent case: knots that agree with df are taken
  expect_same_fit(frm(bf(fo("time | bhaz(df = 6, knots = c(0.5, 1.1))")),
                      family = cox(), data = dd),
                  frm(bf(time ~ x), family = cox(knots = c(0.5, 1.1)),
                      data = dd))
})

test_that("bhaz(gr = ), a stratified baseline, is refused by name", {
  dd <- bhaz_data(seed = 16)
  for (lhs in c("time | cens(cens) + bhaz(gr = g)", "time | bhaz(g)",
                "time | bhaz(gr = g, df = 4)")) {
    expect_error(frm(bf(stats::as.formula(paste(lhs, "~ x"))),
                     family = cox(), data = dd),
                 "a baseline hazard of its own (a stratified Cox model)",
                 fixed = TRUE)
  }
  e <- tryCatch(frm(bf(time | bhaz(gr = g) ~ x), family = cox(),
                    data = dd), error = function(e) e)
  # it says what to do instead
  expect_match(conditionMessage(e), "Fit each stratum as a model of its own",
               fixed = TRUE)
  expect_match(conditionMessage(e), "or add g to the formula", fixed = TRUE)
  expect_s3_class(e, "frmtmb_survival_error")
})

test_that("bhaz() refuses what it cannot fit, by name", {
  dd <- bhaz_data(seed = 17)
  fo <- function(lhs) bf(stats::as.formula(paste(lhs, "~ x")))
  expect_error(frm(fo("time | bhaz(foo = 1)"), family = cox(), data = dd),
               "bhaz() takes brms's arguments for the baseline basis",
               fixed = TRUE)
  # brms extrapolates past boundary knots inside the data, to a hazard
  # that can be negative
  expect_error(frm(fo("time | bhaz(Boundary.knots = c(0.5, 10))"),
                   family = cox(), data = dd),
               "must cover every observed time", fixed = TRUE)
  expect_error(frm(fo("time | bhaz(knots = c(0.5, 20))"), family = cox(),
                   data = dd),
               "must lie strictly inside its boundary knots", fixed = TRUE)
  expect_error(cox(knots = c(0.5, 20), Boundary.knots = c(0, 16)),
               "must lie strictly inside its boundary knots", fixed = TRUE)
  expect_error(cox(knots = c(1, 1)), "takes distinct finite numbers",
               fixed = TRUE)
  expect_error(cox(Boundary.knots = c(2, 1)),
               "takes two finite numbers", fixed = TRUE)
  expect_error(frm(fo("time | bhaz(df = 3)"), family = cox(), data = dd),
               "bhaz(): df must be at least degree + 1 (4)", fixed = TRUE)
  # cox() alone is refused before the fit, at frame assembly; the
  # constructor leaves it to the merge with a bhaz() that may follow
  expect_error(frm(fo("time"), family = cox(df = 3), data = dd,
                   dry_run = "frame"),
               "cox(): df must be at least degree + 1 (4)", fixed = TRUE)
  expect_error(frm(fo("time"), family = cox(df = 2, intercept = FALSE),
                   data = dd, dry_run = "frame"),
               "cox(): df must be at least degree (3) without an intercept",
               fixed = TRUE)
  expect_error(frm(fo("time | bhaz(degree = 4)"), family = cox(df = 4),
                   data = dd, dry_run = "frame"),
               "bhaz(): df must be at least degree + 1 (5)", fixed = TRUE)
  # brms truncates a fractional df; frmtmb refuses it
  expect_error(frm(fo("time | bhaz(df = 4.5)"), family = cox(), data = dd),
               "`bhaz(df =)` must be a single whole number", fixed = TRUE)
  expect_error(frm(fo("time | bhaz(df = 6) + bhaz(df = 6)"),
                   family = cox(), data = dd),
               "Duplicated addition term `bhaz()`", fixed = TRUE)
  # brms takes bhaz() for cox() alone
  expect_error(frm(fo("time | bhaz(df = 6)"), family = gaussian(),
                   data = dd),
               "Addition term `bhaz()` is not supported for family 'gaussian'",
               fixed = TRUE)
  # the absent case of the boundary check: knots that cover the data,
  # and knots exactly at its ends
  bk <- c(0, 2 * max(dd$time))
  expect_no_error(frm(fo("time | bhaz(Boundary.knots = bk)"),
                      family = cox(), data = dd, dry_run = "frame"))
  bk <- range(dd$time)
  expect_no_error(frm(fo("time | bhaz(Boundary.knots = bk)"),
                      family = cox(), data = dd, dry_run = "frame"))
})

test_that("bhaz() can make a cox() df valid: the basis is checked merged", {
  dd <- bhaz_data(seed = 19)
  # df 3 is too few with an intercept and enough without one
  a <- frm(bf(time | cens(cens) + bhaz(intercept = FALSE) ~ x),
           family = cox(df = 3), data = dd)
  b <- frm(bf(time | cens(cens) ~ x),
           family = cox(df = 3, intercept = FALSE), data = dd)
  expect_same_fit(a, b)
  expect_length(cox_baseline(a), 3L)
  a2 <- frm(bf(time | cens(cens) + bhaz(degree = 2) ~ x),
            family = cox(df = 3), data = dd)
  expect_same_fit(a2, frm(bf(time | cens(cens) ~ x),
                          family = cox(df = 3, degree = 2), data = dd))
})

test_that("bhaz() reads argument names as brms 2.24.0 reads them", {
  # dev/bhaz-brms-partial.R: what brms takes, frmtmb takes; what brms
  # drops without a word, frmtmb refuses and names the argument meant
  dd <- bhaz_data(seed = 20)
  fo <- function(lhs) bf(stats::as.formula(paste(lhs, "~ x")))
  fit <- function(lhs, fam = cox()) frm(fo(lhs), family = fam, data = dd)
  ref6 <- fit("time | cens(cens)", cox(df = 6))
  # brms: d = 6 is df = 6 (resp_bhaz() matches it), kn and deg reach
  # splines2's knots and degree, g is gr
  expect_same_fit(fit("time | cens(cens) + bhaz(d = 6)"), ref6)
  expect_same_fit(fit("time | cens(cens) + bhaz(kn = c(0.5, 1.1))"),
                  fit("time | cens(cens)", cox(knots = c(0.5, 1.1))))
  expect_same_fit(fit("time | cens(cens) + bhaz(k = c(0.5, 1.1))"),
                  fit("time | cens(cens)", cox(knots = c(0.5, 1.1))))
  expect_same_fit(fit("time | cens(cens) + bhaz(deg = 2)"),
                  fit("time | cens(cens)", cox(degree = 2)))
  expect_same_fit(fit("time | cens(cens) + bhaz(NA, 6)"), ref6)
  expect_error(fit("time | bhaz(g = g)"), "a stratified Cox model",
               fixed = TRUE)
  # warn.outside reaches splines2 in brms and changes no basis
  ref <- fit("time | cens(cens)")
  expect_same_fit(fit("time | cens(cens) + bhaz(warn.outside = FALSE)"),
                  ref)
  expect_same_fit(fit("time | cens(cens) + bhaz(warn = FALSE)"), ref)
  # brms keeps intercept = TRUE and the default boundary knots for these,
  # a different model from the one written
  for (nm in c("int", "inter", "i")) {
    expect_error(fit(paste0("time | bhaz(", nm, " = FALSE)")),
                 paste0("bhaz(", nm, " = ) is not an argument of bhaz(): ",
                        "write intercept ="), fixed = TRUE)
  }
  for (nm in c("Boundary", "Bound", "B")) {
    expect_error(fit(paste0("time | bhaz(", nm, " = c(0, 30))")),
                 paste0("bhaz(", nm, " = ) is not an argument of bhaz(): ",
                        "write Boundary.knots ="), fixed = TRUE)
  }
  # splines2 arguments that change brms's basis, and cox() cannot take
  for (a in c("periodic = TRUE", "per = TRUE", "derivs = 1",
              "integral = TRUE")) {
    expect_error(fit(paste0("time | bhaz(", a, ")")),
                 "changes the baseline basis in brms", fixed = TRUE)
  }
  # ambiguous in brms too, and names brms drops
  expect_error(fit("time | bhaz(de = 2)"), "could be any of degree or derivs",
               fixed = TRUE)
  expect_error(fit("time | bhaz(Knots = c(0.5, 1.1))"),
               "`Knots =` is none of them", fixed = TRUE)
  expect_error(fit("time | bhaz(df = 6, d = 7)"),
               "could be any of degree or derivs", fixed = TRUE)
  expect_error(fit("time | bhaz(df = 6, df = 7)"),
               paste("bhaz() sets df twice, as `df =` and earlier in the",
                     "same call. brms stops on this too"), fixed = TRUE)
  # a full name and its shortened form: brms keeps the full one
  # (dev/bhaz-brms-partial.R: degree 2, knots 0.5 1.1); frmtmb refuses
  expect_error(fit("time | bhaz(degree = 2, deg = 3)"),
               "brms keeps `degree =` and drops `deg =` without a message",
               fixed = TRUE)
  expect_error(fit("time | bhaz(knots = c(0.5, 1.1), kn = c(1, 2))"),
               "brms keeps `knots =` and drops `kn =` without a message",
               fixed = TRUE)
  # brms ignores a third unnamed argument
  expect_error(fit("time | bhaz(NA, 6, c(0.5, 1.1))"),
               "at most two unnamed arguments", fixed = TRUE)
  # bhaz(6) is gr = 6 in brms, one stratum named 6
  e <- tryCatch(fit("time | bhaz(6)"), error = function(e) e)
  expect_match(conditionMessage(e), "the first argument of bhaz() is gr",
               fixed = TRUE)
  expect_match(conditionMessage(e), "Write bhaz(df = 6)", fixed = TRUE)
  expect_false(grepl("add 6 to the formula", conditionMessage(e),
                     fixed = TRUE))
})

test_that("frm_compat() says what frm() does with bhaz()", {
  rows <- frm_compat("bhaz()")
  st <- function(b) rows$status[rows$feature_b == b]
  expect_identical(st("cox"), "works")
  expect_identical(st("royston_parmar"), "refused")
  expect_identical(st("gaussian"), "refused")
  dd <- bhaz_data(seed = 21)
  expect_error(frm(bf(time | bhaz(df = 6) ~ x), family = royston_parmar(),
                   data = dd),
               "family 'royston_parmar' has none", fixed = TRUE)
})

test_that("cox(bhaz = ), brms's spelling before 2.22.0, is refused", {
  expect_error(cox(bhaz = list(df = 6)),
               "cox(bhaz = ) is the spelling of brms before 2.22.0",
               fixed = TRUE)
  expect_error(cox(bhaz = list(df = 6)), "time | bhaz(df = 6) ~ x",
               fixed = TRUE)
})

# Designs on which knots at the event times and knots at all times part:
# most rows censored, and censoring far past the last event (brms
# 2.24.0's own test of #1898, tests.standata.R). On 0.86.0 the internal
# knots of the second were 0.195, 0.861, 1.66 and 203.5, a knot among
# the censoring times at 1000; on the event times they are 0.126, 0.640,
# 1.00 and 1.84 (dev/cox-probe-basis.R).
heavy_cens_data <- function(seed = 31, n = 200) {
  set.seed(seed)
  x <- stats::rnorm(n)
  tt <- stats::rexp(n, exp(-2 + 0.7 * x))
  ct <- stats::rexp(n, 1)
  data.frame(time = pmin(tt, ct), cens = as.numeric(tt > ct), x = x)
}
far_cens_data <- function(seed = 1234) {
  set.seed(seed)
  data.frame(time = c(stats::rexp(80), rep(1000, 20)),
             cens = c(rep(0, 80), rep(1, 20)), x = stats::rnorm(100))
}
tied_data <- function(seed = 32) {
  d <- bhaz_data(seed = seed)
  d$time <- pmax(round(d$time * 2) / 2, 0.5)
  d
}
knots_of <- function(fo, d, fam = cox()) {
  frm(bf(fo), family = fam, data = d,
      dry_run = "frame")$aterm_values$time$bhaz_spec
}
# splines2 0.5.4's type-7 quantile, written out from its utils.h: it
# interpolates between equal neighbors too, where stats::quantile()
# returns the value itself, and inside a tied run at a value that is not
# dyadic the two differ by an ulp
quantile_knots <- function(t, n) {
  xs <- sort(t)
  p <- seq(0, 1, length.out = n + 2)[-c(1, n + 2)]
  sort(vapply(p, function(pp) {
    nppm <- 1 + pp * (length(xs) - 1)
    j <- floor(nppm + .Machine$double.eps)
    h <- nppm - j
    if (j == 0) return(xs[1L])
    if (j >= length(xs)) return(xs[length(xs)])
    (1 - h) * xs[j] + h * xs[j + 1L]
  }, 0))
}
# Two designs on which R's quantile() and splines2's part (review of
# lane cox, H1): three events tied at 1.7 with df = 6, where brms keeps
# the knots 1.6999999999999997 and 1.7; and a 0.1-grid design, where
# brms keeps 3.6 (twice, an ulp apart), 5.4 and 6.4 at df = 8
tied3_data <- function() {
  set.seed(54)
  n <- 80
  x <- stats::rnorm(n)
  tt <- stats::rexp(n, exp(-0.5 + 0.7 * x))
  ct <- stats::rexp(n, 0.2)
  d <- data.frame(time = pmin(tt, ct), cens = 1, x = x)
  i <- c(3, 9, 30)
  d$time[i] <- 1.7
  d$cens[i] <- 0
  d
}
grid_tie_data <- function(seed = 79) {
  set.seed(seed)
  n <- sample(c(10, 15, 20, 30, 40, 60, 100), 1)
  k <- sample(2:8, 1)
  vals <- round(stats::runif(k, 0.1, 9), 1)
  ev <- sample(vals, n, replace = TRUE, prob = stats::runif(k))
  y <- c(ev, round(stats::runif(n, 0.1, 12), 1))
  df <- sample(5:12, 1)
  set.seed(1)
  list(d = data.frame(time = y, cens = rep(c(0, 1), each = n),
                      x = stats::rnorm(2 * n)), df = df)
}

test_that("the default internal knots are quantiles of the event times", {
  d0 <- far_cens_data()
  # the data perturbed by a few ulps, so that no rounding decides it
  for (k in 0:19) {
    d <- d0
    d$time <- d$time * (1 + 2e-15 * k)
    sp <- knots_of(time | cens(cens) + bhaz(df = 8) ~ x, d)
    ev <- d$time[d$cens == 0]
    expect_identical(sp$internal, quantile_knots(ev, 4L),
                     info = paste("k =", k))
    # the boundary knots still span every time, censored ones too
    expect_gt(sp$boundary[2L], max(d$time))
    # moving the censoring times moves no internal knot, only the upper
    # boundary knot, which covers them (brms 2.24.0's test of #1898)
    d2 <- d
    d2$time[d2$cens == 1] <- 2000
    sp2 <- knots_of(time | cens(cens) + bhaz(df = 8) ~ x, d2)
    expect_identical(sp2$internal, sp$internal, info = paste("k =", k))
    expect_gt(sp2$boundary[2L], 2000)
  }
  # the absent case: with no cens() term every row is an event, and the
  # knots are the quantiles of all the times, as before
  sp <- knots_of(time ~ x, d0)
  expect_identical(sp$internal, quantile_knots(d0$time, 1L))
  # left and interval censored rows are not events either
  d <- bhaz_data(seed = 22)
  d$cc <- c("none", "right", "left", "interval")[rep_len(1:4, nrow(d))]
  d$hi <- d$time * 1.5
  sp <- knots_of(time | cens(cc, hi) ~ x, d)
  expect_identical(sp$internal,
                   quantile_knots(d$time[d$cc == "none"], 1L))
})

test_that("tied or absent events place the knots as brms does, and say so", {
  # tied event times repeat a quantile: the knots are spread evenly
  # between the boundary knots, as splines2 spreads them for brms
  d <- tied_data()
  sp <- allow_warnings(knots_of(time | cens(cens) + bhaz(df = 7) ~ x, d),
                       "which repeat", require = "which repeat")
  ev <- d$time[d$cens == 0]
  expect_true(anyDuplicated(quantile_knots(ev, 3L)) > 0L)
  b <- sp$boundary
  expect_identical(sp$internal, seq(b[1L], b[2L], length.out = 5L)[2:4])
  # a quantile that reaches a boundary knot given by hand does the same
  d3 <- data.frame(time = c(rep(1, 30), 2:21), x = stats::rnorm(50))
  sp <- allow_warnings(knots_of(time ~ x, d3,
                                cox(Boundary.knots = c(1, 22))),
                       "reach a boundary knot",
                       require = "reach a boundary knot")
  expect_identical(sp$internal, 11.5)
  # no exact event: quantiles of all the times, with a warning
  d <- bhaz_data(seed = 23)
  d$cens <- 1
  sp <- allow_warnings(knots_of(time | cens(cens) ~ x, d),
                       "no row is an exact event",
                       require = "no row is an exact event")
  expect_identical(sp$internal, quantile_knots(d$time, 1L))
  # the absent cases: knots given by hand, or a basis with no internal
  # knot, read no quantile, and nothing warns
  expect_no_warning(knots_of(time | cens(cens) ~ x, d,
                             cox(knots = c(0.5, 1.1))))
  expect_no_warning(knots_of(time | cens(cens) ~ x, d, cox(df = 4)))
  expect_no_warning(knots_of(time | cens(cens) ~ x, bhaz_data(seed = 23)))
  # and many internal knots on continuous times, where a repeat could
  # happen if the check were wrong
  expect_no_warning(knots_of(time | cens(cens) + bhaz(df = 9) ~ x,
                             bhaz_data(seed = 23)))
  skip_if_not_installed("survival")
  lung <- survival::lung
  lung <- data.frame(time = lung$time, cens = as.numeric(lung$status == 1),
                     x = lung$age)
  expect_no_warning(knots_of(time | cens(cens) + bhaz(df = 10) ~ x, lung))
})

test_that("the default knots are splines2's on non-dyadic ties", {
  skip_if_not_installed("splines2")
  # splines2 keeps quantiles of a tied run that differ by an ulp, and
  # spaces the knots evenly only on an exact repeat or a boundary knot;
  # brms 2.24.0 fits whichever it gives. Through the first fix of this
  # round the even spacing was decided by stats::quantile(), and on
  # tied3_data() and grid_tie_data(79) frmtmb spaced the knots evenly
  # where splines2 does not (dev/reviews/2026-12-03-cox.md, H1).
  cap <- function(expr) {
    w <- character(0)
    v <- withCallingHandlers(expr, warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    })
    list(v = v, warned = length(w) > 0L)
  }
  check <- function(ev, y, df, info) {
    r <- range(y)
    bk <- c(max(r[1L] - diff(r) / 50, 0), r[2L] + diff(r) / 50)
    s2 <- cap(splines2::mSpline(ev, df = df, intercept = TRUE,
                                Boundary.knots = bk))
    fr <- cap(bhaz_internal_knots(ev, y, df - 4L, bk))
    expect_identical(fr$v, sort(as.numeric(attr(s2$v, "knots"))),
                     info = info)
    expect_identical(fr$warned, s2$warned, info = info)
    c(spaced = s2$warned,
      ulp_pair = !s2$warned && any(diff(fr$v) > 0 &
                                     diff(fr$v) < 1e-12 * max(fr$v)))
  }
  d <- tied3_data()
  out <- rbind(check(d$time[d$cens == 0], d$time, 6L, "tied3"))
  for (seed in c(79, 1:40)) {
    g <- grid_tie_data(seed)
    ev <- g$d$time[g$d$cens == 0]
    out <- rbind(out, check(ev, g$d$time, g$df, paste("seed", seed)))
  }
  # both branches were met, and the case that tells the two quantiles
  # apart (an ulp pair kept, not spaced) too
  expect_true(any(out[, "spaced"]))
  expect_true(any(!out[, "spaced"]))
  expect_true(any(out[, "ulp_pair"]))
})

test_that("the bhaz() basis equals brms 2.24.0's standata()", {
  skip_if_not_installed("brms", "2.24.0")
  skip_if_not_installed("splines2")
  dd <- bhaz_data(seed = 18)
  cases <- list(
    list(dd, "time | cens(cens) + bhaz(df = 6)"),
    list(dd, paste("time | cens(cens) + bhaz(knots = c(0.5, 1.1),",
                   "Boundary.knots = c(0, 16))")),
    list(dd, paste("time | cens(cens) + bhaz(df = 5, degree = 2,",
                   "intercept = FALSE)")),
    list(dd, "time | cens(cens)"),
    list(dd, "time"),
    list(dd, "time | cens(cens) + bhaz(Boundary.knots = c(0, 40))"),
    list(heavy_cens_data(), "time | cens(cens)"),
    list(heavy_cens_data(), "time | cens(cens) + bhaz(df = 8)"),
    list(far_cens_data(), "time | cens(cens) + bhaz(df = 8)"),
    list(tied_data(), "time | cens(cens)"),
    list(tied_data(), "time | cens(cens) + bhaz(df = 7)"),
    list(local({
      d <- bhaz_data(seed = 23)
      d$cens <- 1
      d
    }), "time | cens(cens)"),
    list(tied3_data(), "time | cens(cens) + bhaz(df = 6)"),
    list(grid_tie_data(79)$d, "time | cens(cens) + bhaz(df = 8)"))
  # what each side says about tied quantiles and absent events
  quiet <- c("Set equidistant internal knots", "No exact events were found",
             "which repeat", "no row is an exact event")
  for (cs in cases) {
    l <- cs[[2L]]
    fo <- stats::as.formula(paste(l, "~ x"))
    sd <- allow_warnings(brms::standata(brms::bf(fo), data = cs[[1L]],
                                        family = brms::cox()), quiet)
    fr <- allow_warnings(frm(bf(fo), family = cox(), data = cs[[1L]],
                             dry_run = "frame"), quiet)
    av <- fr$aterm_values$time
    sp <- av$bhaz_spec
    ref_kn <- attr(sd$Zbhaz, "knots")
    ref_bk <- attr(sd$Zbhaz, "Boundary.knots")
    expect_identical(length(sp$internal), length(ref_kn), info = l)
    scale <- max(abs(ref_bk))
    expect_lte(max(abs(c(sp$internal - ref_kn, sp$boundary - ref_bk))),
               4 * .Machine$double.eps * scale)
    for (nm in c("Zbhaz", "Zcbhaz")) {
      ref <- matrix(as.numeric(sd[[nm]]), nrow(sd[[nm]]))
      expect_identical(dim(av[[nm]]), dim(ref), info = l)
      # a few ulps of the basis's own scale: two implementations of one
      # recursion
      expect_lte(max(abs(av[[nm]] - ref)),
                 16 * .Machine$double.eps * max(abs(ref)))
    }
  }
})
