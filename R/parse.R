# The addition-term registry. The core terms below are spelled out
# because the core acts on each of them: weights() enters the objective,
# cens() reshapes the density, mi() creates parameters. A contributed
# term does none of that - it carries a column of data to a family that
# knows what to do with it - so one entry (name, arity, coercion) is the
# whole contract, and the parse layer needs no branch per contributor.
# A term can instead be an OPTION of the family, as brms's bhaz() is of
# cox(): then it carries no data, and the contributor's own function
# turns the written call into the family the fit uses.
#
# The same shape as the frame-check and prior-default registries, and
# filled the same way, from a contributing package's .onLoad(). Unlike
# those two it is keyed rather than append-only: registering a name
# twice replaces it, because a package reload re-runs .onLoad() and
# re-registering the same term must not be an error.

frmtmb_aterm_registry <- new.env(parent = emptyenv())
frmtmb_aterm_registry$reg <- list()

#' The addition terms the core itself understands. Registered terms are
#' appended to this set; nothing may replace a member of it.
#'
#' @noRd
core_aterms <- c("weights", "trials", "cens", "trunc", "se",
                 "vint", "vreal", "mi", "thres", "rate", "subset",
                 "index", "cat")

#' The addition terms that choose ROWS rather than carry data to a
#' density. The core acts on them for every family, so no family
#' declares them and no density reads them.
#'
#' @noRd
row_aterms <- c("subset", "index")

#' Add an addition term from another package
#'
#' Registers an addition term (a brms "aterm": the `trials(n)` in
#' `y | trials(n) ~ x`) that frmtmb will accept on the left-hand side of
#' a formula. A family that lives outside frmtmb uses this to give its
#' per-row data the spelling its literature uses, instead of asking
#' users for `vint()`. Register from the contributing package's
#' `.onLoad()`.
#'
#' The registered term carries DATA and nothing else. Its evaluated,
#' coerced value reaches the family's `lpdf`, `cdf`, `post$mean_fn` and
#' `sim` in the `aterms` list under `name` (or under `name1`, `name2`,
#' ... when `arity` is above one, following `vint()`), it is required on
#' `newdata`, and it is what `frmtmb_family(required_aterms =)` names.
#' It cannot reshape the likelihood: censoring, truncation and case
#' weights are core terms because the core acts on them, and a
#' contributed term is not a route to that.
#'
#' A data term is a covariate of the density by default, like `vint()`:
#' two fits of the same response under other values of it are two models
#' of the same data, and `anova()` compares them. Give `observed = TRUE`
#' when the term's values are part of the observation the density
#' scores, as `dec()` is for a diffusion model: the density of a
#' response time is then a density of the time and the boundary
#' together. `anova()` then refuses two fits whose values of the term
#' differ, or of which only one has the term, as it refuses other
#' `cens()` or `weights()` values, because their likelihoods are of
#' other data. brms's `loo_compare()` reads `dec()` in the same way.
#'
#' Registering a name twice replaces the earlier entry, so that
#' reloading the contributing package is not an error. The eight core
#' terms cannot be replaced.
#'
#' The term joins the compatibility vocabulary at the same time, as the
#' feature `"<name>()"` of kind `"aterm"`, so that [frm_compat()] can be
#' asked about it and [frmtmb_register_compat()] rules may name it. A
#' term `frm()` accepts and the table cannot describe would be a gap by
#' construction, so the registrant is not asked to declare it twice;
#' declaring it in `frmtmb_register_compat(features =)` anyway is a
#' no-op rather than a duplicate. Register the term BEFORE the rules
#' that name it.
#'
#' @section An option of the family:
#' Some terms carry no data. brms's `bhaz(df = 6)` in
#' `time | bhaz(df = 6) ~ x` sets the basis of the baseline hazard of
#' `cox()`: it is an argument of the family, written on the response
#' side. Give such a term an `option` function. Then the term is not an
#' addition-term value: it does not reach `aterms`, it is not required
#' on `newdata`, and `arity` and `coerce` are not used. When the formula
#' is parsed and the response's family is known, frmtmb calls
#' `option(family, call, env)` once, with the family, the term's call as
#' written (`quote(bhaz(df = 6))`), and the formula's environment, in
#' which the function evaluates the call's arguments. The function
#' returns the family that the fit uses, or stops with a message that
#' says why it refuses the call. Build that family again from its
#' constructor, as the example does: a density is a closure over the
#' constructor's arguments, so a slot set on the family afterwards
#' changes nothing that the likelihood reads.
#'
#' The family must accept the term. A family whose
#' `frmtmb_family(accepts_aterms =)` does not name the term is refused
#' before `option()` runs. A family that declares no allow-list reaches
#' `option()`, which must refuse a family it cannot change.
#' `update()`, `predict()` on new data and refits parse the formula
#' again, each time from the family as it was written, so `option()`
#' must return the same family for the same family and call.
#'
#' A name the vocabulary already holds under another kind is refused,
#' and nothing is registered on either side: `s()` is a smooth, so
#' `frmtmb_register_aterm("s")` would give one spelling two meanings in
#' one formula. Thirteen names are taken this way: `s`, `t2`, `mo`,
#' `mi_pred`, `gp_pred`, `cs_pred`, `ar`, `ma`, `arma`, `cosy`,
#' `unstr`, `mm` and `mmc`.
#'
#' A name whose keys in `aterms` another term already uses is refused
#' too. The keys of a term are `name`, or `name1` to `namek` for `arity
#' = k` (the name alone for an option). So `x2` is refused beside an
#' `x` of three arguments, and the reverse, because both deliver a
#' value under `x2`; `vint1` and `cens_y` with two arguments are
#' refused because core delivers `vint()` and `cens()` values under
#' `vint1` and `cens_y2`. Two such terms would overwrite each other's
#' values without a word.
#'
#' @param name The term's name, as it is written in a formula, without
#'   parentheses: `"dec"` accepts `y | dec(response) ~ x`.
#' @param arity How many arguments the term takes. With `arity = 1` the
#'   value arrives as `aterms[[name]]`; above one it arrives as
#'   `aterms[[paste0(name, i)]]` for each argument, which is the
#'   `vint()` convention.
#' @param coerce Function applied to each evaluated argument, once, at
#'   frame assembly. It must return a numeric vector, because the value
#'   is baked into the tape as data. The default is [as.numeric()]; a
#'   term whose natural spelling is a factor gives a function that maps
#'   the factor to the numbers the density wants. A factor, character
#'   or logical value is coerced on the fitted data only. Newdata and
#'   refits are coded through a table of what each value became there,
#'   so that a coercion that builds levels from its input cannot code
#'   new rows by their own levels, and a value the fit did not see is
#'   refused.
#' @param option Optional function `(family, call, env)` that makes the
#'   term an option of the family rather than data (see the section "An
#'   option of the family"). The default, `NULL`, is a data term.
#' @param observed `TRUE` when the term's values are part of the
#'   observation the density scores, so that `anova()` refuses fits
#'   whose values of it differ; `FALSE` (the default) when they are a
#'   covariate of the density. An option term carries no data and takes
#'   `FALSE`.
#' @return `NULL`, invisibly. Called for the registration.
#' @seealso [frmtmb_family()] for `required_aterms`, which is how a
#'   family says the term is not optional, [frmtmb_register_frame_check()]
#'   for the seam that refuses a data problem, and
#'   [frmtmb-extension-api] for the accessors an extension may use
#' @examples
#' # a decision indicator, given as a factor and delivered as 0/1
#' \dontrun{
#' frmtmb_register_aterm("dec", arity = 1, coerce = function(x) {
#'   as.integer(factor(x)) - 1L
#' })
#' }
#'
#' # an option of a family: `y | knownsd(2) ~ x` is a normal model whose
#' # standard deviation is known to be 2. The family declares the term,
#' # and the option builds the family again with the new value.
#' normal_sd <- function(sd = 1) {
#'   force(sd)
#'   frmtmb_family(
#'     "normal_sd", dpars = "mu", links = list(mu = "identity"),
#'     accepts_aterms = "knownsd",
#'     lpdf = function(y, dpars, aterms, extra) {
#'       -0.5 * ((y - dpars$mu) / sd)^2 - log(sd) - 0.5 * log(2 * pi)
#'     })
#' }
#' set.seed(1)
#' d <- data.frame(x = rnorm(50))
#' d$y <- 1 + d$x + rnorm(50, sd = 2)
#' # frmtmb_local_registries() undoes the registration when the function
#' # returns, so the example leaves the registry as it found it
#' fit_knownsd <- function() {
#'   frmtmb_local_registries()
#'   frmtmb_register_aterm("knownsd", option = function(family, call, env) {
#'     normal_sd(eval(call[[2L]], env))
#'   })
#'   frm(bf(y | knownsd(2) ~ x), family = normal_sd(), data = d)
#' }
#' if (requireNamespace("withr", quietly = TRUE)) {
#'   fit <- fit_knownsd()
#'   # the log likelihood of the least-squares line with sd = 2
#'   print(logLik(fit))
#'   print(sum(dnorm(d$y, fitted(lm(y ~ x, d)), 2, log = TRUE)))
#' }
#' @export
frmtmb_register_aterm <- function(name, arity = 1L, coerce = as.numeric,
                                  option = NULL, observed = FALSE) {
  if (!is.character(name) || length(name) != 1L || is.na(name) ||
      !nzchar(name) || !identical(name, make.names(name))) {
    frm_stop("frmtmb_register_aterm(name =) must be one syntactic name, ",
             "written as it appears in a formula and without parentheses",
             call. = FALSE)
  }
  if (name %in% core_aterms) {
    frm_stop("`", name, "()` is one of frmtmb's own addition terms and ",
             "cannot be re-registered", call. = FALSE)
  }
  if (!is.numeric(arity) || length(arity) != 1L || is.na(arity) ||
      arity < 1 || arity != round(arity)) {
    frm_stop("frmtmb_register_aterm(arity =) must be a whole number of ",
             "arguments, at least one", call. = FALSE)
  }
  if (!is.function(coerce)) {
    frm_stop("frmtmb_register_aterm(coerce =) must be a function of one ",
             "vector returning a numeric vector", call. = FALSE)
  }
  if (!is.null(option) && !is.function(option)) {
    frm_stop("frmtmb_register_aterm(option =) must be NULL or a function ",
             "(family, call, env) that returns the family, not ",
             arg_desc(option), call. = FALSE)
  }
  if (!is.logical(observed) || length(observed) != 1L || is.na(observed)) {
    frm_stop("frmtmb_register_aterm(observed =) must be TRUE or FALSE, ",
             "not ", arg_desc(observed), call. = FALSE)
  }
  if (observed && !is.null(option)) {
    frm_stop("frmtmb_register_aterm(): an option term carries no data, so ",
             "it cannot be observed; give observed = FALSE or no option",
             call. = FALSE)
  }
  aterm_key_clash(name, as.integer(arity), option)
  # A registered term the compatibility table cannot describe is a gap
  # by construction: frm() would accept a term frm_compat() refuses to
  # answer about, and the registrant would have to remember to say the
  # same thing in two places. Declaring it there anyway meets a no-op.
  #
  # This runs BEFORE the parser registration, and the order is the whole
  # point: it is the last thing here that can refuse, so a refusal
  # leaves both registries as it found them. Committing the term first
  # let frmtmb_register_aterm("s") throw AND register, after which frm()
  # accepted `y | s(col) ~ x` while frm_compat() described s() as a
  # smooth: the split state this seam exists to make unreachable.
  compat_new_aterm_feature(name)
  frmtmb_aterm_registry$reg[[name]] <-
    list(name = name, arity = as.integer(arity), coerce = coerce,
         option = option, observed = observed)
  invisible(NULL)
}

#' The keys a registered term delivers its values under in `aterms`:
#' `name` for one argument, `name1..k` for k. An option term carries no
#' value, but registered_aterm_of() finds it by its name before it
#' strips an index, so its name is a key too.
#'
#' @noRd
aterm_reg_keys <- function(name, arity, option = NULL) {
  if (is.function(option) || arity == 1L) name else paste0(name, seq_len(arity))
}

#' Refuse a registration whose keys another term already delivers under.
#' Two terms that share a key overwrite each other in `aterms`: with
#' `x()` of three arguments beside `x2()`, `y | x2(z) + x(u, v, w)` let
#' x's second argument replace x2(z) and take x2's coercion, and the
#' other order said "Duplicated addition term `x2()`". The name being
#' registered is left out, since registering it again replaces it.
#'
#' @noRd
aterm_key_clash <- function(name, arity, option) {
  keys <- aterm_reg_keys(name, arity, option)
  core_keys <- c(core_aterms, "trunc_lb", "trunc_ub", "cens_y2",
                 "se_sigma", "mi_sd", "thres_gr")
  owner <- function(k) {
    if (k %in% core_keys || grepl("^(vint|vreal)[0-9]+$", k)) {
      return(paste0("frmtmb's own `", aterm_base(k), "()`"))
    }
    for (e in frmtmb_aterm_registry$reg) {
      if (identical(e$name, name)) next
      if (k %in% aterm_reg_keys(e$name, e$arity, e$option)) {
        return(paste0("the registered `", e$name, "()`",
                      if (e$arity > 1L && !is.function(e$option)) {
                        paste0(" (", e$arity, " arguments)")
                      }))
      }
    }
    NULL
  }
  for (k in keys) {
    who <- owner(k)
    if (is.null(who)) next
    frm_stop("frmtmb_register_aterm(): `", name, "()`",
             if (length(keys) > 1L) paste0(" with ", arity, " arguments"),
             " would deliver a value under the key `", k, "`, which ",
             who, " already uses. Two terms that share a key overwrite ",
             "each other's values in the `aterms` list a family reads. ",
             "Choose another name", call. = FALSE)
  }
  invisible(NULL)
}

#' The registered term one addition-term VALUE came from: `dec` for
#' `dec`, and `dec` for `dec2` when `dec()` has arity above one.
#' Returns `NULL` for a core term and for anything unregistered.
#'
#' @noRd
registered_aterm_of <- function(nm) {
  reg <- frmtmb_aterm_registry$reg
  if (!length(reg)) return(NULL)
  if (!is.null(reg[[nm]])) return(reg[[nm]])
  # the keys of an arity-k term are its name and 1..k (parse_response()).
  # Stripping the trailing digits instead read frmtmb.learn's stage21 as
  # "stage", so a refusal named `stage21()` and `stage22()`
  for (e in reg) {
    if (e$arity > 1L && nm %in% paste0(e$name, seq_len(e$arity))) return(e)
  }
  NULL
}

#' The TERM one addition-term value came from, as a formula writes it
#' without parentheses: `trunc` for `trunc_ub`, `vint` for `vint2`,
#' `dec` for `dec`. This is the vocabulary
#' `frmtmb_family(accepts_aterms =)` is written in, so that a family
#' declares one name however many arguments the term takes and however
#' many keys the parser splits it into.
#'
#' @noRd
aterm_base <- function(nm) {
  if (nm %in% c("trunc_lb", "trunc_ub")) return("trunc")
  if (nm == "cens_y2") return("cens")
  if (nm == "se_sigma") return("se")
  if (nm == "mi_sd") return("mi")
  if (nm == "thres_gr") return("thres")
  base <- sub("[0-9]+$", "", nm)
  if (base %in% c("vint", "vreal")) return(base)
  e <- registered_aterm_of(nm)
  if (!is.null(e)) return(e$name)
  nm
}

#' The spelling that supplies one addition-term VALUE, for a refusal
#' that has to tell the user what to write. `vint2` is the second
#' argument of one `vint()` call, not a term of its own, and a
#' truncation bound is a named argument, so neither is `paste0(nm, "()")`.
#'
#' @noRd
aterm_spelling <- function(nm) {
  m <- regmatches(nm, regexec("^(vint|vreal)([0-9]+)$", nm))[[1L]]
  if (!length(m)) {
    e <- registered_aterm_of(nm)
    if (!is.null(e) && e$arity > 1L) {
      m <- c(nm, e$name, substring(nm, nchar(e$name) + 1L))
    }
  }
  if (length(m) == 3L) {
    i <- suppressWarnings(as.integer(m[[3L]]))
    if (!is.na(i) && i >= 1L) {
      return(paste0(m[[2L]], "(",
                    paste(c(rep("...", i - 1L), "<column>"),
                          collapse = ", "), ")"))
    }
  }
  if (nm %in% c("trunc_lb", "trunc_ub")) {
    return(paste0("trunc(", substring(nm, 7L), " = <bound>)"))
  }
  if (nm == "thres_gr") return("thres(gr = <column>)")
  paste0(nm, "(<column>)")
}

#' Parse the left-hand side of a formula into the response expression and
#' addition terms (brms aterms): `y | weights(w) + trials(n) ~ ...`.
#'
#' @noRd
parse_response <- function(formula) {
  lhs <- formula[[2]]
  aterms <- list()
  opts <- list()
  resp <- lhs
  if (is.call(lhs) && identical(lhs[[1]], as.name("|"))) {
    resp <- lhs[[2]]
    cat_seen <- FALSE
    for (tm in split_plus(lhs[[3]])) {
      if (!is.call(tm)) {
        frm_stop("Malformed addition term: ", deparse1(tm), call. = FALSE)
      }
      nm <- as.character(tm[[1]])
      registered <- names(frmtmb_aterm_registry$reg)
      supported <- c(core_aterms, registered)
      if (!nm %in% supported) {
        # a term an extension supplies, or one frmtmb refuses with a
        # reason, is refused by name; the list below is for the rest
        check_unsupported_aterm(nm)
        frm_stop("Addition term `", nm, "()` is not supported ",
                 "(supported: ", paste0(supported, "()", collapse = ", "),
                 "). A custom family carries its own per-row data through ",
                 "vint() for integers and vreal() for reals, which reach ",
                 "the density as aterms$vint1, aterms$vreal1, ...; a ",
                 "package that supplies the family can give the term its ",
                 "own name with frmtmb_register_aterm()", call. = FALSE)
      }
      is_option <- is.function(frmtmb_aterm_registry$reg[[nm]][["option"]])
      multi <- nm %in% c("vint", "vreal") ||
        isTRUE((frmtmb_aterm_registry$reg[[nm]] %||% list())$arity > 1L)
      # cat(x) is brms's older spelling of thres(x - 1): the two set one
      # datum, and brms lets cat() win silently
      if ((nm == "cat" &&
             any(c("thres", "thres_gr") %in% names(aterms))) ||
          (nm == "thres" && cat_seen)) {
        frm_stop("The number of thresholds is set twice. cat(x) is brms's ",
                 "deprecated spelling of thres(x - 1); write one cat() or ",
                 "one thres()", call. = FALSE)
      }
      if (nm %in% c(names(aterms), names(opts)) ||
          (nm == "trunc" && any(c("trunc_lb", "trunc_ub") %in%
                                  names(aterms))) ||
          (nm == "thres" && "thres_gr" %in% names(aterms)) ||
          (multi && paste0(nm, "1") %in% names(aterms))) {
        frm_stop("Duplicated addition term `", nm, "()`", call. = FALSE)
      }
      if (is_option) {
        # an option of the family carries no data: it is kept as
        # written and handed to its function once the family is known
        # (apply_aterm_options())
        opts[[nm]] <- tm
      } else if (nm == "trunc") {
        args <- as.list(tm)[-1]
        if (!length(args) || is.null(names(args)) ||
            !all(names(args) %in% c("lb", "ub"))) {
          frm_stop("trunc() takes named bounds: trunc(lb = ...), ",
                   "trunc(ub = ...), or both", call. = FALSE)
        }
        if (!is.null(args$lb)) aterms[["trunc_lb"]] <- args$lb
        if (!is.null(args$ub)) aterms[["trunc_ub"]] <- args$ub
      } else if (nm == "cens") {
        args <- as.list(tm)[-1]
        if (length(args) < 1 || length(args) > 2) {
          frm_stop("cens() takes the censoring code and optionally interval ",
                   "upper bounds: cens(c) or cens(c, y2)", call. = FALSE)
        }
        aterms[["cens"]] <- args[[1]]
        if (length(args) == 2) aterms[["cens_y2"]] <- args[[2]]
      } else if (nm == "mi") {
        # x | mi() ~ ...: the response may contain NAs; missing entries
        # become latent parameters (one-step imputation). With known
        # measurement SDs - x | mi(sdx) - every value is latent and the
        # observed ones get a measurement model (brms me()).
        if (length(tm) > 2L) {
          frm_stop("mi() on the response side takes at most one argument ",
                   "(known measurement SDs)", call. = FALSE)
        }
        aterms[["mi"]] <- TRUE
        if (length(tm) == 2L) aterms[["mi_sd"]] <- tm[[2]]
      } else if (nm == "thres") {
        # brms's resp_thres(x, gr = NA): the number of thresholds and the
        # factor whose levels get a threshold vector each. Matched the
        # way R matches the call, so thres(5), thres(gr = g) and
        # thres(n, g) all mean what they mean in brms
        mc <- tryCatch(match.call(function(x, gr) NULL, tm),
                       error = function(e) {
                         frm_stop("thres() takes the number of thresholds ",
                                  "and a grouping factor, thres(x, gr): ",
                                  conditionMessage(e), call. = FALSE)
                       })
        args <- as.list(mc)[-1L]
        if (!is.null(args$x)) aterms[["thres"]] <- args$x
        if (!is.null(args$gr)) aterms[["thres_gr"]] <- args$gr
      } else if (nm == "cat") {
        # brms's resp_cat(): the number of CATEGORIES, kept as the
        # threshold count one below it, with no threshold groups
        if (length(tm) != 2L || !is.null(names(tm)) &&
              !names(tm)[2L] %in% c("", "x")) {
          frm_stop("cat() takes the number of categories: cat(x)",
                   call. = FALSE)
        }
        frm_warning("Addition argument 'cat' is deprecated. Use 'thres' ",
                    "instead: cat(", deparse1(tm[[2L]]), ") is thres(",
                    deparse1(tm[[2L]]), " - 1)", call. = FALSE)
        # a literal stays a literal: a call would enter the model frame
        # as a length-one column
        aterms[["thres"]] <- if (is.numeric(tm[[2L]])) {
          tm[[2L]] - 1
        } else {
          call("-", tm[[2L]], 1)
        }
        # so that a thres() after it is refused as a second count
        cat_seen <- TRUE
      } else if (nm %in% c("vint", "vreal")) {
        # custom-family data vectors (brms vint()/vreal()): each
        # argument becomes aterms$vint1, vint2, ... for the lpdf
        args <- as.list(tm)[-1]
        if (!length(args)) {
          frm_stop(nm, "() needs at least one variable", call. = FALSE)
        }
        for (i in seq_along(args)) {
          aterms[[paste0(nm, i)]] <- args[[i]]
        }
      } else if (nm == "weights") {
        # brms's resp_weights(x, scale = FALSE)
        mc <- tryCatch(match.call(function(x, scale) NULL, tm),
                       error = function(e) NULL)
        args <- if (is.null(mc)) list() else as.list(mc)[-1L]
        if (is.null(args$x)) {
          frm_stop("weights() takes the weights and optionally ",
                   "scale = TRUE: weights(w) or weights(w, scale = TRUE)",
                   call. = FALSE)
        }
        aterms[["weights"]] <- args$x
        if (!is.null(args$scale) &&
              eval_spec_arg(args$scale, "scale", environment(formula),
                            fn = "weights")) {
          # brms's scaling, weights / sum(weights) * length(weights), is
          # written into the expression, so the frame, a refit on a
          # subset and every reader of the value take it on the rows the
          # response reads, as brms takes it after subset()
          w <- args$x
          sum_ <- call("::", as.name("base"), as.name("sum"))
          len_ <- call("::", as.name("base"), as.name("length"))
          aterms[["weights"]] <- call(
            "*", call("/", w, as.call(list(sum_, w))),
            as.call(list(len_, w)))
        }
      } else if (nm == "se") {
        args <- as.list(tm)[-1]
        nms <- names(args) %||% rep("", length(args))
        if (sum(nms == "") != 1L || !all(nms %in% c("", "sigma"))) {
          frm_stop("se() takes the known SDs and optionally sigma = TRUE: ",
                   "se(x) or se(x, sigma = TRUE)", call. = FALSE)
        }
        aterms[["se"]] <- args[[which(nms == "")]]
        if ("sigma" %in% nms) {
          aterms[["se_sigma"]] <- eval_spec_arg(args[["sigma"]], "sigma",
                                           environment(formula),
                                           fn = "se")
        }
      } else if (nm %in% registered) {
        # a contributed term is data and nothing else, so the parse
        # layer only has to place its arguments where the family will
        # look for them; the coercion happens once, at frame assembly
        reg_at <- frmtmb_aterm_registry$reg[[nm]]
        args <- as.list(tm)[-1]
        if (length(args) != reg_at$arity) {
          frm_stop("`", nm, "()` takes ", reg_at$arity,
                   if (reg_at$arity == 1L) " argument" else " arguments",
                   ", not ", length(args), call. = FALSE)
        }
        if (reg_at$arity == 1L) {
          aterms[[nm]] <- args[[1L]]
        } else {
          for (i in seq_along(args)) {
            aterms[[paste0(nm, i)]] <- args[[i]]
          }
        }
      } else {
        if (length(tm) != 2) {
          frm_stop("`", nm, "()` takes exactly one argument", call. = FALSE)
        }
        aterms[[nm]] <- tm[[2]]
      }
    }
  }
  list(resp = resp, aterms = aterms, options = opts)
}

#' Apply the response's option terms (`frmtmb_register_aterm(option =)`)
#' to its family, in the order the formula writes them. A family that
#' declares its addition terms and does not name the term is refused
#' here, as brms refuses `bhaz()` on a family other than `cox()`.
#'
#' @noRd
apply_aterm_options <- function(fam, options, env) {
  for (nm in names(options)) {
    ok <- accepted_aterm_names(fam)
    if (!is.null(ok) && !nm %in% ok) {
      frm_stop("Addition term `", nm, "()` is not supported for family '",
               fam[["family"]], "'. It is an option of a family that ",
               "declares it (frmtmb_family(accepts_aterms =)), and '",
               fam[["family"]], "' does not", call. = FALSE)
    }
    out <- frmtmb_aterm_registry$reg[[nm]][["option"]](fam, options[[nm]],
                                                       env)
    if (!inherits(out, "frmtmb_family")) {
      frm_stop("The option function of addition term `", nm, "()` ",
               "returned ", arg_desc(out), "; it must return the family ",
               "the fit uses (frmtmb_register_aterm(option =))",
               call. = FALSE)
    }
    fam <- out
  }
  fam
}

#' The arguments of a predictor `mi()` call, brms's `mi(x, idx = NA)`.
#' `idx` names the variable whose values locate each row among the
#' rows of the response `x`, through that response's `index()` term;
#' it is `NULL` when absent. brms takes one plain variable for each.
#'
#' @noRd
mi_pred_args <- function(tm, msg) {
  mc <- tryCatch(match.call(function(x, idx) NULL, tm),
                 error = function(e) frm_stop(msg, call. = FALSE))
  args <- as.list(mc)[-1L]
  if (!is.name(args$x)) frm_stop(msg, call. = FALSE)
  idx <- args$idx
  if (!is.null(idx) && !is.name(idx) &&
        !(is.logical(idx) && length(idx) == 1L && is.na(idx))) {
    frm_stop("mi(", deparse1(args$x), ", idx = ", deparse1(idx), "): ",
             "idx takes one variable name, as brms's does", call. = FALSE)
  }
  if (is.logical(idx)) idx <- NULL
  list(expr = args$x, idx = idx)
}

#' glm(), lme4 and glmmTMB all spell a two-column binomial response
#' `cbind(successes, failures)`, so ported code lands here before it
#' reaches anything else. Rewrite it into the internal
#' `successes | trials(successes + failures)` form: every later stage
#' (frame assembly, valid_y, fitted, predict, simulate) then sees an
#' ordinary count response and needs no matrix branch of its own.
#' Other matrix-response families (multinomial) keep their own spelling.
#' `[glmmTMB#1319, #1325]`
#'
#' @noRd
rewrite_cbind_response <- function(ri, fam) {
  resp <- ri$resp
  if (!is.call(resp) || !identical(resp[[1L]], as.name("cbind")) ||
      !fam[["family"]] %in% c("binomial", "beta_binomial")) {
    return(ri)
  }
  args <- as.list(resp)[-1L]
  nms <- names(args) %||% rep("", length(args))
  if (length(args) != 2L || any(nzchar(nms))) {
    frm_stop("A cbind() ", fam[["family"]],
             " response takes exactly two unnamed ",
             "columns: cbind(successes, failures)", call. = FALSE)
  }
  if (!is.null(ri$aterms[["trials"]])) {
    frm_stop("cbind(successes, failures) already carries the number of ",
             "trials; drop the trials() addition term (write either ",
             "cbind(s, f) ~ ... or s | trials(n) ~ ...)", call. = FALSE)
  }
  ri$resp <- args[[1L]]
  ri$aterms[["trials"]] <- call("+", args[[1L]], args[[2L]])
  ri$cbind_resp <- TRUE
  ri
}

#' Evaluate one special-term tuning argument (gp's k/c/iso, rr's d,
#' se's sigma flag). These are user code, so they resolve in the
#' environment the formula was written in (brms does the same); only the
#' evaluated value reaches the spec, so the frame and predict() never
#' re-evaluate them. gp's c is per-dimension (brms convention), so it
#' alone may be a vector; its length-vs-D check lives in the frame,
#' which knows D.
#'
#' @noRd
eval_spec_arg <- function(expr, nm, env, fn = "gp") {
  val <- tryCatch(eval(expr, env), error = function(e) {
    frm_stop(fn, "(): cannot evaluate ", nm, " = ", deparse1(expr), ": ",
             conditionMessage(e), call. = FALSE)
  })
  if (length(val) != 1L && nm != "c") {
    frm_stop(fn, "(): ", nm, " = ", deparse1(expr),
             " must be a single value (got length ", length(val), ")",
             call. = FALSE)
  }
  if (nm %in% c("iso", "sigma", "scale", "gr", "cmc", "cor")) {
    if (!is.logical(val) || is.na(val)) {
      frm_stop(fn, "(): ", nm, " = ", deparse1(expr),
               " must be TRUE or FALSE", call. = FALSE)
    }
    return(isTRUE(val))
  }
  if (!is.numeric(val) || !length(val) || !all(is.finite(val))) {
    frm_stop(fn, "(): ", nm, " = ", deparse1(expr),
             " must be finite and numeric", call. = FALSE)
  }
  if (nm %in% c("k", "d")) {
    if (val < 1 || val != trunc(val)) {
      frm_stop(fn, "(): ", nm, " = ", deparse1(expr),
               " must be a positive whole number", call. = FALSE)
    }
    return(as.integer(val))
  }
  if (any(val <= 0)) {
    frm_stop(fn, "(): ", nm, " = ", deparse1(expr), " must be positive",
             call. = FALSE)
  }
  as.numeric(val)
}

#' brms's `gp(..., by = NA, k = NA, cov = "exp_quad", iso = TRUE,
#' gr = TRUE, cmc = TRUE, scale = TRUE, c = 5/4)`, read from brms 2.23.0
#' (`R/formula-gp.R`). Every unnamed argument is a covariate, as brms's
#' `...` takes them. Names match exactly: `[[` and not `$`, because
#' `aa$c` would partial-match `cmc` when only `cmc` is written.
#'
#' `by` is a bare column name, as in brms, which deparses it and reads it
#' with `get()`. A factor (or character or logical) `by` fits one GP per
#' level under `cmc = TRUE` and contrast GPs under `cmc = FALSE`; a
#' numeric `by` multiplies one GP.
#'
#' @noRd
parse_gp_call <- function(tm, env) {
  aa <- as.list(tm)[-1]
  nms <- names(aa) %||% rep("", length(aa))
  argn <- c("by", "k", "cov", "iso", "gr", "cmc", "scale", "c")
  vars <- aa[!nzchar(nms)]
  bad <- setdiff(nms[nzchar(nms)], argn)
  if (length(vars) < 1L || length(bad)) {
    frm_stop("gp() takes 1-3 variables plus brms's named arguments ",
             paste(argn, collapse = ", "),
             if (length(bad)) paste0(" (unknown: ",
                                     paste(bad, collapse = ", "), ")"),
             ": gp(x), gp(x, k = 30), gp(x1, x2), gp(x, by = f)",
             call. = FALSE)
  }
  if (anyDuplicated(nms[nzchar(nms)])) {
    frm_stop("gp(): an argument is given twice", call. = FALSE)
  }
  if (length(vars) > 3L) {
    frm_stop("gp() supports at most 3 dimensions (got ", length(vars),
             ")", call. = FALSE)
  }
  arg <- function(nm) if (nm %in% nms) aa[[match(nm, nms)]] else NULL
  by <- arg("by")
  if (!is.null(by) && (identical(by, NA) || identical(by, quote(NA)))) {
    by <- NULL
  }
  if (!is.null(by) && !is.name(by)) {
    frm_stop("gp(): by = must name one column of the data, as in brms, ",
             "which reads it with get(); got ", deparse1(by),
             ". Make the variable a column first", call. = FALSE)
  }
  k <- arg("k")
  k <- if (is.null(k) || identical(k, NA) || identical(k, quote(NA))) {
    NULL
  } else {
    eval_spec_arg(k, "k", env)
  }
  cov <- arg("cov")
  cov <- if (is.null(cov)) "exp_quad" else {
    v <- tryCatch(eval(cov, env), error = function(e) NULL)
    if (!is.character(v) || length(v) != 1L || is.na(v)) {
      frm_stop("gp(): cov = must be one kernel name, such as \"exp_quad\"",
               call. = FALSE)
    }
    v
  }
  if (identical(cov, "matern12")) cov <- "exponential"
  if (!cov %in% c("exp_quad", "matern52", "matern32", "exponential")) {
    frm_stop("'", cov, "' is not a valid GP covariance kernel. Valid ",
             "kernels are: 'exp_quad', 'matern52', 'matern32', ",
             "'exponential'", call. = FALSE)
  }
  flag <- function(nm, default) {
    v <- arg(nm)
    if (is.null(v)) default else eval_spec_arg(v, nm, env)
  }
  cc <- arg("c")
  list(
    exprs = vars,
    by = by,
    k = k,
    cov = cov,
    # brms ignores iso with one covariate and defaults it to TRUE
    iso = length(vars) == 1L || flag("iso", TRUE),
    gr = flag("gr", TRUE),
    cmc = flag("cmc", TRUE),
    scale = flag("scale", TRUE),
    c = if (is.null(cc)) 5 / 4 else eval_spec_arg(cc, "c", env)
  )
}

#' Positional-or-named argument matching for the predictor specials that
#' take a fixed argument list (parse_field_term()). R's own
#' partial matching is deliberately not reproduced: a misspelled name
#' should be an error, not a silent match.
#'
#' @noRd
match_special_args <- function(call_expr, argn, fn) {
  aa <- as.list(call_expr)[-1]
  nms <- names(aa) %||% rep("", length(aa))
  bad <- setdiff(nms[nzchar(nms)], argn)
  if (length(bad)) {
    frm_stop(fn, "(): unknown argument(s) ", paste(bad, collapse = ", "),
             " (takes ", paste(argn, collapse = ", "), ")", call. = FALSE)
  }
  out <- stats::setNames(vector("list", length(argn)), argn)
  for (i in which(nzchar(nms))) out[[nms[i]]] <- aa[[i]]
  free <- argn[vapply(out, is.null, TRUE)]
  pos <- which(!nzchar(nms))
  if (length(pos) > length(free)) {
    frm_stop(fn, "(): too many arguments (takes ",
             paste(argn, collapse = ", "), ")", call. = FALSE)
  }
  for (i in seq_along(pos)) out[[free[i]]] <- aa[[pos[i]]]
  out
}

#' A predictor special that a registered covariance structure introduces,
#' such as `car(M, gr = g)` or `spde(fem, gr = node)`. The structure's
#' `term` slot names the arguments and reads them; the parser matches
#' them, so every such special takes positional and named arguments the
#' same way and refuses a misspelled one. The block is one intercept per
#' level of the grouping variable `gr`, which every such special names.
#'
#' @noRd
parse_field_term <- function(tm, env) {
  fn <- as.character(tm[[1L]])
  tt <- cs_entry(fn)[["term"]]
  a <- match_special_args(tm, tt[["args"]], fn)
  spec <- tt[["parse"]](a, env)
  if (is.null(a[["gr"]])) {
    frm_stop(fn, "() needs a grouping variable: ", tt[["usage"]],
             call. = FALSE)
  }
  list(special = fn, spec = spec, gr = a[["gr"]], label = deparse1(tm))
}

#' The predictor specials that registered covariance structures
#' introduce: every entry with a `term` slot.
#'
#' @noRd
field_specials <- function() {
  ents <- cs_entries()
  names(ents)[vapply(ents, function(e) !is.null(e[["term"]]), TRUE)]
}

#' Refuse a call wrapped around a bar term that names no covariance
#' structure.
#'
#' The wrapper is how a formula names a block's structure: `diag(x |
#' g)`, `ar1(0 + t | g)`. reformulas finds a bar inside ANY call, so a
#' wrapper that no structure answers to was dropped and the term fitted
#' with the default `us` block, with no word: `foo(1 | g)`, a misspelled
#' structure, a structure whose package is not loaded, and the internal
#' `us_t(1 | g)` all fitted `(1 | g)` (frmtmb 0.73.0). The crossing
#' operators keep their own refusal in parse_linpred().
#'
#' @noRd
check_bar_wrapper <- function(tm, known, where = NULL) {
  hd <- bar_wrapper_head(tm, known)
  if (is.null(hd)) return(invisible(NULL))
  if (!is.null(where)) {
    frm_stop(where, ": ", hd, "() is not a covariance structure, so ",
             deparse1(tm), " names no group-level term of the model. Name ",
             "a term as the model writes it, (1 | g) or diag(x | g)",
             call. = FALSE)
  }
  if (hd %in% c("us_t", "diag_t")) {
    frm_stop(hd, "() is the structure gr(g, dist = \"student\") builds, ",
             "not a spelling of its own: write (x | gr(g, dist = ",
             "\"student\")) instead of ", deparse1(tm), call. = FALSE)
  }
  frm_stop(hd, "() is not a covariance structure, so ", deparse1(tm),
           " names no block. The structures written around a bar term ",
           "are: ", paste0(setdiff(known, c("propto", "gr_cov", "gr_prec",
                                             field_specials(),
                                             "gp", "hsgp")),
                            "()", collapse = ", "),
           ". A structure another package supplies is available once that ",
           "package is loaded", call. = FALSE)
}

#' The head of the first call between the top of `tm` and a bar term
#' that names no structure, or `NULL`. The path to every bar is walked
#' through `(` and through the known wrappers, at any depth, so
#' `foo(bar(1 | g))` and `diag(foo(1 | g))` are found as `foo(1 | g)` is;
#' a bar's own arguments (gr(), mm(), mo()) are not on the path. The
#' crossing operators keep their own refusal in parse_linpred().
#'
#' @noRd
bar_wrapper_head <- function(tm, known) {
  is_bar <- function(e) {
    is.call(e) && is.name(e[[1L]]) && as.character(e[[1L]]) %in% c("|", "||")
  }
  has_bar <- function(e) {
    if (!is.call(e)) return(FALSE)
    if (is_bar(e)) return(TRUE)
    any(vapply(as.list(e)[-1L], function(a) {
      !identical(a, quote(expr = )) && has_bar(a)
    }, NA))
  }
  rec <- function(e) {
    if (!is.call(e) || is_bar(e)) return(NULL)
    hd <- if (is.name(e[[1L]])) as.character(e[[1L]]) else deparse1(e[[1L]])
    if (hd %in% c(":", "*", "/", "-")) return(NULL)
    if (hd %in% c("(", "+", known)) {
      for (a in as.list(e)[-1L]) {
        if (identical(a, quote(expr = ))) next
        h <- rec(a)
        if (!is.null(h)) return(h)
      }
      return(NULL)
    }
    if (has_bar(e)) hd else NULL
  }
  rec(tm)
}

#' Is `tm` a call to a registered field special, as a whole term?
#'
#' @noRd
is_field_term <- function(tm) {
  is.call(tm) && is.name(tm[[1L]]) &&
    as.character(tm[[1L]]) %in% field_specials()
}

#' Multi-membership random effects
#'
#' `(x | mm(g1, g2, ...))` says that one observation belongs to SEVERAL
#' levels of one grouping factor at once: a pupil taught in more than
#' one school, a fish caught in more than one net, a paper written by
#' more than one author. `mm()` is written where the grouping factor of
#' a bar term goes, and `mmc()` supplies the member-specific covariate
#' of a random slope over it. Both spellings follow brms.
#'
#' @section What mm() changes:
#'
#' Only the random-effect design matrix. The membership variables are
#' pooled into ONE grouping factor whose levels are every level named by
#' any member, and the block over them is an ordinary `us` (or `diag`)
#' block, exactly the block `(x | g)` would build. What differs is the
#' design row: instead of putting a 1 in one level's column it puts
#' weight `w_j` in each member level's column, so the effect the
#' observation sees is the weighted average of its members' effects.
#'
#' Everything downstream is therefore unchanged. The covariance is the
#' usual one, the Laplace approximation is the usual one, and
#' [ranef()], [VarCorr()], [ngrps()], `fitted()`, `simulate()` and
#' `predict()` all read the block with no multi-membership branch.
#'
#' The group is named as brms names it, `mm` and the members:
#' `(1 | mm(g1, g2, weights = cbind(w1, w2)))` is the group `mmg1g2` in
#' `ranef()`, `VarCorr()`, `variables()` (`sd_mmg1g2__Intercept`) and
#' `set_prior(group = "mmg1g2")`.
#'
#' `(x | mm(g1, g2, cor = FALSE))` and `(x || mm(g1, g2))` are one block
#' whose columns have their own standard deviations and no correlation,
#' as in brms.
#'
#' @section Levels are pooled:
#'
#' The pooled level set is each membership variable's own levels,
#' concatenated in the order the variables were written and then
#' deduplicated - brms builds it the same way. So `mm(g1, g2)` and
#' `mm(g2, g1)` fit the same model but order the coefficients
#' differently, and a level that only one of the two variables carries
#' still gets its own coefficient. Because the members share one level
#' set, the same label in `g1` and in `g2` means the same school, which
#' is the point of the term; relabel one of them if it does not.
#'
#' @section Weights:
#'
#' `weights` is a matrix with one row per observation and one column per
#' membership variable, usually built with `cbind()`. Without it every
#' member gets `1/J`, where `J` is the number of membership variables,
#' and that default is NOT rescaled. With it, `scale = TRUE` (the
#' default) divides each row by its sum, so the weights become
#' proportions; `scale = FALSE` uses the numbers as they are, negative
#' ones included. Scaling refuses negative weights and rows that sum to
#' zero, because neither has a proportion to be normalized to.
#'
#' @section Member-specific covariates:
#'
#' `mmc(x1, x2)` is ONE random-slope coefficient whose covariate value
#' differs by member: member 1 uses `x1`, member 2 uses `x2`. It takes
#' one variable per membership variable, they must be numeric, and it
#' has to be a term of its own on the left of the bar. A plain column on
#' the left of the bar - `(1 + z | mm(g1, g2))` - is the other case: one
#' slope whose covariate is the same for every member.
#'
#' @section What is refused:
#'
#' \describe{
#'   \item{Other covariance structures}{`mm()` carries `us`, `diag` and
#'     `cov =` only. `ar1()`, `cs()`, `toep()`, `exp()` and the rest all
#'     describe a covariance over the block's levels, and the pooled
#'     membership levels have no order and no coordinates for one to be
#'     defined on.}
#'   \item{brms's other `mm()` arguments}{`dist =` is
#'     `gr(g, dist = "student")` over one factor (see
#'     [frmtmb-student-re]). `pw =` has no equivalent yet.}
#'   \item{Terms that disagree under one key}{Different weights under one
#'     `|ID|` key are refused: brms reads the first term's weights for every
#'     term, and frmtmb will not pick one silently.}
#'   \item{Non-name members}{`mm()` reads its membership variables as
#'     column names, as brms does. Build the column first.}
#' }
#'
#' @section Keys and known covariances:
#'
#' `(x | p | mm(g1, g2))` and `(x | mm(g1, g2, id = "p"))` link the term
#' to every other term with the key `p` over the same members, in any
#' predictor or response, as `|ID|` does over a plain factor. The merged
#' block has one unstructured covariance over the pooled levels. The
#' linked terms take one set of weights.
#'
#' `(x | mm(g1, g2, cov = A))` is brms's known covariance over the pooled
#' levels: `A` is a square matrix whose dimnames cover every level of
#' every member, usually passed in `data2`, and the effects follow
#' `A %x% Sigma` as they do under `gr(g, cov = A)`. Each row is still the
#' weighted sum over its members.
#'
#' On `newdata`, a membership level that was not in the fitted data
#' needs `allow_new_levels = TRUE`; that member then contributes the
#' population value while the row's remaining members still contribute
#' their fitted effects.
#'
#' @section One covariance per by-level:
#'
#' `mm(g1, g2, by = cbind(f1, f2))` is brms's by-split: `by` is a matrix
#' with one column per membership variable, and each pooled level gets
#' the covariance of its by-level. A pooled level must have one
#' by-level wherever it appears, in any member column; brms refuses the
#' data otherwise, and so does frmtmb, with brms's message. The block
#' splits into one block per by-level, and the standard deviations take
#' brms's names, `sd_mmg1g2__Intercept:cbind(f1, f2)1` (brms evaluates
#' `cbind()` of two factors to their integer codes). A new level on
#' `newdata` takes the covariance of the by-level its own member column
#' names. The same split over a single grouping factor is
#' `gr(g, by = f)`.
#'
#' @return `mm()` and `mmc()` are formula terms, not free-standing
#'   functions: `bf()` reads them at parse time, and the value they
#'   contribute is the shared multi-membership random-effect block of
#'   the model, reachable through [ranef()] and [VarCorr()]. This page
#'   itself documents the term grammar and returns nothing.
#' @name frmtmb-multimembership
#' @seealso [ranef()] and [VarCorr()] for the fitted block,
#'   `vignette("brms-migration")` for the porting notes, and
#'   [frm_compat()] for what `mm()` may be combined with.
#' @examples
#' set.seed(1)
#' n <- 200
#' d <- data.frame(
#'   x = rnorm(n),
#'   school1 = factor(sample(letters[1:8], n, TRUE)),
#'   school2 = factor(sample(letters[5:12], n, TRUE)),
#'   share1 = runif(n, 0.5, 1)
#' )
#' d$share2 <- 1 - d$share1
#' u <- rnorm(12, 0, 0.8)
#' names(u) <- letters[1:12]
#' d$y <- 1 + 0.5 * d$x +
#'   0.5 * u[as.character(d$school1)] +
#'   0.5 * u[as.character(d$school2)] + rnorm(n, 0, 0.5)
#'
#' # equal membership: each pupil is half of each school
#' fit <- frm(bf(y ~ x + (1 | mm(school1, school2))) + gaussian(),
#'            data = d)
#' summary(fit)
#' # one coefficient per pooled school level
#' ranef(fit)
#'
#' # the time each pupil spent in each school, as proportions
#' frm(bf(y ~ x + (1 | mm(school1, school2,
#'                        weights = cbind(share1, share2)))) + gaussian(),
#'     data = d)
NULL

#' Does an expression CALL a named function anywhere inside it?
#'
#' `all.names()` cannot answer this: it returns bare variable names too,
#' so a column called `mm` would look like a call to `mm()`.
#'
#' @noRd
calls_function <- function(e, nm) {
  if (!is.call(e)) return(FALSE)
  hd <- e[[1L]]
  if (is.name(hd) && identical(as.character(hd), nm)) return(TRUE)
  for (i in seq_along(e)[-1L]) {
    # the empty argument of m[, 1] is the missing symbol, and binding it
    # to a local makes every later read of that local an error
    if (identical(e[[i]], quote(expr = ))) next
    if (calls_function(e[[i]], nm)) return(TRUE)
  }
  FALSE
}

#' The names of `nms` that `e` calls, in the order of `nms`. Every
#' special is found this way rather than with `all.names()`, which made a
#' column named `mo` or `ar` read as the special (`y ~ mo * z` was
#' refused as a crossed `mo()` term).
#'
#' @noRd
called_functions <- function(e, nms) {
  nms[vapply(nms, function(f) calls_function(e, f), NA)]
}

#' The specials brms requires to be a whole term, read off brms 2.23.0's
#' `regex_sp()` for the types its `find_terms()` checks with
#' `complete = TRUE`: `cs` (`terms_cs`), `sm` (`terms_sm`), `gp`
#' (`terms_gp`), `ac` (`terms_ac`) and `mmc`. `mo()`, `me()` and `mi()`
#' are checked with `complete = FALSE` there and may sit in an
#' interaction, as they may here. `test-brms-formula-priors.R` compares
#' this list with brms's own regular expression when brms is installed.
#'
#' @noRd
brms_whole_term_specials <- c(
  "cs", "cse", "s", "t2", "te", "ti", "gp", "mmc",
  "arma", "ar", "ma", "cosy", "unstr", "sar", "car", "fcor"
)

#' Why one top-level formula term misuses a whole-term special, or
#' `NULL`.
#'
#' `cs()`, a smooth, `gp()` and brms's other whole-term specials are read
#' only as terms of their own. Inside an interaction or another call
#' they reach the model matrix instead, and before this refusal
#' `y ~ x * cs(g)` fitted `y ~ x` and `y ~ x:s(z)` fitted `y ~ x`, both
#' without a word. brms refuses such a term by name. The judgement is
#' made on the labels `terms()` expands, as brms makes it, so
#' `s(z) * s(z)`, which collapses to `s(z)`, is not refused. A bar term
#' (`cs(x | g)`, a compound-symmetry covariance) is not this.
#'
#' @noRd
special_term_refusal <- function(tm) {
  if ("|" %in% all.names(tm)) return(NULL)
  used <- Filter(function(f) calls_function(tm, f), brms_whole_term_specials)
  if (!length(used)) return(NULL)
  bare <- function(e) {
    is.call(e) && is.name(e[[1L]]) &&
      as.character(e[[1L]]) %in% brms_whole_term_specials
  }
  if (bare(tm)) return(NULL)
  labs <- cs_term_labels(tm)
  bad <- if (is.null(labs)) deparse1(tm) else {
    Find(function(lab) {
      e <- str2lang(lab)
      any(vapply(used, function(f) calls_function(e, f), TRUE)) && !bare(e)
    }, labs)
  }
  if (is.null(bad)) return(NULL)
  fn <- used[[1L]]
  paste0("The term '", bad, "' is invalid: ", fn, "() makes a whole ",
         "term of its own, so it cannot sit inside an interaction or ",
         "another call. Write it as its own term, e.g. y ~ x + ", fn,
         "(z)", if (fn %in% c("s", "t2")) {
           paste0(", or give a smooth its varying coefficient with ",
                  "by =, e.g. s(z, by = x)")
         })
}

#' The formula helpers that build a model rather than a term.
#'
#' Written inside a formula, `y ~ x + set_rescor(TRUE)`, one of these
#' reached `model.frame()` as a variable and died there with R's
#' "invalid type (list) for variable", which names neither the helper
#' nor the fix. brms refuses the same terms by name
#' (`check_accidental_helper_functions()`). As there, a function the
#' user defined under the same name is left alone. A name that resolves
#' to nothing is refused too, since `frmtmb::frm()` with the package not
#' attached would otherwise die on "could not find function".
#'
#' @noRd
formula_helper_funs <- c("nlf", "lf", "set_rescor", "set_mecor")

#' @noRd
check_helper_in_formula <- function(terms_list, env) {
  ns <- asNamespace("frmtmb")
  for (tm in terms_list) {
    if (!is.call(tm) || !is.name(tm[[1L]])) next
    fn <- as.character(tm[[1L]])
    if (!fn %in% formula_helper_funs) next
    found <- get0(fn, envir = env %||% globalenv(), mode = "function")
    if (!is.null(found) && !identical(found, get(fn, envir = ns))) next
    frm_stop("Function '", fn, "' should not be part of the right-hand ",
             "side of a formula. It builds the model, so add it to the ",
             "formula instead: bf(y ~ x) + ", fn, "(...)", call. = FALSE)
  }
  invisible(NULL)
}

#' A term's labels as `terms()` expands them, or `NULL` when it cannot.
#' brms judges `cs()` placement on these labels, so `x * cs(g)` is
#' reported as `x:cs(g)`, and `cs(x) * cs(x)`, which `terms()` collapses
#' to `cs(x)`, is the one term it reads as.
#'
#' @noRd
cs_term_labels <- function(tm) {
  tryCatch({
    labs <- attr(stats::terms(stats::as.formula(call("~", tm))),
                 "term.labels")
    lapply(labs, str2lang)
    labs
  }, error = function(e) NULL)
}

#' The two refusals the `mo()` term readers share, one template each.
#'
#' @noRd
stop_mo_one_variable <- function() {
  frm_stop("mo() takes exactly one variable", call. = FALSE)
}

#' @noRd
stop_mo_crossed <- function(tm) {
  frm_stop("mo()/mi() cannot interact with another mo()/mi() term: ",
           deparse1(tm), call. = FALSE)
}

#' The factors of one interaction label, `a:b:c` -> `list(a, b, c)`.
#'
#' @noRd
colon_factors <- function(e) {
  if (is.call(e) && identical(e[[1L]], as.name(":"))) {
    return(c(colon_factors(e[[2L]]), colon_factors(e[[3L]])))
  }
  list(e)
}

#' The `mo()` entries and the other terms of one interaction term with a
#' `mo()` call in it (`mo(x):z`, `mo(x) * f`, `mo(x) * z * w`).
#'
#' brms reads such a term through `terms()`: every label with a `mo()`
#' factor is one special term, the other labels are ordinary terms, and
#' the other factors of a special label are the covariates its column
#' is multiplied by (`brms:::sp_model_matrix()`). Each entry keeps its
#' factors in the order `terms()` of the whole formula gives them
#' (`var_order`), because that is the order of brms's name: `z +
#' mo(x):z` is `z:mox`, `mo(x) * z` is `mox:z`.
#'
#' @noRd
mo_term_entries <- function(tm, var_order) {
  labs <- cs_term_labels(tm)
  if (is.null(labs)) {
    frm_stop("Cannot expand the term ", deparse1(tm), call. = FALSE)
  }
  mo <- list()
  rest <- list()
  for (lab in labs) {
    e <- str2lang(lab)
    fac <- colon_factors(e)
    is_mo <- vapply(fac, function(f) {
      is.call(f) && identical(f[[1L]], as.name("mo"))
    }, NA)
    nested <- !is_mo & vapply(fac, calls_function, NA, "mo")
    if (any(nested)) {
      frm_stop("mo() is only supported as a term of its own, a factor of ",
               "an interaction, or on the left of a group-level bar: ",
               deparse1(tm), call. = FALSE)
    }
    if (sum(is_mo) > 1L) stop_mo_crossed(tm)
    if (!any(is_mo)) {
      rest[[length(rest) + 1L]] <- e
      next
    }
    m <- fac[[which(is_mo)]]
    if (length(m) != 2L) {
      stop_mo_one_variable()
    }
    keys <- vapply(fac, deparse1, "")
    pos <- match(keys, var_order)
    ord <- order(ifelse(is.na(pos), .Machine$integer.max, pos),
                 seq_along(keys))
    others <- fac[!is_mo]
    mo[[length(mo) + 1L]] <- list(
      expr = m[[2L]],
      mult = if (length(others)) {
        Reduce(function(a, b) call(":", a, b), others)
      },
      factors = keys[ord])
  }
  list(mo = mo, rest = rest)
}

#' A group-level term with `mo()` calls on the left of its bar, each
#' replaced by a placeholder symbol: `(1 + mo(x) | g)` becomes
#' `(1 + .frm_mo1 | g)`. The frame gives the placeholder a column of
#' ones (and newdata the same), and the objective multiplies the
#' column by the population-level term's monotonic transform, so the
#' group-level coefficient varies the coefficient of that term on its
#' own simplex, as brms's `(bsp[1] + r_1_2[J_1[n]]) * mo(simo_1, .)`
#' does. `map` holds the placeholders made so far, by name, each with
#' its `mo()` call (`key`) and that call's variable (`expr`).
#'
#' @noRd
mo_bar_rewrite <- function(tm, map) {
  acc <- new.env(parent = emptyenv())
  acc$map <- map
  rew <- function(e, in_lhs) {
    if (!is.call(e)) return(e)
    if (identical(e[[1L]], as.name("mo"))) {
      if (!in_lhs) {
        frm_stop("mo() can be a group-level term but not a grouping ",
                 "factor: ", deparse1(tm), call. = FALSE)
      }
      if (length(e) != 2L) {
        stop_mo_one_variable()
      }
      key <- deparse1(e)
      hit <- which(vapply(acc$map, `[[`, "", "key") == key)
      nm <- if (length(hit)) names(acc$map)[hit[1L]] else {
        nm <- paste0(".frm_mo", length(acc$map) + 1L)
        acc$map[[nm]] <- list(key = key, expr = e[[2L]])
        nm
      }
      return(as.name(nm))
    }
    if (identical(e[[1L]], as.name("|"))) {
      e[[2L]] <- rew(e[[2L]], TRUE)
      e[[3L]] <- rew(e[[3L]], FALSE)
      return(e)
    }
    for (i in seq_along(e)[-1L]) {
      ei <- e[[i]]
      if (!(is.symbol(ei) && !nzchar(as.character(ei)))) {
        e[[i]] <- rew(ei, in_lhs)
      }
    }
    e
  }
  term <- rew(tm, FALSE)
  list(term = term, map = acc$map)
}

# brms mm() arguments that describe something other than the membership
# design itself. Each has a spelling here that is already supported, so
# the refusal can name it rather than just say no.
mm_brms_only_args <- c("cor", "id", "pw", "dist")

#' brms multi-membership grouping: `(x | mm(g1, g2, weights = W))`.
#'
#' One observation belongs to SEVERAL levels of one grouping factor
#' (pupils taught in several schools), and its random-effect design row
#' is the weighted average of the member levels' effects. Only the Z
#' matrix changes: the block itself is an ordinary `us`/`diag` block
#' over the pooled level set, so the covariance, the likelihood and
#' every post-fit method are the single-membership ones.
#'
#' `weights` defaults to `1/J` on every row (brms `data_gr_local()`),
#' and `scale = TRUE` divides a supplied weight matrix by its row sums.
#' The member variables must be bare column names, as they are in brms,
#' which reads them with `as.character(substitute(list(...)))`.
#'
#' @noRd
parse_mm_call <- function(tm, env) {
  aa <- as.list(tm)[-1L]
  nms <- names(aa) %||% rep("", length(aa))
  bad <- setdiff(nms[nzchar(nms)],
                 c("weights", "scale", "by", "cov", mm_brms_only_args))
  if (length(bad)) {
    frm_stop("mm(): unknown argument(s) ", paste(bad, collapse = ", "),
             " (takes the membership variables plus weights =, scale = ",
             "and by = )", call. = FALSE)
  }
  used <- intersect(nms, mm_brms_only_args)
  if (length(used)) {
    frm_stop("mm(", used[1L], " = ) is not supported. brms's other mm() ",
             "arguments have spellings here that apply to any grouping ",
             "term: cor = and id = are read in a plain term, (x | mm(g1, ",
             "g2, cor = FALSE)) and (x | mm(g1, g2, id = \"q\")), which are ",
             "(x || mm(g1, g2)) and (x | q | mm(g1, g2)), and dist = is ",
             "gr(g, dist = \"student\") over a single-membership factor. ",
             "pw = has no equivalent yet",
             call. = FALSE)
  }
  groups <- aa[!nzchar(nms)]
  if (length(groups) < 2L) {
    frm_stop("mm() needs at least two membership variables: ",
             "(1 | mm(g1, g2)). One membership variable is an ordinary ",
             "grouping factor, (1 | g1)", call. = FALSE)
  }
  if (!all(vapply(groups, is.name, TRUE))) {
    nonnm <- vapply(groups[!vapply(groups, is.name, TRUE)], deparse1, "")
    frm_stop("mm(): each membership variable must be a bare column name; ",
             "got ", paste0("`", nonnm[1L], "`"),
             ". Build the column first, then name it", call. = FALSE)
  }
  gvars <- vapply(groups, as.character, "")
  if (anyDuplicated(gvars) && is.null(aa$weights)) {
    # mm(g, g) with the default weights is (1 | g) written twice, which
    # is a real degenerate case rather than a mistake, so it is allowed;
    # nothing to say here. The check exists only to document that.
    NULL
  }
  scale <- if (is.null(aa$scale)) TRUE else {
    eval_spec_arg(aa$scale, "scale", env, fn = "mm")
  }
  # brms's mm(by = ): a matrix with one by-variable column per member
  # (R/gr-by.R). The group is named without it, as brms names it.
  by <- NULL
  if (!is.null(aa[["by"]])) {
    by <- list(expr = aa[["by"]], label = deparse1(aa[["by"]]), fn = "mm")
    tm[["by"]] <- NULL
  }
  # brms's mm(cov = A) is a block property, not a part of the name
  cov_expr <- aa[["cov"]]
  if (!is.null(cov_expr)) tm[["cov"]] <- NULL
  list(groups = groups, gvars = gvars, weights_expr = aa$weights,
       scale = scale, by = by, cov_expr = cov_expr, label = deparse1(tm))
}

#' The design of a group-level category-specific term, `(cs(x) | g)`:
#' the arguments of its `cs()` calls, added up.
#'
#' brms reads the left side as `~ x` with an intercept of its own, so
#' `(cs(x) | g)`, `(1 + cs(x) | g)` and `(0 + cs(x) | g)` are one term,
#' and `(cs(0 + x) | g)` is the one without (`terms_cs()`). A term that
#' is not category-specific goes in a bar of its own, which brms says in
#' the same words.
#'
#' @noRd
cs_bar_lhs <- function(lhs, bar) {
  is_cs <- function(tm) {
    is.call(tm) && (identical(tm[[1L]], as.name("cs")) ||
                      identical(tm[[1L]], as.name("cse")))
  }
  walk <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("("))) return(walk(e[[2L]]))
    if (is.call(e) && identical(e[[1L]], as.name("+"))) {
      return(unlist(lapply(as.list(e)[-1L], walk), recursive = FALSE))
    }
    # cs(x) - 1 and 0 + cs(x): the intercept is the cs() term's
    if (is.call(e) && identical(e[[1L]], as.name("-")) &&
          is.numeric(e[[length(e)]])) {
      return(if (length(e) == 3L) walk(e[[2L]]))
    }
    if (is.numeric(e)) return(NULL)
    list(e)
  }
  tms <- walk(lhs)
  cs <- vapply(tms, is_cs, NA)
  if (!all(cs)) {
    frm_stop("Please specify category specific effects in separate ",
             "group-level terms. (", deparse1(bar), ") has ",
             paste(vapply(tms[!cs], deparse1, ""), collapse = ", "),
             " beside its cs()", call. = FALSE)
  }
  args <- lapply(tms, function(tm) {
    if (length(tm) != 2L) {
      frm_stop("A group-level cs() takes one formula, (cs(x) | g): (",
               deparse1(bar), ")", call. = FALSE)
    }
    if (any(grepl("^\\.frm_mo[0-9]+$", all.vars(tm)))) {
      frm_stop("mo() inside cs() is not supported: (", deparse1(bar), ")",
               call. = FALSE)
    }
    tm[[2L]]
  })
  Reduce(function(a, b) call("+", a, b), args)
}

#' A predictor's group-level terms in brms's order: brms numbers them by
#' their groups (`terms_re()`: `out[order(out$group), ]`), and its
#' parameter names, `ranef()`, `VarCorr()`, `ngrps()` and `summary()`
#' follow that order, so the blocks are built in it too. `order()` is
#' brms's own call, collation and all, and it keeps the written order
#' within a group.
#'
#' @noRd
re_brms_order <- function(re) {
  grp <- vapply(re, function(z) {
    if (is.null(z$mm)) deparse1(z$bar[[3L]]) else mm_group_name(z$mm)
  }, "")
  re[order(grp)]
}

#' brms's name for a multi-membership group: `mm` and its members,
#' `mmm1m2` for `mm(m1, m2, weights = )`, whatever the weights, scale or
#' by-variable. It is the group in
#' brms's prior rows, `sd_mmm1m2__Intercept` and `ranef()$mmm1m2`.
#'
#' @noRd
mm_group_name <- function(mms) {
  paste0("mm", paste(mms[["gvars"]], collapse = ""))
}

#' `gr(g, dist = )`: the latent density of a grouping term.
#'
#' brms's `gr()` takes `dist = "gaussian"` (the default) or
#' `"student"`. The Student-t form draws a level's effects as
#' `sqrt(nu * u_j) W z_j` with one inverse-chi-square mixing variable
#' `u_j` per LEVEL, which is the standard multivariate t with scale
#' matrix `W W'`; `frmtmb` uses that closed-form density directly.
#'
#' brms ESTIMATES `nu` with a `gamma(2, 0.1)` prior truncated at 1, and
#' the prior is doing the work: without one the profile likelihood in
#' `nu` is nearly flat, and joint ML runs to a boundary in a quarter to
#' a half of realistic designs. So
#' `nu` is FIXED here, at `dist_nu` (default
#' `student_nu_default`), which is the frequentist analogue of brms's
#' own `prior(constant(3), class = "df")`. Compare a few values with
#' `logLik()` rather than asking the data to choose one.
#'
#' Returns `NULL` when the term names no `dist`, so the gaussian path
#' is untouched.
#'
#' @noRd
parse_gr_dist <- function(ga, gvar, cls, bar, id_label, env) {
  nms <- names(ga) %||% rep("", length(ga))
  has_dist <- any(nms == "dist")
  has_nu <- any(nms == "dist_nu")
  if (!has_dist && !has_nu) return(NULL)
  if (!has_dist) {
    frm_stop("gr(dist_nu = ) sets the degrees of freedom of a Student-t ",
             "latent, so it only means something next to ",
             "dist = \"student\": ", deparse1(bar[[3]]), call. = FALSE)
  }
  dist <- tryCatch(eval(ga$dist, env), error = function(e) {
    frm_stop("gr(): cannot evaluate dist = ", deparse1(ga$dist), ": ",
             conditionMessage(e), call. = FALSE)
  })
  if (!is.character(dist) || length(dist) != 1L ||
      !dist %in% c("gaussian", "student")) {
    frm_stop("gr(dist = ) takes \"gaussian\" or \"student\" (brms's two), ",
             "got ", deparse1(ga$dist), call. = FALSE)
  }
  if (identical(dist, "gaussian")) {
    if (has_nu) {
      frm_stop("gr(dist = \"gaussian\", dist_nu = ) asks for degrees of ",
               "freedom on a gaussian latent, which has none. Write ",
               "dist = \"student\"", call. = FALSE)
    }
    return(list(student = FALSE, covstruct = cls, dist_nu = NULL))
  }
  if (!is.null(ga$cov) || !is.null(ga$prec)) {
    # brms writes this one as dfm .* (sd * (Lcov * z)), a per-level
    # scalar rescaling of a CORRELATED gaussian field. That is not a
    # multivariate t over the levels and has no closed-form marginal
    # density to hand the Laplace machinery.
    frm_stop("gr(cov = ) / gr(prec = ) with dist = \"student\" is not ",
             "supported: a relationship matrix correlates the LEVELS, and ",
             "the t's mixing variable is per level, so the joint density ",
             "over the field is not a multivariate t and has no closed ",
             "form here. Use dist = \"gaussian\" with the relationship ",
             "matrix, or the t latent without one", call. = FALSE)
  }
  if (calls_function(gvar[[1L]], "mm")) {
    frm_stop("gr(mm(...), dist = \"student\") is not supported: a ",
             "multi-membership row loads several levels at once, so the ",
             "per-level mixing variable of a t latent has no single value ",
             "on that row. Write (x | mm(g1, g2)) for the membership ",
             "design", call. = FALSE)
  }
  if (!is.null(id_label)) {
    frm_stop("An |ID|-keyed term cannot take dist = \"student\" yet: ",
             deparse1(bar), " is keyed |", id_label,
             "|, and merged blocks are assembled as gaussian ones. Write ",
             "the merged coefficients as one term, ",
             "(x1 + x2 | gr(g, dist = \"student\")), which is the same ",
             "multivariate-t block", call. = FALSE)
  }
  cs <- switch(cls, us = "us_t", diag = "diag_t", NULL)
  if (is.null(cs)) {
    frm_stop("dist = \"student\" is supported for the default (us) and ",
             "diag structures only; ", cls, "(", deparse1(bar),
             ") asks for a t-tailed ", cls,
             " block, whose density is not the multivariate t brms builds",
             call. = FALSE)
  }
  nu <- if (has_nu) {
    eval_spec_arg(ga$dist_nu, "dist_nu", env, fn = "gr")
  } else {
    student_nu_default
  }
  if (nu <= student_nu_floor) {
    frm_stop("gr(dist_nu = ) must exceed ", student_nu_floor,
             " so the latent has a finite variance to report and to ",
             "predict with; got ", nu, call. = FALSE)
  }
  list(student = TRUE, covstruct = cs, dist_nu = nu)
}

#' Split the left of a multi-membership bar into the ordinary design
#' terms and the `mmc()` member-specific covariates.
#'
#' `mmc(x1, x2)` is ONE random-slope coefficient whose covariate value
#' differs by member: member `k` uses argument `k`. brms builds it the
#' same way (`data_re()` emits one `Z_..._k` array per member for an
#' `mmc` term). The ordinary columns come first in the block, then the
#' `mmc()` terms in the order written.
#'
#' @noRd
split_mmc_lhs <- function(lhs, n_members, label) {
  plain <- list()
  mmc <- list()
  for (tm in split_plus(lhs)) {
    if (is.call(tm) && identical(tm[[1L]], as.name("mmc"))) {
      args <- as.list(tm)[-1L]
      if (any(nzchar(names(args) %||% rep("", length(args))))) {
        frm_stop("mmc() takes unnamed variables, one per membership ",
                 "variable: mmc(x1, x2)", call. = FALSE)
      }
      if (length(args) != n_members) {
        frm_stop("mmc() needs one variable per membership variable: ",
                 deparse1(tm), " has ", length(args), " but ", label,
                 " has ", n_members, call. = FALSE)
      }
      mmc[[length(mmc) + 1L]] <- list(exprs = args, label = deparse1(tm))
    } else {
      if (calls_function(tm, "mmc")) {
        frm_stop("mmc() must be a term of its own on the left of the bar, ",
                 "not part of ", deparse1(tm),
                 "; write (mmc(x1, x2) | mm(g1, g2))", call. = FALSE)
      }
      plain[[length(plain) + 1L]] <- tm
    }
  }
  # an mmc()-only left side keeps the implicit intercept, exactly as
  # (x | g) does; (0 + mmc(...) | mm(...)) drops it
  lhs_plain <- if (length(plain)) {
    Reduce(function(a, b) call("+", a, b), plain)
  } else {
    1
  }
  list(lhs = lhs_plain, mmc = mmc)
}

#' Drop redundant parentheses so a term can be inspected and re-split.
#'
#' @noRd
strip_parens <- function(e) {
  while (is.call(e) && identical(e[[1]], as.name("("))) e <- e[[2]]
  e
}

#' Drop a bar term written twice in one formula.
#'
#' brms reads a formula's terms through `terms()`, which keeps one copy
#' of a repeated label, so `(1 | g) + (1 | g)` is one block there. This
#' package built two, whose split of the one variance the data can see
#' is not identified. The comparison is on the terms as written, before
#' `||` or `/` expand, which is also brms's: `(x || g) + (1 | g)` is two
#' different terms that repeat the intercept, and is refused later as a
#' duplicated group-level effect.
#'
#' @noRd
drop_twin_bar_terms <- function(form) {
  raw <- split_plus(reformulas::RHSForm(form))
  key <- vapply(raw, function(tm) {
    if ("|" %in% all.names(tm) || "||" %in% all.names(tm)) {
      deparse1(strip_parens(tm))
    } else {
      NA_character_
    }
  }, "")
  twin <- !is.na(key) & duplicated(key)
  if (!any(twin)) return(form)
  reformulas::RHSForm(form) <- Reduce(function(a, b) call("+", a, b),
                                      raw[!twin])
  form
}

#' A formula without the variables that only a removed term names.
#'
#' brms reads the terms that stay, so `y ~ x + w - w` fits data without
#' `w`, and an `NA` in `w` drops no row. The formula is written again
#' from its term labels, and only when a variable goes: a formula whose
#' labels change, as the order of the factors in an interaction can, is
#' returned as it was.
#'
#' @noRd
drop_removed_vars <- function(form) {
  if (!"-" %in% all.names(form)) return(form)
  tms <- function(f, keep) {
    tryCatch(stats::terms(f, keep.order = keep), error = function(e) NULL)
  }
  tt <- tms(form, FALSE)
  if (is.null(tt)) return(form)
  new <- formula_from_labels(form, tt, attr(tms(form, TRUE), "term.labels"))
  if (!length(setdiff(all.vars(form), all.vars(new)))) return(form)
  tn <- tms(new, FALSE)
  same <- identical(attr(tn, "term.labels"), attr(tt, "term.labels")) &&
    identical(attr(tn, "intercept"), attr(tt, "intercept"))
  if (same) new else form
}

#' `form` written again as the sum of its term labels `labs`, with a `0`
#' in front where `tt`, its terms(), has no intercept.
#'
#' @noRd
formula_from_labels <- function(form, tt, labs) {
  vars <- as.list(attr(tt, "variables"))[-1L]
  parts <- c(lapply(labs, function(l) {
    e <- str2lang(l)
    bar <- is.call(e) && as.character(e[[1L]])[1L] %in% c("|", "||")
    if (bar) call("(", e) else e
  }), vars[attr(tt, "offset")])
  int <- attr(tt, "intercept")
  if (int == 0L || !length(parts)) parts <- c(list(int), parts)
  reformulas::RHSForm(form) <- Reduce(function(a, b) call("+", a, b), parts)
  form
}

#' A formula that removes something and holds a special or group-level
#' term, written as the sum of what is left.
#'
#' The parser takes those terms out of a sum one by one, and a `-` in the
#' sum is lost with the term it was read beside: `y ~ x + s(z) - 1` kept
#' its intercept. brms reads the labels of terms() here, and so does this.
#'
#' @noRd
resolve_removals <- function(form) {
  removes <- function(e) {
    if (!is.call(e) || !is.name(e[[1L]])) return(FALSE)
    switch(as.character(e[[1L]]), "-" = TRUE,
           "+" = , "(" = any(vapply(as.list(e)[-1L], removes, NA)), FALSE)
  }
  rhs <- reformulas::RHSForm(form)
  if (!removes(rhs)) return(form)
  specials <- c(brms_whole_term_specials, "mo", "mi", "me",
                autocor_term_names(), field_specials())
  if (!any(c("|", "||") %in% all.names(rhs)) &&
        !length(called_functions(rhs, specials))) {
    return(form)
  }
  tt <- tryCatch(stats::terms(form), error = function(e) NULL)
  if (is.null(tt)) return(form)
  formula_from_labels(form, tt, attr(tt, "term.labels"))
}

#' Every nested grouping `(x | a/b)` written as brms writes it:
#' `(x | a) + (x | a:b)`, outer factor first.
#'
#' reformulas expands `a/b` into `(x | b:a) + (x | a)`, which names the
#' inner group `b:a` and lists it first. brms 2.23.0 names it `a:b`, in
#' its prior rows (`set_prior(group = "a:b")`), its parameter names
#' (`sd_a:b__Intercept`), `ranef()`, `VarCorr()` and `summary()`, and
#' lists `a` first. Expanding before
#' splitForm() makes the block's own grouping factor brms's, so every
#' reader of `group_name` agrees without a translation of its own.
#' `a/b/c` is `a`, `a:b` and `a:b:c`, as in brms.
#'
#' A covariance wrapper, `diag(x | a/b)`, and an `|ID|` key,
#' `(x | p | a/b)`, are kept on each piece. A nested group inside
#' `gr()` or `mm()` is left alone: brms refuses `gr(a/b)`, and the
#' `gr()` parser refuses what it cannot read.
#'
#' @noRd
expand_slash_groups <- function(form) {
  raw <- split_plus(reformulas::RHSForm(form))
  is_bar <- function(e) {
    is.call(e) && as.character(e[[1L]])[1L] %in% c("|", "||")
  }
  pieces <- function(bar) {
    grp <- strip_parens(bar[[3L]])
    if (!(is.call(grp) && identical(grp[[1L]], as.name("/")))) return(NULL)
    lapply(re_expand_group(grp), function(g) {
      b <- bar
      b[[3L]] <- g
      b
    })
  }
  changed <- FALSE
  out <- list()
  for (tm in raw) {
    inner <- strip_parens(tm)
    new <- NULL
    if (is_bar(inner)) {
      new <- lapply(pieces(inner), function(b) call("(", b))
    } else if (is.call(inner) && is.name(inner[[1L]]) &&
                 length(inner) >= 2L && is_bar(strip_parens(inner[[2L]]))) {
      # a covariance wrapper keeps its other arguments on each piece
      new <- lapply(pieces(strip_parens(inner[[2L]])), function(b) {
        w <- inner
        w[[2L]] <- b
        w
      })
    }
    if (length(new)) {
      changed <- TRUE
      out <- c(out, new)
    } else {
      out[[length(out) + 1L]] <- tm
    }
  }
  if (!changed) return(form)
  reformulas::RHSForm(form) <- Reduce(function(a, b) call("+", a, b), out)
  form
}

#' Every `(x || g)` term as brms reads it: `(x | gr(g, cor = FALSE))`.
#'
#' brms (`split_re_terms()`) codes the whole left-hand side as ONE term,
#' with the formula's own contrasts, and gives every column its own sd
#' and no correlation. So `(1 + f || g)` has `Intercept`, `fb` and `fc`,
#' the columns of `(1 + f | g)`, and `diag()` over the whole term is that
#' structure. lme4 expands `||` term by term instead, which codes a
#' factor apart from the intercept and gives it a column for every level
#' (`fa`, `fb`, `fc` beside `Intercept`): one more sd than brms has, and
#' a different model. brms is the reference here.
#'
#' `gr(g, cor = FALSE)` and `mm(g1, g2, cor = FALSE)` are the same term,
#' and `gr(cor = TRUE)` is the default, so the argument is read here and
#' never reaches the `gr()` and `mm()` parsers. Under `||`, brms ignores
#' a `cor` argument, and so does this.
#'
#' Two cases differ. A known covariance or precision, `gr(g, cov = A)`,
#' is coded as the whole term too, `diag()` over it, and its frame fits
#' one block per column (`gr_known_split()`), brms's model: `(1 + f ||
#' gr(g, cov = A))` has `Intercept`, `fb` and `fc`, as in brms 2.23.0.
#' The multi-membership `mm(g1, g2, cov = A)` is
#' still split into lme4's one-term pieces, each its own block, which is
#' brms's model for numeric columns; a piece with several columns (a
#' factor) is refused when its frame is built (`within_struct`). An `|ID|` key
#' asks for correlation across terms, which `||` and `cor = FALSE` rule
#' out. brms refuses `(x | p || g)`, and this does. It drops the key from
#' `(x | p | gr(g, cor = FALSE))`, and so does this when every term under
#' the key says `cor = FALSE` (`check_id_cor_flags()`).
#'
#' @noRd
expand_double_verts <- function(form) {
  env <- environment(form)
  raw <- split_plus(reformulas::RHSForm(form))
  out <- list()
  # the terms as written, for messages: one queue per diag() bar, in
  # the order the terms appear, because two spellings (or an explicit
  # diag()) can rewrite to the same bar. NA is a term written as diag()
  queue <- new.env(parent = emptyenv())
  queue$written <- list()
  push <- function(bar, text) {
    key <- deparse1(bar)
    queue$written[[key]] <- c(queue$written[[key]], text)
  }
  id_no_cor <- list()
  for (tm in raw) {
    inner <- strip_parens(tm)
    orig <- paste0("(", deparse1(inner), ")")
    if (is.call(inner) && identical(inner[[1L]], as.name("|"))) {
      # R reads (x || p | g) as ((x || p) | g)
      lhs <- strip_parens(inner[[2L]])
      if (is.call(lhs) && identical(lhs[[1L]], as.name("||"))) {
        stop_id_double_vert(tm)
      }
      read <- bar_read_cor(bar_read_id(inner, env), env)
      if (!is.null(attr(read, "id_no_cor")) && bar_has_id_arg(inner)) {
        id_no_cor[[length(id_no_cor) + 1L]] <- list(
          label = attr(read, "id_no_cor"), group = bar_key_group(read[[3L]], env),
          by_id = TRUE,
          text = orig)
      }
      attr(read, "id_no_cor") <- NULL
      # in its brackets, so the sum the term goes back into still reads
      # it as one term
      if (!identical(read, inner)) {
        inner <- read
        tm <- call("(", read)
      }
    }
    if (!(is.call(inner) && identical(inner[[1L]], as.name("||")))) {
      if (is.call(inner) && identical(inner[[1L]], as.name("diag")) &&
            length(inner) == 2L) {
        push(strip_parens(inner[[2L]]), NA_character_)
      }
      out[[length(out) + 1L]] <- tm
      next
    }
    lhs <- strip_parens(inner[[2L]])
    if (is.call(lhs) && identical(lhs[[1L]], as.name("|"))) {
      stop_id_double_vert(tm)
    }
    rhs <- strip_parens(inner[[3L]])
    if (is.call(rhs) && identical(rhs[[1L]], as.name("gr")) &&
          "id" %in% names(rhs)) {
      stop_id_double_vert(tm)
    }
    if (is.call(rhs) && is.name(rhs[[1L]]) &&
          as.character(rhs[[1L]]) %in% c("gr", "mm")) {
      rhs <- drop_cor_arg(rhs, env)
    }
    if (is.call(rhs) && identical(as.character(rhs[[1L]])[1L], "mm") &&
          any(c("cov", "prec") %in% names(rhs))) {
      ex <- reformulas::expandDoubleVerts(
        stats::as.formula(call("~", call("||", lhs, rhs)), env = env))
      for (p in split_plus(strip_parens(reformulas::RHSForm(ex)))) {
        out[[length(out) + 1L]] <- call("diag", strip_parens(p))
        push(strip_parens(p), orig)
      }
      next
    }
    out[[length(out) + 1L]] <- call("diag", call("|", lhs, rhs))
    push(call("|", lhs, rhs), orig)
  }
  reformulas::RHSForm(form) <- Reduce(function(a, b) call("+", a, b), out)
  attr(form, "dblbar_written") <- queue$written
  attr(form, "id_no_cor") <- id_no_cor
  form
}

#' The group that a term's key names: `mm()`'s is its members, by brms's name
#' for them, as the terms in `parse_linpred()` key it.
#'
#' @noRd
bar_key_group <- function(rhs, env) {
  rhs <- strip_parens(rhs)
  if (is.call(rhs) && identical(rhs[[1L]], as.name("mm"))) {
    return(mm_group_name(parse_mm_call(rhs, env)))
  }
  deparse1(rhs)
}

#' Whether a bar term spells its key `gr(g, id = )` or `mm(g, id = )`.
#'
#' @noRd
bar_has_id_arg <- function(bar) {
  rhs <- strip_parens(bar[[3L]])
  is.call(rhs) && is.name(rhs[[1L]]) &&
    as.character(rhs[[1L]]) %in% c("gr", "mm") && "id" %in% names(rhs)
}

#' brms's refusal of an `|ID|` key beside `||`, `(x | p || g)` or
#' `(x || p | g)`.
#'
#' @noRd
stop_id_double_vert <- function(tm) {
  frm_stop("Invalid syntax used in group-level terms: ", deparse1(tm),
           ". An |ID| key correlates the terms that share it, and || ",
           "asks for no correlation, so the two do not combine. Write ",
           "(x | ID | g) or (x || g)", call. = FALSE)
}

#' A bar term whose `gr()` or `mm()` carries `cor =`, without it: as is
#' when `cor = TRUE`, the default, and as the `||` term when `cor =
#' FALSE`. Any other term is returned as it is.
#'
#' @noRd
bar_read_cor <- function(bar, env) {
  rhs <- strip_parens(bar[[3L]])
  if (!(is.call(rhs) && is.name(rhs[[1L]]) &&
          as.character(rhs[[1L]]) %in% c("gr", "mm") &&
          "cor" %in% names(rhs))) {
    return(bar)
  }
  fn <- as.character(rhs[[1L]])
  cor <- eval_spec_arg(rhs[["cor"]], "cor", env, fn = fn)
  rhs <- drop_cor_arg(rhs, env)
  if (cor) return(call("|", bar[[2L]], rhs))
  lhs <- strip_parens(bar[[2L]])
  # a key correlates the terms that share it, and this asks for no
  # correlation, so it has nothing to do if every term under it says so:
  # brms's program then holds one independent z per column. Whether every
  # term does is known only across the model (check_id_cor_flags())
  key <- NULL
  if (is.call(lhs) && identical(lhs[[1L]], as.name("|"))) {
    key <- deparse1(lhs[[3L]])
    lhs <- lhs[[2L]]
  }
  out <- call("||", lhs, rhs)
  attr(out, "id_no_cor") <- key
  out
}

#' A bar term whose `gr()` carries brms's `id =`, as the `|ID|` term it
#' is: `(x | gr(g, id = "a"))` is `(x | a | g)`, which brms 2.23.0
#' builds the same way (one correlated block over the terms that share
#' the id). `id = NA`, brms's default,
#' is no id. Both spellings at once name the key twice and are refused.
#' `(x | mm(g1, g2, id = "a"))` is `(x | a | mm(g1, g2))` the same way.
#' Any other term is returned as it is.
#'
#' @noRd
bar_read_id <- function(bar, env) {
  rhs <- strip_parens(bar[[3L]])
  if (!(is.call(rhs) && as.character(rhs[[1L]])[1L] %in% c("gr", "mm") &&
          "id" %in% names(rhs))) {
    return(bar)
  }
  fn <- as.character(rhs[[1L]])[1L]
  id <- tryCatch(eval(rhs[["id"]], env), error = function(e) {
    frm_stop(fn, "(): cannot evaluate id = ", deparse1(rhs[["id"]]), ": ",
             conditionMessage(e), call. = FALSE)
  })
  # brms's as_one_character(id, allow_na = TRUE)
  if (length(id) != 1L || !(is.character(id) || is.numeric(id) ||
                              is.logical(id) && is.na(id))) {
    frm_stop(fn, "(): id = ", deparse1(rhs[["id"]]), " must be a single ",
             "string, as in brms's ", fn, "(g, id = \"a\")", call. = FALSE)
  }
  rhs[["id"]] <- NULL
  if (identical(rhs[[1L]], as.name("gr")) && length(rhs) == 2L &&
        !nzchar(names(rhs)[2L] %||% "")) {
    rhs <- rhs[[2L]]
  }
  if (is.na(id)) return(call("|", bar[[2L]], rhs))
  lhs <- strip_parens(bar[[2L]])
  if (is.call(lhs) && identical(lhs[[1L]], as.name("|"))) {
    frm_stop("(", deparse1(bar), ") names its correlation id twice, as ",
             "|", deparse1(lhs[[3L]]), "| and as ", fn, "(id = ). Write one of ",
             "them", call. = FALSE)
  }
  call("|", call("|", bar[[2L]], as.name(as.character(id))), rhs)
}

#' `gr()` or `mm()` without its `cor =` argument, which is checked to be
#' TRUE or FALSE even where it is ignored.
#'
#' @noRd
drop_cor_arg <- function(rhs, env) {
  if (!"cor" %in% names(rhs)) return(rhs)
  eval_spec_arg(rhs[["cor"]], "cor", env, fn = as.character(rhs[[1L]]))
  rhs[["cor"]] <- NULL
  # what is left of gr(g, cor = ) is the factor itself, as in brms
  if (identical(rhs[[1L]], as.name("gr")) && length(rhs) == 2L &&
        !nzchar(names(rhs)[2L] %||% "")) {
    return(rhs[[2L]])
  }
  rhs
}

#' The right-hand side `e` with brms's reserved `Intercept` term and
#' every intercept-removing `0` or `- 1` taken out of its top-level sum,
#' or `NULL` when nothing is left.
#'
#' @noRd
strip_rsv_intercept <- function(e) {
  is_num <- function(z, v) is.numeric(z) && length(z) == 1L && z %in% v
  if (identical(e, as.name("Intercept")) || is_num(e, 0)) return(NULL)
  if (is.call(e) && identical(e[[1L]], as.name("+"))) {
    if (length(e) == 2L) return(strip_rsv_intercept(e[[2L]]))
    a <- strip_rsv_intercept(e[[2L]])
    b <- strip_rsv_intercept(e[[3L]])
    if (is.null(a)) return(b)
    if (is.null(b)) return(a)
    return(call("+", a, b))
  }
  if (is.call(e) && identical(e[[1L]], as.name("-"))) {
    if (length(e) == 2L && is_num(e[[2L]], 1)) return(NULL)
    if (length(e) == 3L && is_num(e[[3L]], c(0, 1))) {
      return(strip_rsv_intercept(e[[2L]]))
    }
    if (length(e) == 3L) {
      return(call("-", strip_rsv_intercept(e[[2L]]) %||% 1, e[[3L]]))
    }
  }
  e
}

#' brms's reserved `Intercept` in a fixed-effect formula, read as the
#' formula with an intercept, or `NULL` when the formula does not use it.
#'
#' brms reserves `Intercept` in a formula that removes the intercept
#' (brms 2.23.0 `has_rsv_intercept()`): `y ~ 0 + Intercept + x` gets a
#' column of ones named `Intercept` and treatment contrasts for its
#' factors, as if the intercept were there, so the likelihood is that of
#' `y ~ 1 + x`. The one difference is that the intercept is then an
#' ordinary population-level coefficient: brms does not center the
#' design for it, and a class "b" prior reaches it where a class
#' "Intercept" prior does not. So the formula is rewritten here to the
#' one with an intercept, and the caller marks the linear predictor
#' `center = FALSE`, which is also what `bf(center = FALSE)` sets.
#'
#' `pos` is the number of terms written before `Intercept`. brms's design
#' puts the column there, after the columns of those terms, and the frame
#' moves it there so the coefficients come in brms's order.
#'
#' Only `Intercept` as a term of its own is read. Inside another term
#' (`Intercept:x`, `I(2 * Intercept)`) brms multiplies by its column of
#' ones, which spells a different term; that is refused by name rather
#' than guessed. brms's deprecated lower-case `intercept` is read as
#' brms reads it, a data column of ones with a warning; `lower` says so,
#' and is all the result holds when `Intercept` itself is absent.
#'
#' @noRd
rsv_intercept_fixed <- function(fixed) {
  vars <- all.vars(fixed)
  if (!any(c("Intercept", "intercept") %in% vars)) return(NULL)
  tt <- tryCatch(stats::terms(fixed), error = function(e) NULL)
  if (is.null(tt) || attr(tt, "intercept") != 0L) return(NULL)
  # brms's data_rsv_intercept(): the lower-case name is a data column of
  # ones, with a deprecation warning, so its coefficient keeps its own
  # name, `intercept`
  lower <- "intercept" %in% vars
  if (lower) {
    frm_warning("Reserved variable name 'intercept' is deprecated. ",
                "Please use 'Intercept' instead.", call. = FALSE)
    if (!"Intercept" %in% vars) return(list(lower = TRUE))
  }
  labs <- attr(tt, "term.labels")
  k <- match("Intercept", labs)
  rhs <- strip_rsv_intercept(reformulas::RHSForm(fixed))
  new <- stats::as.formula(call("~", if (is.null(rhs)) 1 else {
    call("+", 1, rhs)
  }), env = environment(fixed))
  tn <- tryCatch(stats::terms(new), error = function(e) NULL)
  if (is.na(k) || is.null(tn) || "Intercept" %in% all.vars(new) ||
        attr(tn, "intercept") != 1L ||
        !identical(attr(tn, "term.labels"), labs[-k])) {
    frm_stop("`Intercept` is brms's reserved intercept only as a term of ",
             "its own in a formula without an intercept, as in ",
             "y ~ 0 + Intercept + x. '", deparse1(reformulas::RHSForm(fixed)),
             "' uses it inside another term or in a form frmtmb cannot ",
             "read. Write that term without it (Intercept:x is x), or ",
             "rename the data column if `Intercept` is a covariate",
             call. = FALSE)
  }
  list(fixed = new, pos = k - 1L, lower = lower)
}

#' Undo `parse_linpred()`'s `.frm_<name>` aliases of the special names
#' `specials` in `e`, an expression or a formula, whose attributes are
#' kept.
#'
#' @noRd
unsub_specials <- function(e, specials) {
  if (!is.call(e)) return(e)
  hd <- e[[1L]]
  if (is.name(hd)) {
    nm <- as.character(hd)
    if (startsWith(nm, ".frm_") && substring(nm, 6L) %in% specials) {
      e[[1L]] <- as.name(substring(nm, 6L))
    }
  }
  for (i in seq_along(e)[-1L]) {
    ei <- e[[i]]
    if (is.call(ei)) e[[i]] <- unsub_specials(ei, specials)
  }
  e
}

#' Split one linear-predictor RHS (a one-sided formula) into a parametric
#' fixed formula, random-effect terms (reformulas), and mgcv smooth
#' specifications.
#'
#' This is the first stage of the formula-to-design-matrix pipeline and
#' the only place that reads predictor syntax. It takes the RHS of one
#' dpar formula plus the environment it was written in, and returns a
#' list with one slot per term family: `fixed` (the parametric formula),
#' `re` (bar terms with their covariance structure, `|ID|` key, and
#' known covariance or rank), `smooth`, `mo`, `miterms`, `meterms`,
#' `csterms`, `gpterms`, `fieldterms` (the predictor specials of
#' registered structures, car() and spde()), and `rhs` (the
#' expanded formula).
#' Every entry is an unevaluated expression plus its tuning values; the
#' data is never touched here. `assemble_frame()` turns these slots into
#' design matrices and random-effect blocks.
#'
#' @noRd
parse_linpred <- function(rhs_form, env) {
  environment(rhs_form) <- env
  rhs_form <- resolve_removals(drop_removed_vars(rhs_form))
  rhs_form <- drop_twin_bar_terms(rhs_form)
  # after the twin check, which compares terms as written, as brms does
  rhs_form <- expand_slash_groups(rhs_form)
  rhs_form <- expand_double_verts(rhs_form)
  # rewritten by the closures below, so held where they can write it
  track <- new.env(parent = emptyenv())
  track$dblbar_written <- attr(rhs_form, "dblbar_written")
  attr(rhs_form, "dblbar_written") <- NULL
  id_no_cor <- attr(rhs_form, "id_no_cor")
  attr(rhs_form, "id_no_cor") <- NULL
  # terms()'s order of the variables, which orders the factors of an
  # interaction label as brms names it: `z + mo(x):z` is brms's `z:mox`
  mo_var_order <- tryCatch(
    vapply(as.list(attr(stats::terms(rhs_form), "variables"))[-1L],
           deparse1, ""),
    error = function(e) character(0))
  # the `mo()` calls that group-level terms read, by placeholder name
  # (mo_bar_rewrite())
  mo_re_map <- list()

  # Pull smooth terms out at the top level before splitForm sees them
  # (splitForm strips s()/t2() regardless of its specials argument).
  # Evaluating the calls with mgcv's own constructors parses k=, by=,
  # bs=, and multi-variable smooths for free.
  terms_list <- split_plus(reformulas::RHSForm(rhs_form))
  check_helper_in_formula(terms_list, env)
  # a whole-term special inside a larger term is refused here, and a term
  # that terms() collapses to bare specials (s(z) * s(z)) becomes them,
  # so every branch below sees a special only as a term of its own
  terms_list <- unlist(lapply(terms_list, function(tm) {
    # a special an extension supplies, written while that extension is
    # not loaded, is refused by name before anything reads it as a
    # misplaced special or as a variable
    check_extension_specials(tm)
    # an autocorrelation term crossed with another keeps its own, more
    # specific refusal in the loop below
    crossed_ac <- is.call(tm) &&
      as.character(tm[[1]])[1] %in% c(":", "*", "/") &&
      length(called_functions(tm, autocor_term_names())) > 0L
    bad <- if (!crossed_ac) special_term_refusal(tm)
    if (!is.null(bad)) frm_stop(bad, call. = FALSE)
    if ("|" %in% all.names(tm) ||
        (is.call(tm) && is.name(tm[[1L]]) &&
           as.character(tm[[1L]]) %in% brms_whole_term_specials) ||
        !any(vapply(brms_whole_term_specials,
                    function(f) calls_function(tm, f), TRUE))) {
      return(list(tm))
    }
    lapply(cs_term_labels(tm) %||% deparse1(tm), function(l) {
      if (is.character(l)) str2lang(l) else l
    })
  }), recursive = FALSE)
  # brms's cse() is cs() under a second name (the two are one function
  # there); the bar form stays whatever cs(x | g) is
  terms_list <- lapply(terms_list, function(tm) {
    if (is.call(tm) && identical(tm[[1L]], as.name("cse")) &&
        !("|" %in% all.names(tm))) {
      tm[[1L]] <- as.name("cs")
    }
    tm
  })
  # a whole-term special written twice is one term, as brms's terms()
  # keeps one copy of a repeated label: s(z) + s(z) built two smooths
  # with one column name
  sp_key <- vapply(terms_list, function(tm) {
    if (is.call(tm) && is.name(tm[[1L]]) &&
        as.character(tm[[1L]]) %in% brms_whole_term_specials) {
      deparse1(tm)
    } else {
      NA_character_
    }
  }, "")
  terms_list <- terms_list[!(!is.na(sp_key) & duplicated(sp_key))]
  is_smooth_call <- function(tm) {
    is.call(tm) && as.character(tm[[1]])[1] %in% c("s", "t2", "te", "ti")
  }
  # us_t / diag_t are reached through gr(dist = "student") and never
  # written directly: a bare us_t(x | g) would carry no degrees of
  # freedom, so it stays out of the special list and is refused by
  # check_bar_wrapper()
  supported_cs <- setdiff(cs_names(),
                          c("smooth", "us_t", "diag_t"))
  cs_specials <- unique(c(supported_cs, "rr", "propto"))
  for (tm in terms_list) check_bar_wrapper(tm, cs_specials)
  smooth <- list()
  mo <- list()
  miterms <- list()
  meterms <- list()
  csterms <- list()
  gpterms <- list()
  fieldterms <- list()
  acterms <- list()
  rest <- list()
  for (tm in terms_list) {
    # `x * (1 | g)` and `x:(1 | g)` are almost always a typo for `+`.
    # splitForm hoists the bar out and silently fits the `+` model, so
    # the user never learns the interaction was ignored. [lme4#196]
    if (is.call(tm) &&
        as.character(tm[[1]])[1] %in% c(":", "*", "/") &&
        any(c("|", "||") %in% all.names(tm))) {
      frm_stop("A random-effect term cannot be crossed with '",
               as.character(tm[[1]])[1], "': ", deparse1(tm),
               ". Did you mean '+'?", call. = FALSE)
    }
    # same trap for the autocor terms: without this, ar(...) inside an
    # interaction reaches the model matrix and dies inside stats::ar
    # with a message that points nowhere near the mistake
    if (is.call(tm) &&
        as.character(tm[[1]])[1] %in% c(":", "*", "/") &&
        length(called_functions(tm, autocor_term_names())) > 0L) {
      frm_stop("An autocorrelation term cannot be crossed with '",
               as.character(tm[[1]])[1], "': ", deparse1(tm),
               ". Write it as a separate term: y ~ ... + ",
               called_functions(tm, autocor_term_names())[1L], "(...)",
               call. = FALSE)
    }
    if (calls_function(tm, "me")) {
      # brms me(x, sdx): noise-free latent predictors (R/me.R). Checked
      # first, so that a me() inside a smooth, an interaction or a bar
      # term is refused by name rather than reaching a constructor
      pm <- parse_me_term(tm)
      meterms <- c(meterms, pm$entries)
      rest <- c(rest, pm$rest)
    } else if (is_smooth_call(tm)) {
      fn <- as.character(tm[[1]])[1]
      if (fn %in% c("te", "ti")) {
        frm_stop("te() and ti() smooths are not supported (no random-effect ",
                 "representation); use t2() instead", call. = FALSE)
      }
      smsp <- eval(tm, list(s = mgcv::s, t2 = mgcv::t2), enclos = env)
      # the term as written, whitespace removed: brms's name for it, and
      # the key conditional_smooths() selects and labels a term by
      attr(smsp, "frm_term") <- gsub("[ \t\r\n]+", "", deparse1(tm))
      # as R deparses it, which is brms's coef of class "sds"
      attr(smsp, "frm_term_brms") <- deparse1(tm)
      smooth[[length(smooth) + 1L]] <- smsp
    } else if (is.call(tm) && identical(tm[[1]], as.name("mo"))) {
      if (length(tm) != 2L) {
        stop_mo_one_variable()
      }
      mo[[length(mo) + 1L]] <- list(expr = tm[[2]], mult = NULL,
                                    factors = deparse1(tm))
    } else if (is.call(tm) &&
               as.character(tm[[1]])[1] %in% c(":", "*") &&
               calls_function(tm, "mo") && !calls_function(tm, "mi") &&
               !("|" %in% all.names(tm))) {
      # mo(x):z, mo(x) * f, mo(x) * z * w: the term's labels as terms()
      # expands them, each a mo() column times what its other factors
      # code, as brms's sp terms are (mo_term_entries())
      me <- mo_term_entries(tm, mo_var_order)
      mo <- c(mo, me$mo)
      rest <- c(rest, me$rest)
    } else if (is.call(tm) && identical(tm[[1]], as.name("mi"))) {
      # the interaction branch below reads the call with its own
      # message, because there the offending mi() sits inside a `:`
      ma <- mi_pred_args(tm, paste0("mi() in a predictor takes one ",
                                    "variable name: mi(x)"))
      miterms[[length(miterms) + 1L]] <- list(expr = ma$expr,
                                              mult = NULL, idx = ma$idx)
    } else if (is.call(tm) &&
               (identical(tm[[1]], as.name(":")) ||
                  identical(tm[[1]], as.name("*"))) &&
               length(called_functions(tm, c("mo", "mi"))) > 0L) {
      # mo(x):z / mo(x)*z (and mi versions): the special call on one
      # side, a plain multiplier term on the other. `*` also emits the
      # main effect, appended AFTER the interaction it implies; the
      # frame re-sorts into brms's terms() order before it numbers the
      # simplexes, so nothing here depends on the written order.
      op_star <- identical(tm[[1]], as.name("*"))
      sides <- list(tm[[2]], tm[[3]])
      is_sp <- vapply(sides, function(s) {
        is.call(s) && as.character(s[[1]])[1] %in% c("mo", "mi")
      }, TRUE)
      if (sum(is_sp) != 1L) {
        frm_stop("mo()/mi() interactions need the special on exactly one ",
                 "side of ':' or '*': ", deparse1(tm), call. = FALSE)
      }
      sp <- sides[[which(is_sp)]]
      other <- sides[[which(!is_sp)]]
      if (length(called_functions(other, c("mo", "mi")))) stop_mo_crossed(tm)
      spn <- as.character(sp[[1]])[1]
      if (spn == "mo") {
        entry <- list(expr = sp[[2]], mult = other)
        mo[[length(mo) + 1L]] <- entry
        if (op_star) mo[[length(mo) + 1L]] <- list(expr = sp[[2]],
                                                   mult = NULL)
      } else {
        ma <- mi_pred_args(sp, paste0("mi() in an interaction takes one ",
                                      "variable name: mi(x):z"))
        miterms[[length(miterms) + 1L]] <- list(expr = ma$expr,
                                                mult = other, idx = ma$idx)
        if (op_star) miterms[[length(miterms) + 1L]] <-
          list(expr = ma$expr, mult = NULL, idx = ma$idx)
      }
      if (op_star) rest[[length(rest) + 1L]] <- other
    } else if (is.call(tm) && identical(tm[[1]], as.name("gp"))) {
      gpterms[[length(gpterms) + 1L]] <- parse_gp_call(tm, env)
    } else if (is_field_term(tm)) {
      fieldterms[[length(fieldterms) + 1L]] <- parse_field_term(tm, env)
    } else if (is.call(tm) &&
               as.character(tm[[1]])[1] %in% autocor_structs &&
               !("|" %in% all.names(tm))) {
      # brms R-side autocorrelation: ar(), ma(), arma(), cosy(), unstr()
      acterms[[length(acterms) + 1L]] <- parse_autocor_call(tm, env)
    } else if (is.call(tm) &&
               as.character(tm[[1]])[1] %in% ac_entry_names() &&
               !("|" %in% all.names(tm))) {
      # a term of the residual-correlation registry: core's fcor(), or
      # one an extension registered, such as frmtmb.spatial's sar()
      acterms[[length(acterms) + 1L]] <- parse_autocor_seam_call(tm, env)
    } else if (is.call(tm) && identical(tm[[1]], as.name("cs")) &&
               !("|" %in% all.names(tm))) {
      # barless cs(x): category-specific ordinal effect (the bar form
      # cs(x | g) stays a compound-symmetry covariance structure)
      if (length(tm) != 2L) {
        frm_stop("cs() takes one variable: cs(x)", call. = FALSE)
      }
      csterms[[length(csterms) + 1L]] <- tm[[2]]
    } else {
      # brms autocorrelation terms frmtmb does not implement. Left here
      # they reach the frame as ordinary calls, whose matrix argument
      # lives in data2 and was reported as an unknown variable
      for (sp_nm in Filter(function(f) calls_function(tm, f),
                           names(brms_special_refusals))) {
        frm_stop(sp_nm, "() ", brms_special_refusals[[sp_nm]], ": ",
                 deparse1(tm), ". ", autocor_supported_sentence(),
                 call. = FALSE)
      }
      # a group-level mo() term, (mo(x) | g): the mo() calls on the
      # left of the bar become placeholder columns (mo_bar_rewrite())
      if (calls_function(tm, "mo") && "|" %in% all.names(tm) &&
            !calls_function(tm, "mi")) {
        mb <- mo_bar_rewrite(tm, mo_re_map)
        tm <- mb$term
        mo_re_map <- mb$map
      }
      for (sp_nm in c("mo", "mi")) {
        if (calls_function(tm, sp_nm)) {
          frm_stop(sp_nm, "() is only supported as a standalone additive ",
                   "term, an interaction (':'/'*')",
                   if (sp_nm == "mo") ", or on the left of a group-level bar",
                   ": ", deparse1(tm), call. = FALSE)
        }
      }
      # mm()/mmc() outside a bar term would reach model.matrix() and
      # die as "could not find function", which points nowhere near the
      # grammar mistake that caused it
      if (!("|" %in% all.names(tm))) {
        for (sp_nm in Filter(function(f) calls_function(tm, f),
                             c("mm", "mmc"))) {
          frm_stop(sp_nm, "() is part of a random-effect term, not a ",
                   "population-level predictor: ", deparse1(tm),
                   ". Multi-membership is written (1 | mm(g1, g2)), and ",
                   "mmc() supplies its member-specific slopes, ",
                   "(mmc(x1, x2) | mm(g1, g2))", call. = FALSE)
        }
      }
      rest[[length(rest) + 1L]] <- tm
    }
  }
  # splitForm silently strips ANY term whose expression mentions a
  # special name - even inside I() or nested calls - so exp(x) in a
  # fixed formula would vanish. Protect by renaming special-named CALLS
  # (never bar terms, which were routed to splitForm above) to
  # .frm_<name> for splitForm alone: unsub_specials() undoes it right
  # after, so nothing evaluates the alias and no environment binds it.
  track$protected <- FALSE
  sub_specials <- function(e) {
    if (is.call(e)) {
      hd <- e[[1]]
      if (is.name(hd) && as.character(hd) %in% cs_specials &&
          !("|" %in% all.names(e))) {
        fn <- tryCatch(eval(hd, env), error = function(err) NULL)
        if (is.function(fn)) {
          e[[1]] <- as.name(paste0(".frm_", as.character(hd)))
          track$protected <- TRUE
        }
      }
      if (length(e) > 1L) {
        for (i in seq_along(e)[-1]) {
          ei <- e[[i]]
          if (!(is.symbol(ei) && !nzchar(as.character(ei)))) {
            e[[i]] <- sub_specials(ei)
          }
        }
      }
    }
    e
  }
  rest <- lapply(rest, sub_specials)
  env_lp <- env

  if (length(rest)) {
    rhs_expr <- Reduce(function(a, b) call("+", a, b), rest)
  } else {
    rhs_expr <- 1
  }
  bare_form <- stats::as.formula(call("~", rhs_expr), env = env_lp)
  # newer structure names (hetar1, homcs, ...) are not in reformulas's
  # default specials list; pass the full set explicitly (propto so it
  # reaches the informative not-supported error below)
  sf <- reformulas::splitForm(bare_form, defaultTerm = "us",
                              specials = cs_specials)
  # The aliases are for splitForm alone. Left in place they reached
  # model.matrix(), whose column `.frm_exp(x)` became the coefficient
  # `.frm_expx` where brms has `expx`.
  if (track$protected) {
    sf$fixedFormula <- unsub_specials(sf$fixedFormula, cs_specials)
    sf$reTrmFormulas <- lapply(sf$reTrmFormulas, unsub_specials,
                               cs_specials)
    sf$reTrmAddArgs <- lapply(sf$reTrmAddArgs, unsub_specials, cs_specials)
  }
  bad <- setdiff(sf$reTrmClasses, supported_cs)
  if (length(bad)) {
    frm_stop("Covariance structure(s) not supported yet: ",
             paste(unique(bad), collapse = ", "),
             " (currently supported: ",
             paste(supported_cs, collapse = ", "), ")", call. = FALSE)
  }
  re <- Map(function(bar, cls, addargs) {
    written <- bar
    # the next written text queued for this bar, consumed in order
    written_text <- NULL
    key <- deparse1(bar)
    if (identical(cls, "diag") && length(track$dblbar_written[[key]])) {
      written_text <- track$dblbar_written[[key]][1L]
      track$dblbar_written[[key]] <- track$dblbar_written[[key]][-1L]
      if (is.na(written_text)) written_text <- NULL
    }
    # brms |ID| syntax: (x | p | g) parses as ((x | p) | g); the middle
    # element keys random-effect correlation across formulas
    id <- NULL
    id_label <- NULL
    id_group <- NULL
    cov_expr <- NULL
    if (cls %in% c("gp", "hsgp")) {
      frm_stop("gp() is not a bar term; write gp(x) or gp(x, k = 30)",
               call. = FALSE)
    }
    if (cls %in% field_specials()) {
      frm_stop(cls, "() is not a bar term; write ",
               cs_entry(cls)[["term"]][["usage"]],
               " as a predictor term, not on the left of ( | )", call. = FALSE)
    }
    rank <- NULL
    if (cls == "rr") {
      aa <- as.list(addargs)[-1]
      rank <- if (is.null(aa$d)) 2L else {
        eval_spec_arg(aa$d, "d", env, fn = "rr")
      }
    }
    if (cls == "equalto") {
      aa <- as.list(addargs)[-1]
      aa <- aa[!nzchar(names(aa) %||% rep("", length(aa)))]
      if (length(aa) != 1L) {
        frm_stop("equalto() needs the fixed covariance matrix: ",
                 "equalto(x + 0 | g, V)", call. = FALSE)
      }
      cov_expr <- aa[[1L]]
    }
    if (is.call(bar[[2]]) && identical(bar[[2]][[1]], as.name("|"))) {
      if (cls != "us") {
        frm_stop("|ID| correlation is only supported for default (us) ",
                 "random-effect terms", call. = FALSE)
      }
      id_label <- deparse1(bar[[2]][[3]])
      # the merge key carries the grouping expression as well, so two
      # terms only ever merge when they name the same factor (and, for
      # gr(), the same relationship matrix). check_id_covstructs()
      # refuses one label spread over several grouping expressions
      # rather than letting them drift into separate blocks.
      id_group <- bar[[3]]
      id <- paste0(id_label, "|", deparse1(id_group))
      bar <- call("|", bar[[2]][[2]], bar[[3]])
    }
    # brms (x | mm(g1, g2)): multi-membership. The grouping expression
    # stays on the bar (it is the term's label and the key prediction
    # rebuilds from); the frame reads `mm` to build the weighted Z.
    mm <- NULL
    if (is.call(bar[[3]]) && identical(bar[[3]][[1]], as.name("mm"))) {
      mm <- parse_mm_call(bar[[3]], env)
      if (!cls %in% c("us", "diag")) {
        frm_stop("mm() supports the default (us) and diag structures only; ",
                 cls, "(", deparse1(bar),
                 ") asks for a covariance over the pooled membership ",
                 "levels, which the weighted design does not define",
                 call. = FALSE)
      }
      if (!is.null(id)) {
        # the key follows brms's group, the members, so that terms that
        # differ in their weights meet in check_id_mm_weights()
        id_group <- as.name(mm_group_name(mm))
        id <- paste0(id_label, "|", mm_group_name(mm))
      }
      sp <- split_mmc_lhs(bar[[2]], length(mm$groups), mm$label)
      mm$lhs <- sp$lhs
      mm$mmc <- sp$mmc
    } else if (calls_function(bar[[2]], "mmc")) {
      frm_stop("mmc() supplies one covariate value per MEMBER, so it only ",
               "means something over a multi-membership grouping factor: ",
               deparse1(bar), " groups by ", deparse1(bar[[3]]),
               ". Write (mmc(x1, x2) | mm(g1, g2)), or use the plain ",
               "covariate for a single-membership slope", call. = FALSE)
    }
    # brms (x | gr(g, cov = A)): known covariance over the levels;
    # gr(g, prec = Q) takes a (sparse) precision matrix instead;
    # gr(g, dist = "student") swaps the latent density for a t
    dist_nu <- NULL
    within_struct <- NULL
    within_label <- NULL
    by_spec <- NULL
    if (!is.null(mm$cov_expr)) {
      if (!is.null(mm$by)) {
        frm_stop("mm(g1, g2, by = , cov = ) is not supported, as ",
                 "gr(g, by = , cov = ) is not: a known covariance across ",
                 "the levels with one sd per by-level is neither ",
                 "block-diagonal over the by-levels nor a Kronecker product",
                 call. = FALSE)
      }
      # a structure asked for within the levels, as under gr(g, cov = A)
      if (!identical(cls, "us")) {
        within_struct <- cls
        within_label <- written_text %||% deparse1(written)
      }
      cov_expr <- mm$cov_expr
      cls <- "gr_cov"
    }
    if (is.call(bar[[3]]) && identical(bar[[3]][[1]], as.name("gr"))) {
      ga <- as.list(bar[[3]])[-1]
      nms <- names(ga) %||% rep("", length(ga))
      gvar <- ga[nms == ""]
      # a Student-t latent leaves the DESIGN alone, because only the
      # density over the levels changes. So the dist branch neither
      # reads nor writes the bar. It swaps the covariance structure for
      # its t-tailed twin and hands the block a fixed nu.
      st <- parse_gr_dist(ga, gvar, cls, bar, id_label, env)
      if (!is.null(st)) {
        ga <- ga[!(nzchar(nms) & nms %in% c("dist", "dist_nu"))]
        nms <- names(ga) %||% rep("", length(ga))
        if (isTRUE(st$student)) {
          dist_nu <- st$dist_nu
          cls <- st$covstruct
        }
      }
      has_cov <- !is.null(ga$cov)
      has_prec <- !is.null(ga$prec)
      has_by <- "by" %in% nms
      if (length(gvar) != 1 || (has_cov + has_prec) > 1 ||
          !all(nms %in% c("", "cov", "prec", "by"))) {
        frm_stop("gr() supports (x | gr(g)), (x | gr(g, cov = A)), ",
                 "(1 | gr(g, prec = Q)), (x | gr(g, by = f)) and ",
                 "(x | gr(g, dist = \"student\"))", call. = FALSE)
      }
      # brms's bare gr(g) is the grouping factor g itself (its standata
      # is that of (1 | g)); a multi-membership group keeps its own
      # spelling, which the term above would no longer reach
      if (is.null(st) && !has_by && !has_cov && !has_prec &&
            calls_function(gvar[[1L]], "mm")) {
        frm_stop("gr(mm(...)) is not a spelling of a multi-membership term: ",
                 "write (x | mm(g1, g2)) without gr()", call. = FALSE)
      }
      if (has_by) {
        by_spec <- parse_gr_by(ga[["by"]], gvar[[1L]], cls, bar,
                               has_cov || has_prec)
      }
      if (has_cov || has_prec) {
        if (calls_function(gvar[[1L]], "mm")) {
          frm_stop("gr(mm(...), cov = ) / gr(mm(...), prec = ) is not ",
                   "a spelling of a known covariance over the membership ",
                   "levels: write (x | mm(g1, g2, cov = A)), as in brms",
                   call. = FALSE)
        }
        # a structure asked for within the levels (diag() from || or
        # cor = FALSE, homdiag(), ...) is what the known-covariance block
        # cannot carry with several columns; one column needs none, so
        # the frame checks once it knows their number
        if (!identical(cls, "us")) {
          within_struct <- cls
          # the term as written, rr(..., d = 1) arguments included
          extra <- as.list(addargs)[-1L]
          nm <- names(extra) %||% rep("", length(extra))
          args <- c(deparse1(written), if (length(extra)) {
            paste0(ifelse(nzchar(nm), paste0(nm, " = "), ""),
                   vapply(extra, deparse1, ""))
          })
          within_label <- written_text %||%
            paste0(cls, "(", paste(args, collapse = ", "), ")")
        }
        cov_expr <- ga$cov %||% ga$prec
        cls <- if (has_cov) "gr_cov" else "gr_prec"
      }
      bar <- call("|", bar[[2]], gvar[[1]])
    }
    # brms's group-level category-specific term, (cs(x) | g): the bar
    # keeps the design brms gives it, and `cs_lhs` what was written
    cs_lhs <- NULL
    if (calls_function(bar[[2L]], "cs") || calls_function(bar[[2L]], "cse")) {
      cs_lhs <- bar[[2L]]
      bar <- call("|", cs_bar_lhs(cs_lhs, written), bar[[3L]])
    }
    if (is.call(bar[[3]]) &&
        as.character(bar[[3]][[1]])[1] %in% field_specials()) {
      nm <- as.character(bar[[3]][[1]])[1]
      frm_stop(nm, "() is not a bar term; write ",
               cs_entry(nm)[["term"]][["usage"]],
               " as a predictor term, not as the grouping factor of ( | )",
               call. = FALSE)
    }
    list(bar = bar, group = bar[[3]], covstruct = cls, id = id,
         id_label = id_label, id_group = id_group,
         cov_expr = cov_expr, rank = rank, mm = mm,
         dist_nu = dist_nu, by = by_spec, written = written,
         cs_lhs = cs_lhs, within_struct = within_struct,
         within_label = within_label, written_text = written_text)
  }, sf$reTrmFormulas, sf$reTrmClasses, sf$reTrmAddArgs)
  names(re) <- vapply(re, function(z) deparse1(z$bar), "")
  re <- re_brms_order(re)

  fixed <- sf$fixedFormula
  environment(fixed) <- env_lp
  rsv <- rsv_intercept_fixed(fixed)
  rsv_lower <- isTRUE(rsv[["lower"]])
  if (!is.null(rsv[["fixed"]])) {
    fixed <- rsv$fixed
    # `rhs` is where a variable scan looks, and `Intercept` is not data
    reformulas::RHSForm(rhs_form) <- call(
      "+", 1, strip_rsv_intercept(reformulas::RHSForm(rhs_form)) %||% 1)
  }
  out <- list(fixed = fixed, re = re, smooth = smooth, mo = mo,
              miterms = miterms, meterms = meterms, csterms = csterms,
              gpterms = gpterms, fieldterms = fieldterms,
              acterms = acterms, rhs = rhs_form)
  if (length(mo_re_map)) out$mo_re <- mo_re_map
  if (length(id_no_cor)) out$id_no_cor <- id_no_cor
  if (!is.null(rsv[["fixed"]])) {
    out$center <- FALSE
    out$rsv_intercept <- rsv$pos
  }
  if (rsv_lower) out$rsv_lower <- TRUE
  out
}

#' Lift the response's residual-correlation term out of its linear
#' predictors.
#'
#' An R-side term changes the shape of the LIKELIHOOD, not of a linear
#' predictor, so it belongs to the response and not to a dpar. brms
#' takes the same view and refuses one written anywhere but `mu`
#' ("Explicit covariance terms can only be specified on 'mu'"), which
#' is also what rules it out of mixture models, where every location
#' parameter is `mu1`, `mu2`, ... rather than `mu`.
#'
#' @noRd
pull_autocor <- function(dpars, resp_name) {
  found <- list()
  for (nm in names(dpars)) {
    ats <- dpars[[nm]]$acterms %||% list()
    if (!length(ats)) next
    if (!identical(nm, "mu")) {
      frm_stop("Explicit covariance terms can only be specified on 'mu'. ",
               "brms refuses the same call: ", ats[[1L]]$label,
               " appears in the formula for '", nm, "'",
               if (grepl("^mu[0-9]", nm)) {
                 paste0(", a component of a mixture, or a category of a ",
                        "multi-category family, which has no single mu. An ",
                        "ar1()/toep() random effect over the time factor is ",
                        "the available alternative there")
               } else "", call. = FALSE)
    }
    found <- c(found, ats)
    dpars[[nm]]$acterms <- list()
  }
  if (length(found) > 1L) {
    frm_stop("Response '", resp_name, "' carries ", length(found),
             " residual correlation terms (",
             paste(vapply(found, `[[`, "", "label"), collapse = ", "),
             "); a response has one residual covariance, so keep one. ",
             "Structures can be nested through random effects instead, ",
             "e.g. ar(week, subj, cov = TRUE) + (1 | site)", call. = FALSE)
  }
  list(dpars = dpars, autocor = if (length(found)) found[[1L]])
}

#' Default (intercept-only) or constant dpar spec.
#'
#' @noRd
plain_dpar <- function(dp, fam, constant = NULL) {
  if (!is.null(constant)) {
    lv <- fam[["links"]][[dp]]$linkfun(constant)
    if (!is.finite(lv)) {
      frm_stop("Constant ", dp, " = ", constant, " is not in the range of ",
               "the ", fam[["links"]][[dp]]$name, " link", call. = FALSE)
    }
  }
  list(name = dp, link = fam[["links"]][[dp]], fixed = ~1, re = list(),
       rhs = ~1, smooth = list(), constant = constant)
}

#' One parsed dpar that is computed by a nonlinear body rather than by
#' a design matrix.
#'
#' The body's free names split three ways: those that name a nonlinear
#' parameter (`nl_pars`), those that name ANOTHER distributional
#' parameter of the same response (`nl_dpar_refs`, which read that
#' parameter's per-row VALUE, after its link inverse), and the rest
#' (`datavars`, asked of the combined model frame).
#'
#' brms has only the first and the third: a body naming `sigma` there is
#' asking for a data column, and errors when there is none. The dpar
#' reference is the one deliberate extension, because it is the only way
#' to write a variance function of the model's own mean -
#' `nlf(sigma ~ ls + th * log(abs(mu)))`, nlme's
#' `varPower(form = ~ fitted(.))`. It costs no brms compatibility: a
#' column of `data` still wins, so every body brms accepts means here
#' what it means there. `resolve_nl_dpar_refs()` decides that once the
#' data is known.
#'
#' @noRd
nl_dpar <- function(name, link, body, nlpars, dparnames, env) {
  # ps() terms are pulled out of the body BEFORE the variables are
  # collected, because the body the objective evaluates is the rewritten
  # one: each ps() call becomes a call to a per-term closure that the
  # objective puts in `ev`, and the closure's argument is the ps()
  # expression, so the variables it names are collected from the
  # rewritten body exactly as they were from the original.
  ps <- ps_extract(body, name)
  body <- ps$body
  vars <- nl_body_vars(body)
  pars <- intersect(vars, nlpars)
  list(name = name, link = link, nl_body = body,
       nl_pars = pars,
       nl_dpar_refs = setdiff(intersect(vars, dparnames), c(name, pars)),
       datavars = setdiff(vars, pars), nl_env = env,
       ps_terms = ps$terms,
       fixed = NULL, re = list(), rhs = NULL,
       smooth = list(), constant = NULL)
}

#' Free variable names in an expression, INCLUDING the arguments of a
#' call that sits in function position.
#'
#' `all.vars()` treats the whole function-position subtree of `f(x)(y)`
#' as the callee and drops it, arguments included:
#' `all.vars(quote(a * curry(tv)(zv)))` is `c("a", "zv")` and loses `tv`.
#' A nonlinear body's data variables were collected that way, so a
#' variable named only inside a curried call was never asked of `data`
#' and the body then failed on it at evaluation time with R's own
#' "object not found", which names neither the argument nor the fault.
#'
#' `::` and `:::` keep `all.vars()`'s convention exactly, which is that a
#' package name is not a variable. `$` and `@` keep theirs too, which is
#' the opposite one: `all.vars()` DOES collect the field name, so this
#' walker does as well rather than quietly narrowing what a body may
#' name. A `function` literal is handed back to `all.vars()` because its
#' formals are a pairlist, not a call.
#'
#' @noRd
nl_body_vars <- function(e) {
  if (!is.call(e)) return(all.vars(e))
  fn <- e[[1L]]
  if (is.name(fn)) {
    nm <- as.character(fn)
    if (nm %in% c("::", ":::")) return(character(0))
    if (nm == "function") return(all.vars(e))
  }
  v <- if (is.call(fn)) nl_body_vars(fn) else character(0)
  for (i in seq_along(e)[-1L]) {
    # An empty argument, as in `m[, 1]`, is the missing-argument symbol.
    # It can be EXTRACTED without complaint and cannot be passed on, and
    # the error fires at the callee rather than at the extraction, so
    # guarding the extraction alone is not enough: it has to be forced
    # here, inside the handler's reach.
    a <- tryCatch({
      ai <- e[[i]]
      force(ai)
      ai
    }, error = function(err) NULL)
    if (!is.null(a)) v <- c(v, nl_body_vars(a))
  }
  unique(v)
}

#' Put one response's dpars in dependency order.
#'
#' A nonlinear body reads the values of the parameters it names, so
#' those have to be computed first: the objective, `eval_dpars()` and
#' `predict()` all walk the linear predictors once, in this order, and
#' accumulate the values as they go. Among dpars that are ready at the
#' same time the DECLARED order is kept, so a model that was already
#' expressible with `nl = TRUE` keeps the coefficient ordering it had -
#' the names come out of the same walk.
#'
#' Cycles cannot be ordered and are refused by name; brms refuses them
#' too ("Cannot handle circular dependency structures").
#'
#' @noRd
order_dpars_by_dependency <- function(dpars, resp_name) {
  nms <- names(dpars)
  deps <- lapply(dpars, function(dp) {
    intersect(c(dp[["nl_pars"]], dp[["nl_dpar_refs"]]) %||% character(0),
              nms)
  })
  done <- character(0)
  left <- nms
  while (length(left)) {
    ready <- left[vapply(left, function(nm) all(deps[[nm]] %in% done),
                         TRUE)]
    if (!length(ready)) {
      frm_stop("The nonlinear formulas of response '", resp_name,
               "' depend on each other in a cycle, so no order computes ",
               "them: ", paste(left, collapse = ", "),
               ". A parameter's body cannot name a parameter whose own ",
               "body names it back (nor itself)", call. = FALSE)
    }
    done <- c(done, ready[1L])
    left <- setdiff(left, ready[1L])
  }
  dpars[done]
}

#' The nonlinear parameters a dpar's body reaches, directly or through
#' other nonlinear bodies.
#'
#' @noRd
nl_reachable_pars <- function(dpars, start) {
  seen <- character(0)
  front <- dpars[[start]][["nl_pars"]] %||% character(0)
  while (length(front)) {
    nm <- front[1L]
    front <- front[-1L]
    if (nm %in% seen) next
    seen <- c(seen, nm)
    front <- c(front, dpars[[nm]][["nl_pars"]] %||% character(0))
  }
  seen
}

#' Does `cs()` in a body mean a helper the user wrote?
#'
#' @noRd
nl_cs_is_helper <- function(env) {
  f <- get0("cs", envir = env %||% baseenv(), mode = "function")
  !is.null(f) && !identical(environmentName(environment(f)), "brms")
}

#' A right-hand side's top-level residual correlation terms and the rest.
#'
#' @noRd
rhs_split_ac <- function(rhs) {
  found <- new.env(parent = emptyenv())
  found$terms <- list()
  walk <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("+")) && length(e) == 3L) {
      l <- walk(e[[2L]])
      r <- walk(e[[3L]])
      if (is.null(r)) return(l)
      if (is.null(l)) return(r)
      return(call("+", l, r))
    }
    if (is.call(e) && as.character(e[[1L]])[1L] %in% autocor_term_names() &&
          !("|" %in% all.names(e))) {
      found$terms[[length(found$terms) + 1L]] <- e
      return(NULL)
    }
    e
  }
  rest <- walk(rhs)
  list(ac = found$terms, rest = rest)
}

#' One bf() -> one response entry of the spec.
#'
#' Takes one `frmtmb_formula` (a formula plus its family, dpar formulas,
#' nonlinear bodies and fixed dpar values) and returns the response
#' entry the frame builds from: `resp_name`, `resp_expr`, `family`, the
#' addition terms `aterms`, one parsed linear predictor per `dpars`
#' entry, the primary (location) dpar names, the nonlinear parameter
#' names, and the shared `formula_env`. It runs `parse_linpred()` once
#' per dpar and gives every dpar without a formula an intercept or a
#' constant. It checks the formula, never the data.
#'
#' Nonlinearity is a property of ONE dpar, not of the whole formula.
#' `nlf(sigma ~ ...)` gives sigma a body; `nl = TRUE` is the same thing
#' said about mu, with the response formula's right-hand side as the
#' body. Both land in `nl_bodies` here and take the same path from this
#' point on, which is why a nonlinear sigma needs nothing downstream
#' that a nonlinear mu did not already need.
#'
#' @noRd
parse_one_response <- function(bform) {
  fam <- bform$family
  if (is.null(fam)) {
    # Not reachable through frm(), get_prior() or frm_simulate(): all
    # three normalize with as_bform(), which defaults an unnamed family
    # to gaussian. It guards direct internal use of parse_spec().
    frm_stop("No family specified. Pass one as the `family` argument of ",
             "frm(), or attach it with `bf(...) + gaussian()`",
             call. = FALSE)
  }
  f <- bform$formula
  if (length(f) != 3L) {
    frm_stop("The model formula needs a response (left-hand side)",
             call. = FALSE)
  }
  env <- environment(f) %||% globalenv()
  # the response's formula_env, where the combined model frame
  # evaluates. It held the parser's .frm_<name> aliases until those were
  # undone after splitForm(); it is kept as a child of `env`, so a fit
  # carries the same environment as before
  shared_env <- new.env(parent = env)
  ri <- parse_response(f)
  # a term that is an option of the family (brms's bhaz() of cox())
  # changes the family itself, so it runs before anything reads it
  fam <- apply_aterm_options(fam, ri$options, env)
  ri <- rewrite_cbind_response(ri, fam)

  primaries <- fam[["primary_dpars"]] %||% "mu"
  pforms <- bform$pforms
  pfix <- bform$pfix
  # a mixture's reference component is the one whose theta has no
  # formula, as in brms, so the family's theta dpars follow the formula
  fam <- mixture_theta_reference(fam, names(pforms))
  held <- mixture_fixed_weights(fam, pfix, names(pforms))
  fam <- held[["fam"]]
  pfix <- held[["pfix"]]
  nlforms <- bform$nlforms %||% list()
  nl_bodies <- lapply(nlforms, reformulas::RHSForm)
  nl_envs <- lapply(nlforms, function(nf) environment(nf) %||% env)

  # The response formula's right-hand side is mu's body when `nl = TRUE`
  # says so, and also when an nlf() has declared a parameter that the
  # right-hand side goes on to use. brms requires the flag in that
  # second case; accepting the flagless spelling costs nothing (only a
  # formula carrying an nlf() can reach it) and is how the composed
  # brms idiom `bf(y ~ a) + nlf(a ~ ...)` is written in the wild.
  main_rhs <- reformulas::RHSForm(f)
  nlf_pars <- setdiff(names(nlforms), fam[["dpars"]])
  mu_by_flag <- isTRUE(bform$nl) ||
    (length(nlf_pars) && !primaries[1L] %in% names(nl_bodies) &&
       length(intersect(nl_body_vars(main_rhs), nlf_pars)) > 0L)
  ac_rhs <- NULL
  if (primaries[1L] %in% names(nl_bodies)) {
    # bf(y ~ 1, autocor = ~ ar()) + nlf(mu ~ ...) and the same with
    # + acformula(): the term joined the right-hand side before any nlf()
    # arrived, and it belongs to the residual and not to the body
    sp <- rhs_split_ac(main_rhs)
    if (length(sp$ac) && identical(deparse1(sp$rest), "1")) {
      ac_rhs <- sp$ac
      main_rhs <- sp$rest
    }
    # An explicit nlf() for the location parameter WINS over the
    # response formula's right-hand side, so that side would be
    # silently discarded (brms discards it). Say so instead. `nl = TRUE`
    # alongside such an nlf() is then redundant, not contradictory.
    if (!identical(deparse1(main_rhs), "1")) {
      frm_stop("nlf(", primaries[1L], " ~ ...) gives '", primaries[1L],
               "' a nonlinear body of its own, which would leave the ",
               "right-hand side of the bf() it is added to ('",
               deparse1(main_rhs), "') with nothing to do. Write ",
               "bf(", deparse1(ri$resp), " ~ 1) and let nlf() define ",
               primaries[1L], ", or move those terms into the nlf() body",
               call. = FALSE)
    }
  } else if (mu_by_flag) {
    # brms writes the one body into every location predictor of a
    # categorical, multinomial or simplex family and of a mixture, and
    # they all read one set of nonlinear parameters (its Stan program
    # computes mub[n] and muc[n] from the same nlp_b0). Any other family
    # with several locations has no such reference.
    if (!identical(primaries, "mu") && is.null(mu_stack_dpars(fam))) {
      frm_stop("nl = TRUE requires a family with a single 'mu' location ",
               "parameter", call. = FALSE)
    }
    for (p in setdiff(primaries, names(nl_bodies))) {
      nl_bodies[[p]] <- main_rhs
      nl_envs[[p]] <- env
    }
  }

  nl_dpars <- names(nl_bodies)
  # A nonlinear parameter is any parameter with a formula (linear or
  # nonlinear) that is not one of the family's own dpars - but only in a
  # model that has a nonlinear body for it to feed. With no body at all
  # there is nothing a name outside the family's dpars could mean, and
  # `sigma ~ z` on a family without sigma has to stay the plain "dpar
  # not available" it has always been.
  nlpars <- if (length(nl_dpars)) {
    setdiff(c(names(pforms), nl_dpars), fam[["dpars"]])
  } else {
    character(0)
  }

  if (length(nl_dpars)) {
    for (b in nl_bodies) {
      # me() in a body would be evaluated as a call to a function that
      # does not exist; its place is a nonlinear parameter's formula
      if (calls_function(b, "me")) {
        frm_stop("me() is not supported in a nonlinear formula body: ",
                 deparse1(b), ". Give the noise-free variable its own ",
                 "nonlinear parameter and put me() in that parameter's ",
                 "linear formula, e.g. bf(y ~ a * exp(b), a ~ 0 + ",
                 "me(x, sx), b ~ 1, nl = TRUE)", call. = FALSE)
      }
      # A nonlinear body is arbitrary R code, so an ar() written there
      # is EVALUATED, not parsed, and fails deep inside the objective
      # with a message about the body. Say what is wrong instead.
      ac_in_body <- called_functions(b, autocor_term_names())
      if (length(ac_in_body)) {
        frm_stop("Residual correlation terms are not supported in a ",
                 "nonlinear (nl = TRUE) formula body; '", ac_in_body[1L],
                 "()' appears in the body, where it would be evaluated as ",
                 "ordinary R code rather than read as a term. Give it to ",
                 "bf() as brms does: bf(..., nl = TRUE, autocor = ~ ",
                 ac_in_body[1L], "(...))", call. = FALSE)
      }
      # brms writes cs() into the Stan program as a call to a function
      # that does not exist, so its compile refuses this; say why here. A
      # helper of that name in the formula's environment is the user's,
      # as a Stan name's is (nl_stan_for()), and brms's own cs() on the
      # search path is the same missing call
      if (calls_function(b, "cs") && !nl_cs_is_helper(env)) {
        frm_stop("cs() is not supported in a nonlinear formula body: ",
                 deparse1(b), ". brms 2.24.0 cannot compile it either. ",
                 "Category specific effects are only supported for the ",
                 "main parameter 'mu' of a linear formula", call. = FALSE)
      }
    }
    # A parameter cannot carry a design matrix AND a nonlinear body:
    # one of the two is then discarded. The case that matters is a
    # nonlinear parameter named after one of the family's own dpars,
    # because the `nlpars` line above subtracts those out, so
    # `mu ~ 1 + (1 | id)` is read as a formula for the family's mu while
    # `nl = TRUE` gives mu the model body as well. The body's own
    # reference to `mu` then falls through to `datavars` and the model
    # frame is asked for a column of that name, which surfaced as R's
    # "object 'mu' not found" - naming neither the parameter nor the
    # collision. brms 2.23.0 is worse on the same formula: it discards
    # the body and generates an intercept-only model with no warning.
    both <- intersect(names(pforms), nl_dpars)
    if (length(both)) {
      bad <- both[1L]
      if (bad %in% fam[["dpars"]]) {
        frm_stop("'", bad, "' is a distributional parameter of family '",
                 fam[["family"]], "', so it cannot also be a nonlinear ",
                 "parameter: '", bad, " ~ ...' gives the family's own '",
                 bad, "' a linear predictor, while the nonlinear body needs ",
                 "'", bad, "' to be a parameter it can refer to. Rename the ",
                 "nonlinear parameter. This family reserves: ",
                 paste(fam[["dpars"]], collapse = ", "), call. = FALSE)
      }
      # UNREACHABLE while plus_bf() (R/bf.R) stands: a name needs a
      # formula AND a body to get here, and plus_bf() lets a later
      # lf() or nlf() replace the earlier definition
      # (bform_replace_pars()), so one name never keeps both, while a
      # duplicate inside one bf(), or of a parameter a body defines,
      # replaces the earlier one (bf_dots()). So the
      # only member `both` can hold is the location dpar injected above,
      # which the first branch takes. Measured on all four routes. Kept
      # as a guard rather than deleted, because the branch above would
      # otherwise tell a non-dpar name it is a distributional parameter
      # if that upstream refusal ever moves.
      frm_stop("Nonlinear parameter '", bad, "' has both a formula ('", bad,
               " ~ ...') and a body ('nlf(", bad, " ~ ...)'). A parameter is ",
               "one or the other: a body computes it from other parameters, ",
               "a formula estimates coefficients of its own. Drop whichever ",
               "is not meant", call. = FALSE)
    }
    if (!length(nlpars)) {
      frm_stop("A nonlinear formula needs at least one nonlinear-parameter ",
               "formula whose name appears in the model formula. No name in ",
               "the body of ", paste0("'", nl_dpars, "'", collapse = ", "),
               " has one, so every name there is read as a data column and ",
               "nothing is left to estimate; declare the parameters with ",
               "bf(..., a ~ 1, nl = TRUE), lf(a ~ 1) or nlf()", call. = FALSE)
    }
    used <- unique(unlist(lapply(nl_bodies, function(b) {
      intersect(nl_body_vars(b), nlpars)
    })))
    miss <- setdiff(nlpars, used %||% character(0))
    if (length(miss)) {
      frm_stop("Nonlinear parameter(s) not used in the model formula or in ",
               "any nlf() body: ", paste(miss, collapse = ", "),
               call. = FALSE)
    }
  }

  if (!is.null(ri$aterms[["se"]]) && !isTRUE(ri$aterms[["se_sigma"]])) {
    # se() without sigma = TRUE says the residual scale is KNOWN, so
    # whatever dpar it replaces has to stop being free. Which dpar that
    # is comes from the family: `se_dpar` where it declared one, the
    # convention's `sigma` where it has one, and NA where it declared
    # that the known standard error IS its whole scale.
    #
    # A FORMULA is not a way to stop being free, and this is where a
    # dpar formula used to slip through: `sigma ~ 1` estimates an
    # intercept the density never reads, which is the same flat
    # direction and NaN standard error the bare case is refused for.
    # Only a CONSTANT pins a dpar. The guard therefore counts
    # `names(pfix)` alone as spoken for, and reads every route a
    # formula arrives by: bf(), lf(), nlf(), and the family's own
    # default_forms, which are merged further down this function.
    modeled <- unique(c(names(pforms), nl_dpars))
    modeled <- c(modeled,
                 setdiff(intersect(names(fam[["default_forms"]] %||%
                                           list()), fam[["dpars"]]),
                         c(modeled, names(pfix))))
    repl <- family_se_dpar(fam)
    if (!is.null(repl) && !is.na(repl)) {
      if (repl %in% modeled && family_declares_aterm(fam, "se")) {
        frm_stop("se() without sigma = TRUE replaces the residual scale, ",
                 "which for '", fam[["family"]], "' is `", repl,
                 "`, so the core maps that dpar out and the density never ",
                 "reads it. The formula `", repl, " ~ ...` estimates it ",
                 "instead, which leaves a flat direction and a NaN ",
                 "standard error. Three ways out: drop the formula and ",
                 "let the core map `", repl, "` out; pin it with a ",
                 "constant (", deparse1(ri$resp), " | se(...) ~ ..., ",
                 repl, " = 1); or write se(x, sigma = TRUE) if it stays ",
                 "estimated alongside the known standard deviation",
                 call. = FALSE,
                 package = frm_family_package(fam))
      }
      if (!repl %in% c(modeled, names(pfix))) {
        # the residual SD is the known se alone, so the dpar it
        # replaces is mapped out (its value is unused by the lpdf)
        pfix[[repl]] <- 1
      }
    } else if (is.null(repl) && family_declares_aterm(fam, "se")) {
      # A family that declares se(), calls its scale something other
      # than `sigma`, and does not say which dpar the known standard
      # error replaces: the core has no way to tell a second SCALE,
      # which would be left free and unread, from a genuine SHAPE such
      # as a skew or a tail index, which must stay free. Measured on
      # the scale case before this guard: dpars c("mu", "tau"), tau
      # frozen at its start value and all three standard errors NaN.
      # `se_dpar` is how the family answers, either way.
      #
      # A family with no dpar beyond its primaries has nothing to map
      # out and is not refused. A family carrying `sigma` is trusted
      # about its other dpars (student's `nu` is estimated alongside a
      # known se, and always was).
      loose <- setdiff(fam[["dpars"]], c(primaries, names(pfix)))
      if (length(loose)) {
        frm_stop("se() without sigma = TRUE replaces the residual scale, ",
                 "and the core maps out the dpar named `sigma` to do it. ",
                 "'", fam[["family"]], "' declares that it reads se() but ",
                 "has no `sigma`, so the core cannot tell whether ",
                 paste0("`", loose, "`", collapse = ", "),
                 if (length(loose) > 1L) " are" else " is",
                 " a second SCALE, which se() would leave free and unread ",
                 "(a flat direction and a NaN standard error), or a SHAPE ",
                 "the density reads alongside the known standard error. ",
                 "Four ways out: say which dpar the ",
                 "known standard error replaces, with frmtmb_family(",
                 "se_dpar = \"", loose[[1L]], "\"), or with se_dpar = NA ",
                 "if it replaces none because ",
                 paste0("`", loose, "`", collapse = ", "),
                 if (length(loose) > 1L) " are shapes" else " is a shape",
                 " the density reads; name the scale ",
                 "`sigma` so the core maps it out; pin it in the formula (",
                 deparse1(ri$resp), " | se(...) ~ ..., ", loose[[1L]],
                 " = 1); or write se(x, sigma = TRUE) if it stays ",
                 "estimated alongside the known standard deviation",
                 call. = FALSE,
                 package = frm_family_package(fam))
      }
    }
  }
  extra <- c(names(pforms), names(pfix), nl_dpars)
  # With several location predictors the main formula is only their
  # default, and brms lets any of them take its own, the first included:
  # bf(Y ~ x, mub ~ z) on a dirichlet() response whose first predicted
  # category is b. One location dpar IS the main formula.
  allowed <- c(if (length(primaries) > 1L) fam[["dpars"]] else {
    setdiff(fam[["dpars"]], primaries[1L])
  }, nlpars, intersect(nl_dpars, primaries))
  unknown <- setdiff(extra, allowed)
  if (length(unknown)) {
    frm_stop("dpar(s) not available for family '", fam[["family"]], "': ",
             paste(unknown, collapse = ", "),
             " (available: ", paste(allowed, collapse = ", "), ")",
             call. = FALSE,
             package = frm_family_package(fam))
  }
  # A location of such a family is always built from a formula, the main
  # one or its own, so a constant written for it was silently replaced by
  # an estimate: brms 2.23.0 does the same with bf(y ~ x, mu1 = 0) on a
  # mixture. A value the user wrote is refused rather than ignored.
  # Equating one (mu2 = "mu1") is refused further on in brms's words.
  if (length(primaries) > 1L) {
    held <- Filter(function(dp) !is.character(pfix[[dp]]),
                   intersect(names(pfix), primaries))
    if (length(held)) {
      frm_stop("A location parameter of family '", fam[["family"]],
               "' cannot be held at a value: ",
               paste0(held, " = ", vapply(held, function(dp) {
                 format(pfix[[dp]])
               }, ""), collapse = ", "),
               ". Each location of this family is built from the main ",
               "formula or from a formula of its own, so the value would ",
               "be ignored. Write a formula for it instead, as ", held[[1L]],
               " ~ 1, which estimates it. To hold it at a known value, ",
               "write an offset-only formula, as ", held[[1L]],
               " ~ 0 + offset(o) with o a data column holding the value",
               call. = FALSE, package = frm_family_package(fam))
    }
  }

  # mu keeps a design of its own unless a body took its place
  main_lp <- if (!primaries[1L] %in% nl_dpars) {
    parse_linpred(reformulas::RHSForm(f, as.form = TRUE), env)
  }
  if (!is.null(main_lp[["rsv_intercept"]]) &&
        isTRUE(fam[["drop_intercept"]])) {
    frm_stop("0 + Intercept removes the intercept of an ordinal model, ",
             "whose thresholds take its place; brms refuses it too. Drop ",
             "both terms: ", deparse1(ri$resp), " ~ x keeps the thresholds ",
             "as the intercept", call. = FALSE)
  }
  # brms's bf(center = FALSE) is the location formula's alone; a
  # parameter formula takes its own from lf(center = FALSE)
  if (!is.null(main_lp) && isFALSE(bform[["center"]])) {
    main_lp[["center"]] <- FALSE
  }
  # and so is bf(cmc = FALSE); lf(cmc = FALSE) sets a parameter's own
  if (!is.null(main_lp) && isFALSE(bform[["cmc"]])) {
    main_lp[["cmc"]] <- FALSE
  }

  # A family may ship a DEFAULT formula for some of its own dpars, which
  # stands in wherever the user wrote neither a formula nor a fixed
  # value: hmm(trans = ~x) gives every transition cell the same
  # predictor without making the user spell out K * (K - 1) of them. It
  # is a default, so an explicit `tr12 ~ z` or `tr12 = 0` still wins.
  for (dp in names(fam[["default_forms"]] %||% list())) {
    if (dp %in% fam[["dpars"]] && !dp %in% extra) {
      pforms[[dp]] <- fam[["default_forms"]][[dp]]
    }
  }

  # A family may also fix one of its own dpars at a value IT knows and
  # the user is never asked for: whittle(tapers = k) is the Gamma
  # likelihood with the shape held at the number of periodograms that
  # were averaged, which is data preparation rather than something to
  # estimate. It takes the same constant route (and so the same `map`)
  # as `bf(y ~ x, shape = k)`, and an explicit value there still wins.
  for (dp in names(fam[["fixed_dpars"]] %||% list())) {
    if (dp %in% fam[["dpars"]] && !dp %in% extra) {
      pfix[[dp]] <- fam[["fixed_dpars"]][[dp]]
    }
  }

  lin_dpar <- function(nm, link) {
    pf <- pforms[[nm]]
    lp <- parse_linpred(reformulas::RHSForm(pf, as.form = TRUE),
                        environment(pf) %||% env)
    if (isFALSE(attr(pf, "center", exact = TRUE))) lp[["center"]] <- FALSE
    if (isFALSE(attr(pf, "cmc", exact = TRUE))) lp[["cmc"]] <- FALSE
    c(list(name = nm, link = link, constant = NULL), lp)
  }

  # bf(sigma1 = "sigma2"): what brms can refuse only once the family is
  # known, with brms's messages (brms:::stan_predictor.brmsframe() and
  # brms:::brmsformula())
  for (dp in names(pfix)) {
    to <- pfix[[dp]]
    if (!is.character(to)) next
    if (!dp %in% fam[["dpars"]]) {
      frm_stop("Invalid fixed parameters: '", dp, "' is not a ",
               "distributional parameter of family '", fam[["family"]],
               "', so it cannot be equated to '", to, "'", call. = FALSE)
    }
    if (!to %in% fam[["dpars"]]) {
      frm_stop("Parameter '", to, "' cannot be found. Family '",
               fam[["family"]], "' has: ",
               paste(fam[["dpars"]], collapse = ", "), call. = FALSE)
    }
    if (to %in% c(names(pforms), nl_dpars)) {
      frm_stop("Cannot use predicted parameters on the right-hand side of ",
               "an equation. '", to, "' has a formula, the family's own ",
               "default formula included", call. = FALSE)
    }
  }

  dpars <- list()
  # nonlinear parameters lead, as they have since nl = TRUE shipped:
  # their coefficients are the first block of `beta`
  for (np in nlpars) {
    dpars[[np]] <- if (np %in% nl_dpars) {
      nl_dpar(np, get_link("identity"), nl_bodies[[np]], nlpars,
              fam[["dpars"]], nl_envs[[np]])
    } else {
      lin_dpar(np, get_link("identity"))
    }
  }
  for (dp in fam[["dpars"]]) {
    dpars[[dp]] <- if (dp %in% nl_dpars) {
      nl_dpar(dp, fam[["links"]][[dp]], nl_bodies[[dp]], nlpars, fam[["dpars"]],
              nl_envs[[dp]])
    } else if (dp %in% names(pforms)) {
      lin_dpar(dp, fam[["links"]][[dp]])
    } else if (dp %in% primaries) {
      c(list(name = dp, link = fam[["links"]][[dp]], constant = NULL), main_lp)
    } else if (is.character(pfix[[dp]])) {
      # an equated dpar reads its target's coefficients (the frame gives
      # it the target's index) through the target's link, so its value
      # is the target's exactly and it owns no parameter
      eq <- plain_dpar(dp, fam)
      eq[["link"]] <- fam[["links"]][[pfix[[dp]]]]
      eq[["equate"]] <- pfix[[dp]]
      eq
    } else {
      plain_dpar(dp, fam, pfix[[dp]])
    }
  }
  dpars <- order_dpars_by_dependency(dpars, deparse1(ri$resp))

  # bf(..., nl = TRUE, autocor = ~ term): the location has a body and no
  # formula to read the term from, and brms's residual density takes the
  # body's value as its mean all the same
  if (!is.null(bform[["autocor"]]) || length(ac_rhs)) {
    ac_tms <- if (!is.null(bform[["autocor"]])) {
      ac_formula_terms(bform[["autocor"]])
    }
    dpars[[primaries[1L]]][["acterms"]] <- lapply(
      c(ac_tms, ac_rhs), function(tm) {
        if (as.character(tm[[1L]])[1L] %in% autocor_structs) {
          parse_autocor_call(tm, env)
        } else {
          parse_autocor_seam_call(tm, env)
        }
      })
  }

  # A mixture family has no 'mu': its location dpars are mu1, mu2, ...,
  # and main_lp is copied into each. pull_autocor() therefore refuses a
  # residual correlation term on a mixture, which is what brms does and
  # for the same reason - a mixture likelihood has no single residual.
  pa <- pull_autocor(dpars, deparse1(ri$resp))

  # REML integrates the fixed effects of the location predictors. A
  # location dpar with a body has no coefficients of its own, so the
  # parameters it is built from take its place - the nonlinear
  # parameters it reaches, directly or through further bodies.
  primary_dpars <- unique(unlist(lapply(primaries, function(p) {
    if (p %in% nl_dpars) nlpars[nlpars %in% nl_reachable_pars(dpars, p)]
    else p
  })))

  list(
    resp_name = deparse1(ri$resp),
    resp_expr = ri$resp,
    family = fam,
    aterms = ri$aterms,
    dpars = pa$dpars,
    autocor = pa$autocor,
    primary_dpars = primary_dpars %||% primaries,
    nlpars = nlpars,
    nl_dpars = nl_dpars,
    cbind_resp = isTRUE(ri$cbind_resp),
    formula_env = shared_env
  )
}

#' frmtmb_formula / frmtmb_mvformula -> frmtmb_spec.
#'
#' The entry point of the parsing stage. It calls `parse_one_response()`
#' for each response of a univariate or multivariate formula and returns
#' a `frmtmb_spec`: the named `responses` list plus the `rescor` flag.
#' The spec is pure formula information, so `frm()` can inspect it
#' before any data arrives; `assemble_frame(spec, data)` is the next
#' step and produces the design matrices.
#'
#' Spec-level consistency of the |ID| keys.
#'
#' Two rules, both properties of the whole spec rather than of one
#' linear predictor, which is why they live here and not in
#' `parse_linpred()`.
#'
#' 1. One `|ID|` label, one grouping specification. The merge key is the
#'    label PLUS the deparsed grouping expression, so terms that write
#'    the same label over different grouping expressions land in
#'    different keys and quietly fail to correlate at all - the user
#'    asked for a link and got none. Refusing is the only honest answer:
#'    `(1 | q | g1)` with `(1 | q | g2)`, or `(1 | q | gr(g, cov = A))`
#'    with `(1 | q | gr(g, cov = B))`, name one link over two different
#'    structures.
#'
#' 2. One `|ID|` key, one covariance structure. The guard inside
#'    `parse_linpred()` runs before the `gr()` rewrite turns `cls` from
#'    `"us"` into `"gr_cov"`/`"gr_prec"`, so those two are the only
#'    structures that reach a shared key. Since v0.32 a shared key whose
#'    terms are ALL `gr(cov = )` (or all `gr(prec = )`) over the same
#'    grouping factor and the same matrix is supported: the merged block
#'    is built as one `gr_cov`/`gr_prec` block of the total merged
#'    dimension, so its covariance is `A (x) Sigma` with `Sigma` the
#'    unstructured covariance across the merged coefficients - the same
#'    joint density as the long-format spelling. Rule 1 already forces
#'    the grouping expressions to agree; this rule catches the residue
#'    (a key whose terms disagree on the structure itself), and frame
#'    assembly re-checks that the two `cov =` expressions RESOLVE to the
#'    same matrix, which formula environments can make them not do.
#'
#' A key used by a single term is a no-op either way: it takes the
#' length-1 branch of the phase-2 loop and keeps its own structure.
#'
#' @noRd
check_id_covstructs <- function(spec) {
  check_id_cor_flags(spec)
  ids <- character(0)
  id_labels <- character(0)
  groups <- character(0)
  cls <- character(0)
  labs <- character(0)
  for (resp in spec$responses) {
    for (dp in resp$dpars) {
      for (z in dp[["re"]] %||% list()) {
        if (is.null(z$id)) next
        ids <- c(ids, z$id)
        id_labels <- c(id_labels, z$id_label)
        groups <- c(groups, deparse1(z$id_group))
        cls <- c(cls, z$covstruct)
        labs <- c(labs, paste0(resp$resp_name, " ", dp[["name"]], ": (",
                               deparse1(z$bar), ") [", z$covstruct, "]"))
      }
    }
  }
  if (!length(ids)) return(invisible(NULL))
  for (lb in unique(id_labels)) {
    at <- which(id_labels == lb)
    gs <- unique(groups[at])
    if (length(gs) > 1L) {
      frm_stop("The |", lb, "| key is used over more than one grouping ",
               "specification (", paste(gs, collapse = ", "), "): ",
               paste(labs[at], collapse = "; "),
               ". Terms keyed by the same |ID| merge into one covariance ",
               "block, which needs a single grouping factor and, for ",
               "gr(cov = ) / gr(prec = ), a single relationship matrix. ",
               "Use one spelling for all of them, or give the terms ",
               "different |ID| labels. Both spellings of a multi-trait ",
               "model over ONE relationship matrix are supported and give ",
               "the same fit:\n",
               "  mvbf(bf(y1 ~ (1 | q | gr(id, cov = A))), ",
               "bf(y2 ~ (1 | q | gr(id, cov = A))))\n",
               "  bf(value ~ 0 + trait + (0 + trait | gr(id, cov = A)), ",
               "sigma ~ 0 + trait)", call. = FALSE)
    }
  }
  shared <- ids %in% ids[duplicated(ids)]
  for (k in unique(ids[shared])) {
    at <- which(ids == k)
    cs <- unique(cls[at])
    if (length(cs) == 1L) next
    frm_stop("Terms sharing the |ID| key '", k, "' mix covariance ",
             "structures (", paste(cs, collapse = ", "), "): ",
             paste(labs[at], collapse = "; "),
             ". A merged block has one structure. Either give them all the ",
             "same structure, or split the |ID| label. A key whose terms ",
             "are all gr(cov = ) (or all gr(prec = )) over the same factor ",
             "and the same matrix is supported and fits the same model as ",
             "the long-format spelling, ",
             "bf(value ~ 0 + trait + (0 + trait | gr(id, cov = A)), ",
             "sigma ~ 0 + trait).", call. = FALSE)
  }
  invisible(NULL)
}

#' Terms under one `|ID|` key with conflicting `cor`: brms reads the first
#' term's flag for all of them, so the two orders are two models and
#' neither is what was written. Refused in both. A key whose terms all say
#' `cor = FALSE` correlates nothing and is dropped (`bar_read_cor()`).
#'
#' @noRd
check_id_cor_flags <- function(spec) {
  off <- list()
  on <- list()
  for (resp in spec$responses) {
    for (dp in resp$dpars) {
      off <- c(off, dp[["id_no_cor"]])
      for (z in dp[["re"]] %||% list()) {
        if (is.null(z$id)) next
        on[[length(on) + 1L]] <- list(label = z$id_label,
                                      group = deparse1(z$id_group),
                                      text = deparse1(z$bar))
      }
    }
  }
  for (o in off) {
    same <- Filter(function(k) identical(k$label, o$label), c(on, off))
    if (isTRUE(o$by_id) && !all(vapply(same, function(k) {
      identical(k$group, o$group)
    }, NA))) {
      frm_stop("Can only combine group-level terms of the same grouping ",
               "factors: the key '", o$label, "' of ", o$text, " is also ",
               "used over another group. Write one group under a key, or ",
               "give the terms different keys", call. = FALSE)
    }
    hit <- Filter(function(k) {
      identical(k$label, o$label) && identical(k$group, o$group)
    }, on)
    if (!length(hit)) next
    frm_stop("Terms under the |", o$label, "| key ask for different ",
             "correlation: ", o$text, " says cor = FALSE and (", hit[[1L]]$text,
             ") does not. brms reads the first term's flag for all of them, ",
             "so swapping the two terms changes the model, and frmtmb will ",
             "not pick one silently. Write the flag on every term, or give ",
             "the terms different keys", call. = FALSE)
  }
  invisible(NULL)
}

#' A multivariate Student-t residual has ONE shape parameter.
#'
#' brms writes `multi_student_t(nu, Mu, Sigma)` with a single `nu`
#' across the responses and refuses any formula or constant for it
#' ("Cannot predict or fix 'nu' in this model"). The shared `nu` is
#' kept as the first response's dpar, flagged `shared`, so it is
#' estimated, named, and given a prior exactly once; the other
#' responses carry no `nu` of their own, and every path that needs
#' their value reads the shared one (`rescor_shared_nu()`).
#'
#' @noRd
rescor_share_nu <- function(resps, forms) {
  for (i in seq_along(resps)) {
    f <- forms[[i]]
    if ("nu" %in% c(names(f$pforms), names(f$pfix), names(f$nlforms))) {
      frm_stop("Cannot predict or fix 'nu' in this model (response '",
               names(resps)[i], "'). With rescor = TRUE the responses ",
               "share one multivariate Student-t, which has a single nu ",
               "across all of them; brms refuses the same formula. Drop ",
               "the nu formula, or fit rescor = FALSE to give each ",
               "response its own nu", call. = FALSE)
    }
  }
  resps[[1L]]$dpars[["nu"]]$shared <- TRUE
  for (i in seq_along(resps)[-1L]) resps[[i]]$dpars[["nu"]] <- NULL
  resps
}

#' The model's set_mecor() setting: one value for the whole model,
#' because the latent values of the me() terms are shared by every
#' response that uses them. A multivariate formula takes its own
#' setting, else the one its responses agree on.
#'
#' @noRd
spec_mecor <- function(bform) {
  if (!is.null(bform[["mecor"]])) return(isTRUE(bform[["mecor"]]))
  if (!inherits(bform, "frmtmb_mvformula")) return(TRUE)
  v <- unique(unlist(lapply(bform$forms, `[[`, "mecor")))
  if (length(v) > 1L) {
    frm_stop("set_mecor() is TRUE on one response and FALSE on another. ",
             "The latent values of me() terms are shared by the whole ",
             "model, so set it once: mvbf(...) + set_mecor(FALSE)",
             call. = FALSE)
  }
  if (length(v)) isTRUE(v) else TRUE
}

#' @noRd
parse_spec <- function(bform) {
  if (inherits(bform, "frmtmb_mvformula")) {
    resps <- lapply(bform$forms, parse_one_response)
    names(resps) <- vapply(resps, `[[`, "", "resp_name")
    if (anyDuplicated(names(resps))) {
      frm_stop("Duplicated response in mvbf(): ",
               names(resps)[duplicated(names(resps))][1], call. = FALSE)
    }
    rescor <- isTRUE(bform$rescor)
    rescor_nu <- NULL
    if (rescor) {
      fams <- vapply(resps, function(r) r$family[["family"]], "")
      if (!all(fams == "gaussian") && !all(fams == "student")) {
        frm_stop("rescor = TRUE requires all responses to be gaussian, ",
                 "or all to be student (got: ",
                 paste(unique(fams), collapse = ", "), "). The joint ",
                 "density is a multivariate normal or a multivariate t; ",
                 "a mix of the two has neither, and brms refuses it too",
                 call. = FALSE)
      }
      if (all(fams == "student")) {
        resps <- rescor_share_nu(resps, bform$forms)
        rescor_nu <- names(resps)[1L]
      }
    }
    out <- structure(
      list(responses = resps, rescor = rescor, rescor_nu = rescor_nu,
           mecor = spec_mecor(bform)),
      class = "frmtmb_spec"
    )
    check_id_covstructs(out)
    check_gr_by_groups(out)
    return(out)
  }
  stopifnot(inherits(bform, "frmtmb_formula"))
  resp <- parse_one_response(bform)
  out <- structure(
    list(responses = stats::setNames(list(resp), resp$resp_name),
         rescor = FALSE, mecor = spec_mecor(bform)),
    class = "frmtmb_spec"
  )
  check_id_covstructs(out)
  check_gr_by_groups(out)
  out
}

#' @export
print.frmtmb_spec <- function(x, ...) {
  frm_check_dots(...)
  cat("<frmtmb spec>\n")
  for (r in x$responses) {
    cat("Response: ", r$resp_name, "  [", r$family[["family"]], "]\n", sep = "")
    if (!is.null(r$autocor)) {
      cat("  residual correlation: ", r$autocor$label, "\n", sep = "")
    }
    if (length(r$aterms)) {
      cat("  aterms: ",
          paste0(names(r$aterms), "(", vapply(r$aterms, deparse1, ""), ")",
                 collapse = ", "), "\n", sep = "")
    }
    for (dp in r$dpars) {
      if (!is.null(dp[["constant"]])) {
        cat("  ", dp[["name"]], " = ", dp[["constant"]], " (fixed)\n", sep = "")
        next
      }
      if (!is.null(dp[["equate"]])) {
        cat("  ", dp[["name"]], " = ", dp[["equate"]], " (equated)\n", sep = "")
        next
      }
      cat("  ", dp[["name"]], " (", dp[["link"]]$name, "): ",
          deparse1(dp[["fixed"]]), sep = "")
      if (length(dp[["smooth"]])) {
        cat(" + smooths: ",
            paste(vapply(dp[["smooth"]], function(s) s$label %||%
                           paste0("s(", paste(s$term, collapse = ","), ")"),
                         ""), collapse = ", "), sep = "")
      }
      if (length(dp[["re"]])) {
        cat(" + RE: ",
            paste0(vapply(dp[["re"]], function(z) deparse1(z$bar), ""),
                   " [", vapply(dp[["re"]], `[[`, "", "covstruct"),
                   ifelse(vapply(dp[["re"]], function(z) is.null(z$id), TRUE),
                          "", ", ID"), "]",
                   collapse = ", "), sep = "")
      }
      cat("\n")
    }
  }
  if (x$rescor) cat("Residual correlation: yes\n")
  invisible(x)
}
