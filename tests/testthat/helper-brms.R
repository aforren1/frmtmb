# Helpers for the brms cross-validation suite (test-brms-agreement.R).
#
# Two tiers. Tier 1 goes through brms's data-generating functions
# (make_standata, brmsterms, get_prior), which never touch Stan, so it
# runs whenever brms is installed and NOT_CRAN is set. Tier 2 fits Stan
# models and is opt-in only.

# Structural tier: brms must be installed, but nothing compiles.
skip_unless_brms <- function() {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("brms")
}

# Numeric tier: Stan compilation, minutes per model. This calls
# skip_unless_brms(), which calls skip_on_cran(), so outside R CMD check
# BOTH variables are needed to opt in:
#   Sys.setenv(FRMTMB_BRMS_FIT_TESTS = "true", NOT_CRAN = "true")
skip_unless_brms_fit <- function() {
  skip_unless_brms()
  testthat::skip_if_not_installed("rstan")
  if (!identical(Sys.getenv("FRMTMB_BRMS_FIT_TESTS"), "true")) {
    testthat::skip("set FRMTMB_BRMS_FIT_TESTS=true to run brms fit tests")
  }
}

# brms chatters about mixture ordering and dpar defaults; the design
# objects are what the tests read.
brms_standata <- function(...) {
  suppressMessages(brms::make_standata(...))
}

# brms reads a me() term by evaluating the call from inside an lapply(),
# where only the search path can supply the function, so brms's me() is
# put there for the length of one call and nothing else of brms is
# attached to mask frmtmb.
with_brms_me <- function(f) {
  attach(list(me = brms::me), name = "frmtmb_test_brms_me",
         warn.conflicts = FALSE)
  on.exit(detach("frmtmb_test_brms_me"))
  f()
}

# Design matrices are compared by VALUE: brms names the intercept
# "Intercept" (no parentheses) so that it survives Stan's identifier
# rules, and drops matrix dimnames in places.
expect_design_equal <- function(x, y, tol = 1e-10) {
  x <- unname(as.matrix(x))
  y <- unname(as.matrix(y))
  testthat::expect_identical(dim(x), dim(y))
  testthat::expect_lt(max(abs(x - y)), tol)
}

# Column-space equality, for bases that span the same model but use a
# different parameterization (mgcv's diagonal.penalty reparameterization).
col_span_proj <- function(M) {
  M <- as.matrix(M)
  q <- qr(M)
  Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  Q %*% t(Q)
}

expect_span_equal <- function(x, y, tol = 1e-8) {
  testthat::expect_lt(max(abs(col_span_proj(x) - col_span_proj(y))), tol)
}

# ---------------------------------------------------------------------
# Log-density identity harness (test-brms-likelihood.R).
#
# The claim is that frmtmb's objective is the same function of the
# parameters as the Stan program brms generates with flat priors, so the
# two are compared at a point rather than through their optimizers. See
# dev/brms-likelihood-tests.md.
# ---------------------------------------------------------------------

# Compiling one brms program costs about a minute and the program is a
# function of the formula and the family only, never of the data, so the
# cache is content addressed on the Stan code. The rstan version joins
# the key because a DSO built by one rstan is not loadable by another.
brms_stan_cache_dir <- function() {
  dir <- Sys.getenv("FRMTMB_STAN_CACHE", "")
  if (!nzchar(dir)) {
    dir <- testthat::test_path("..", "..", "dev", "stan-cache")
  }
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  normalizePath(dir, winslash = "/", mustWork = TRUE)
}

# md5 over a file rather than a string keeps this on base R: the test
# suite must not gain a dependency to hash one character vector.
brms_stan_cache_key <- function(code) {
  f <- tempfile(fileext = ".stan")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(code, paste0("// rstan ", packageVersion("rstan"))), f)
  unname(tools::md5sum(f))
}

# Programs already in hand in THIS session, keyed by cache key.
#
# This is not an optimization, it is a correctness fix. A stanfit model
# object that was compiled in this session and is then re-read from its
# own RDS comes back with a DSO that will not initialize:
#   Failed to initialize module pointer:
#   Error in FUN(X[[i]], ...): NULL value passed for DllInfo
# So the first brms_stan_model() call for a program works and every
# later call in the same session fails. Reading from an RDS written by
# an EARLIER session is fine, which is why a fully warm run never saw
# it and a run from an empty cache errored on the two programs this
# file uses twice.
.brms_stan_models <- new.env(parent = emptyenv())

# stan_model(save_dso = TRUE) is the default and is what makes the saved
# object usable from a later session, so the on-disk cache is a plain
# RDS. The session cache above sits in front of it so that a program is
# read from disk at most once per process.
brms_stan_model <- function(code) {
  key <- brms_stan_cache_key(code)
  hit <- .brms_stan_models[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  path <- file.path(brms_stan_cache_dir(), paste0(key, ".rds"))
  if (file.exists(path)) {
    mod <- try(readRDS(path), silent = TRUE)
    if (!inherits(mod, "try-error")) {
      .brms_stan_models[[key]] <- mod
      return(mod)
    }
  }
  mod <- rstan::stan_model(model_code = code, save_dso = TRUE)
  stan_cache_write(mod, path)
  .brms_stan_models[[key]] <- mod
  mod
}

# Empty strings are brms's spelling for an improper flat prior, so this
# strips every default and leaves the log posterior equal to the log
# likelihood up to constants brms cannot be told to drop.
brms_flat_prior <- function(bform, data, family, ...) {
  p <- brms::get_prior(bform, data = data, family = family, ...)
  p$prior <- ""
  p
}

# The names declared in the Stan parameters block, in declaration order.
# The translator walks these so that an untranslated parameter is named
# in the failure instead of surfacing as an rstan error about lengths.
brms_stan_par_names <- function(code) {
  lines <- strsplit(code, "\n", fixed = TRUE)[[1]]
  lines <- sub("//.*$", "", lines)
  start <- grep("^parameters\\s*\\{", lines)
  if (!length(start)) {
    return(character())
  }
  depth <- 0L
  out <- character()
  for (i in seq(start[[1]], length(lines))) {
    ln <- lines[[i]]
    depth <- depth + lengths(regmatches(ln, gregexpr("\\{", ln))) -
      lengths(regmatches(ln, gregexpr("\\}", ln)))
    m <- regmatches(ln, regexpr("([A-Za-z_][A-Za-z0-9_]*)\\s*;\\s*$", ln))
    if (length(m)) {
      out <- c(out, trimws(sub(";.*$", "", m)))
    }
    if (i > start[[1]] && depth <= 0L) {
      break
    }
  }
  out
}

# brms strips the parentheses from the intercept so that the name is a
# legal Stan identifier; frmtmb keeps model.matrix's spelling.
brms_coef_to_frm <- function(x) {
  ifelse(x == "Intercept", "(Intercept)", x)
}

# Population-level effects for one linear predictor. The suffix is the
# dpar or nlpar brms appended to the parameter name; a bare "b" is mu.
# frmtmb's estimates of brms's design columns `cn`, by name. brms's
# rename() spells a transformed column `polyz21` where frmtmb keeps
# `poly(z, 2)1`, so a name that does not match as it stands is matched
# in brms's spelling.
brms_fe_cols <- function(fe, cn) {
  idx <- match(brms_coef_to_frm(cn), names(fe))
  miss <- is.na(idx)
  if (any(miss)) idx[miss] <- match(cn[miss], brms_rename(names(fe)))
  unname(fe[idx])
}

brms_dpar_of <- function(sfx) if (is.na(sfx) || !nzchar(sfx)) "mu" else sfx

brms_X_of <- function(sdat, sfx) {
  nm <- if (identical(sfx, "mu")) "X" else paste0("X_", sfx)
  if (is.null(sdat[[nm]])) {
    stop("no brms design matrix ", nm, " for linear predictor ", sfx)
  }
  sdat[[nm]]
}

# The columns of X that brms's `b` covers. Kc counts them, so comparing
# it with ncol(X) decides whether an intercept column was dropped: an
# ordinal model has no intercept column at all and Kc == K, every other
# model has one and Kc == K - 1.
brms_Xc_cols <- function(sdat, sfx) {
  x <- brms_X_of(sdat, sfx)
  kc <- sdat[[if (identical(sfx, "mu")) "Kc" else paste0("Kc_", sfx)]]
  cn <- colnames(x)
  if (!is.null(kc) && length(cn) == kc + 1L) {
    cn <- cn[-1]
  }
  cn
}

# frmtmb's coefficient vector for one linear predictor, indexed by
# brms's column names so that the order is brms's, not frmtmb's. The
# suffix arrives in brms's spelling and goes through brms_lp_parts(),
# which is the identity for a univariate fit and turns "sigma_y1" into
# frmtmb's "y1_sigma" for a multivariate one.
brms_fe_of <- function(fit, sfx) {
  fe <- fixef_by_dpar(fit)
  key <- brms_lp_parts(fit, sfx)$frm
  if (is.null(fe[[key]])) {
    stop("frmtmb fit has no linear predictor named ", key)
  }
  fe[[key]]
}

# The mo() terms of one linear predictor, in the order the frame built
# them, which is brms's special-term order. brms numbers its simplexes
# 1..Imo over THESE, so the position here is the only safe key:
# frmtmb's zeta<j> counts on from the family's own extra parameters, so
# an ordinal or cox fit's first simplex is zeta2 and the number in the
# name is not the number in brms's.
brms_mo_terms_of <- function(fit, sfx) {
  lps <- fit$frame[["linpreds"]]
  hit <- Filter(function(lp) identical(lp[["dpar"]], sfx), lps)
  if (length(hit) != 1L) {
    stop("expected exactly one linear predictor for dpar ", sfx,
         " in the fit, found ", length(hit))
  }
  mo <- hit[[1L]][["mo"]]
  if (is.null(mo)) list() else mo
}

# brms's own group-level table, from a brmsfit skeleton. brm(empty =
# TRUE) builds every design object and stops before Stan, so it costs
# about a third of a second and is the only public source of two things
# standata does not carry: the coefficient order inside a group and the
# level labels J_<id> indexes.
#
# The first attempt read the order off get_prior()'s "sd" rows instead.
# Those rows are sorted alphabetically, so (Days | Subject) came back as
# Days then Intercept while Stan wants Intercept then Days. Check B
# caught it: the value was wrong by 1149 nats and the gradient on the z
# block was 295 where it should have been zero.
brms_ranef_table <- function(bform, data, family, prior, ...) {
  suppressMessages(brms::brm(bform, data = data, family = family,
                             prior = prior, empty = TRUE, ...))$ranef
}

# One group-level block, keyed by the id that names it in standata
# (J_<id>, sd_<id>, z_<id>, L_<id>).
brms_group_info <- function(rtab, id) {
  rows <- rtab[rtab$id == id, , drop = FALSE]
  if (!nrow(rows)) {
    stop("brms has no group-level block with id ", id)
  }
  rows <- rows[order(rows$cn), , drop = FALSE]
  group <- rows$group[[1]]
  resps <- as.character(rows$resp)
  resps[is.na(resps)] <- ""
  list(id = id, group = group, coefs = rows$coef, dpars = rows$dpar,
       nlpars = rows$nlpar, resps = resps,
       labels = as.character(attr(rtab, "levels")[[group]]))
}

# Every frmtmb ranef column that belongs to grouping factor `gvar`, as
# one levels-by-coefficients matrix. Separate blocks on the same factor
# ((1 | g) + (0 + x | g)) are distinct brms IDs but arrive here as
# distinct frmtmb blocks too, so they are pooled and then selected.
brms_ranef_block <- function(fit, gvar) {
  re <- ranef(fit)
  keep <- vapply(names(re), function(nm) {
    identical(brms_block_group(nm), gvar)
  }, logical(1))
  if (!any(keep)) {
    stop("frmtmb fit has no random effect on grouping factor ", gvar)
  }
  blocks <- lapply(re[keep], re_est)
  out <- do.call(cbind, blocks)
  colnames(out) <- unlist(lapply(blocks, colnames))
  out
}

# The Estimate slice (or another statistic) of one ranef() or coef()
# array, as a levels-by-coefficients matrix. brms's shape keeps the
# statistics in the second dimension, and most checks read the modes.
re_est <- function(A, stat = "Estimate") {
  matrix(A[, stat, , drop = FALSE], dim(A)[1L], dim(A)[3L],
         dimnames = list(dimnames(A)[[1L]], dimnames(A)[[3L]]))
}

# The grouping factor named by a frmtmb ranef or VarCorr block label.
# A plain block is "Days | Subject"; a block merged across dpars with
# |ID| is "1 | g + sigma: 1 | g [ID]", so the trailing marker comes off
# before the last bar-separated segment is read.
brms_block_group <- function(nm) {
  nm <- sub("[[][^]]*[]][[:space:]]*$", "", nm)
  parts <- strsplit(nm, "|", fixed = TRUE)[[1]]
  g <- trimws(parts[[length(parts)]])
  # brms's group for mm(g1, g2): its members
  if (startsWith(g, "mm(")) {
    args <- trimws(strsplit(sub("^mm[(](.*)[)]$", "\\1", g), ",",
                            fixed = TRUE)[[1]])
    g <- paste0("mm", paste(args[!grepl("=", args, fixed = TRUE)],
                            collapse = ""))
  }
  g
}

# frmtmb's ordinal thresholds on the scale brms declares them.
#
# The storage convention is not the same for all four ordinal families,
# and the family object does not carry the flag: R/families.R passes
# ordered = TRUE for cumulative, which stores (tau_1, log increments),
# and ordered = FALSE for sratio, cratio and acat, which store the
# thresholds themselves, as brms declares them. Reading the family name here
# duplicates that one fact deliberately. If frmtmb ever changes a
# convention, checks A and B fail loudly, which is the point.
#
# Getting this wrong is not a crash. cratio came back 0.83 nats out
# with a gradient of 9, and acat 9.6 nats out, because the ordered
# transform was applied to thresholds that were already thresholds.
brms_ord_thresholds <- function(fit) {
  fam <- family(fit)
  # a structure other than flexible holds fewer parameters than
  # thresholds, and only the family knows the map; flexible keeps the
  # hand-written storage fact above, so that a change there still fails
  if (!identical(fam[["threshold"]] %||% "flexible", "flexible") ||
        isTRUE(fam[["thres"]][["grouped"]])) {
    return(ord_threshold_values(fam, fit$estimates[["tau_raw"]]))
  }
  ord_tau_from_raw(fit$estimates[["tau_raw"]],
                   ordered = fam[["family"]] %in%
                     c("cumulative", "hurdle_cumulative"))
}

# The thresholds of one threshold vector: the k-th level of thres(gr = ),
# or the only vector.
brms_ord_group_thresholds <- function(fit, k = 1L) {
  tau <- brms_ord_thresholds(fit)
  nth <- family(fit)[["thres"]][["nthres"]] %||% length(tau)
  end <- cumsum(nth)
  tau[(end[k] - nth[k] + 1L):end[k]]
}

# brms centers the ordinal design unless the thresholds are grouped or
# sum to zero, and says which by declaring Kc; the shift that centering
# puts between brms's Intercept and the reported threshold is zero
# otherwise.
brms_ord_shift <- function(fit, sdat) {
  if (is.null(sdat[["Kc"]])) return(0)
  x <- brms_X_of(sdat, "mu")
  fe <- brms_fe_of(fit, "mu")
  cn <- brms_Xc_cols(sdat, "mu")
  sum(colMeans(x)[cn] * unname(fe[brms_coef_to_frm(cn)]))
}

# frmtmb's column name for one brms group-level coefficient. An
# unmerged block names its columns exactly as model.matrix does; a
# block merged across dpars or responses prefixes them, as in
# "y.sigma:(Intercept)", because the same coefficient name then appears
# once per linear predictor.
brms_frm_coef <- function(cols, coef, dpar, resp = "", nlpar = "") {
  # ranef() names its columns as brms does since the shapes lane:
  # <resp>_<dpar or nlpar>_<coef>, the mu dpar and an empty response
  # left out, which is brms's own column name for this coefficient
  if (is.na(nlpar)) nlpar <- ""
  pre <- if (nzchar(nlpar)) nlpar else if (nzchar(dpar) && dpar != "mu") dpar
  bname <- paste(c(if (nzchar(resp)) resp, pre, coef), collapse = "_")
  if (bname %in% cols) {
    return(bname)
  }
  want <- brms_coef_to_frm(coef)
  suffix <- paste0(if (nzchar(dpar)) dpar else "mu", ":", want)
  if (nzchar(resp)) {
    # a multivariate block repeats the coefficient name once per
    # RESPONSE as well as once per dpar, so the bare suffix match below
    # is ambiguous and the response has to qualify it
    hit <- cols[cols == paste0(resp, ".", suffix)]
    if (length(hit) == 1L) {
      return(hit)
    }
  }
  if (want %in% cols) {
    return(want)
  }
  hit <- cols[cols == suffix | endsWith(cols, paste0(".", suffix))]
  if (length(hit) != 1L) {
    stop("frmtmb has no unique group-level column for ", coef,
         " under linear predictor ",
         if (nzchar(resp)) paste0(resp, "_", if (nzchar(dpar)) dpar else "mu")
         else if (nzchar(dpar)) dpar else "mu")
  }
  hit
}

# The plan's z rule. brms builds r = (diag(sd) L z)^T per group, so the
# inverse is z = solve(diag(sd) %*% L, t(r)), with r in brms's level
# order. The Jacobian of that map is returned with it because check C
# needs it and it is a property of the map, not of the check.
brms_group_pars <- function(fit, sdat, rtab, i) {
  info <- brms_group_info(rtab, i)
  n_lev <- sdat[[paste0("N_", i)]]
  m <- sdat[[paste0("M_", i)]]
  if (length(info$coefs) != m) {
    stop("group ", i, " declares ", m, " coefficients in standata but ",
         length(info$coefs), " in the brms ranef table")
  }
  if (length(info$labels) != n_lev) {
    stop("group ", i, " declares ", n_lev, " levels in standata but ",
         length(info$labels), " in the brms ranef table")
  }
  blocks <- unclass(varcorr_matrices(fit))
  keep <- vapply(names(blocks), function(nm) {
    identical(brms_block_group(nm), info$group)
  }, logical(1))
  if (!any(keep)) {
    stop("frmtmb VarCorr has no block on grouping factor ", info$group)
  }
  sigma <- as.matrix(Reduce(brms_blockdiag, brms_block_qualify(blocks[keep])))
  want <- mapply(brms_frm_coef, coef = info$coefs, dpar = info$dpars,
                 resp = info$resps, nlpar = info$nlpars,
                 MoreArgs = list(cols = colnames(sigma)),
                 USE.NAMES = FALSE)
  sigma <- sigma[want, want, drop = FALSE]
  sd <- sqrt(diag(sigma))
  corr <- sigma / tcrossprod(sd)
  lmat <- t(chol(corr))
  lmat[upper.tri(lmat)] <- 0
  r <- brms_ranef_block(fit, info$group)
  rwant <- mapply(brms_frm_coef, coef = info$coefs, dpar = info$dpars,
                  resp = info$resps, nlpar = info$nlpars,
                  MoreArgs = list(cols = colnames(r)), USE.NAMES = FALSE)
  r <- r[info$labels, rwant, drop = FALSE]
  z <- solve(diag(sd, nrow = length(sd)) %*% lmat, t(r))
  list(sd = sd, L = lmat, z = z, n_lev = n_lev,
       logJ = n_lev * (sum(log(sd)) + sum(log(diag(lmat)))))
}

# Uncorrelated per-category blocks ((1 | g) under multinomial()) are
# separate VarCorr blocks, "muy2: 1 | g" and "muy3: 1 | g", whose columns
# are each a bare "(Intercept)". Pooled, the name matched the first
# block for every category, so every category's z was read with the
# first one's sd, and check C missed by 8.04 log units (backlog,
# nb2dm). A column name that the pooled blocks repeat takes its block's
# dpar, as brms_frm_coef() reads "<dpar>:<coef>"; a unique one is left
# as it is.
brms_block_qualify <- function(blocks) {
  cols <- unlist(lapply(blocks, colnames))
  dup <- unique(cols[duplicated(cols)])
  if (!length(dup)) return(blocks)
  for (k in seq_along(blocks)) {
    dp <- sub("^([^:|]+):.*$", "\\1", names(blocks)[[k]])
    if (identical(dp, names(blocks)[[k]])) next
    nm <- colnames(blocks[[k]])
    hit <- nm %in% dup
    nm[hit] <- paste0(trimws(dp), ":", nm[hit])
    dimnames(blocks[[k]]) <- list(nm, nm)
  }
  blocks
}

# Reduce() over one block must not drop it to a bare matrix operation.
brms_blockdiag <- function(a, b) {
  a <- as.matrix(a)
  b <- as.matrix(b)
  out <- matrix(0, nrow(a) + nrow(b), ncol(a) + ncol(b))
  dimnames(out) <- list(c(rownames(a), rownames(b)),
                        c(colnames(a), colnames(b)))
  out[seq_len(nrow(a)), seq_len(ncol(a))] <- a
  out[nrow(a) + seq_len(nrow(b)), ncol(a) + seq_len(ncol(b))] <- b
  out
}

# The translator. Returns the constrained parameter list that
# rstan::unconstrain_pars() accepts, built from frmtmb's estimates alone.
#
# It is driven by the Stan parameters block rather than by frmtmb's
# parameter vector, so a shape brms declares and this has no rule for is
# an error naming the parameter, never a silently omitted term.
#
# Deviation from the plan's signature: the Stan code and brms's ranef
# table join `fit` and `sdat` as arguments. The declared parameter set is
# only in the code, and standata carries neither the level labels nor the
# coefficient order inside a group.
stan_pars_from_fit <- function(fit, sdat, code, rtab = NULL) {
  need <- brms_stan_par_names(code)
  links <- family(fit)$links
  out <- list()
  jac <- 0
  mi_ld <- 0
  mi_gone <- list()
  for (nm in need) {
    if (grepl("^b(_(.+))?$", nm)) {
      sfx <- brms_dpar_of(sub("^b_?", "", nm))
      fe <- brms_fe_of(fit, sfx)
      cn <- brms_Xc_cols(sdat, sfx)
      out[[nm]] <- array(brms_fe_cols(fe, cn), length(cn))
    } else if (grepl("^(first_)?Intercept_[0-9]+$", nm) ||
                 grepl("^first_Intercept$", nm)) {
      # an ordinal threshold vector of one level of thres(gr = ), whole
      # (Intercept_<k>) or as its first threshold under equidistant
      # thresholds (first_Intercept, first_Intercept_<k>)
      k <- if (grepl("_[0-9]+$", nm)) as.integer(sub("^.*_", "", nm)) else 1L
      tg <- brms_ord_group_thresholds(fit, k) - brms_ord_shift(fit, sdat)
      out[[nm]] <- if (startsWith(nm, "first_")) tg[1L] else as.numeric(tg)
    } else if (grepl("^delta(_[0-9]+)?$", nm)) {
      k <- if (grepl("_[0-9]+$", nm)) as.integer(sub("^.*_", "", nm)) else 1L
      tg <- brms_ord_group_thresholds(fit, k)
      out[[nm]] <- tg[2L] - tg[1L]
    } else if (grepl("^Intercept(_(.+))?$", nm)) {
      sfx <- brms_dpar_of(sub("^Intercept_?", "", nm))
      if (identical(sfx, "mu") && !is.null(sdat[["nthres"]])) {
        # ordinal: Intercept is the threshold vector, X carries no
        # intercept column, and the centering enters with the opposite
        # sign because the thresholds are compared to mu, not added to
        # it. brms's generated quantity is
        #   b_Intercept = Intercept + dot_product(means_X, b)
        out[[nm]] <- as.numeric(
          brms_ord_thresholds(fit) - brms_ord_shift(fit, sdat))
      } else {
        # brms centers X inside the Stan program, so its Intercept is
        # the intercept of the centered fit, not the one frmtmb reports:
        #   b_Intercept = Intercept - dot_product(means_X, b)
        x <- brms_X_of(sdat, sfx)
        fe <- brms_fe_of(fit, sfx)
        cn <- brms_Xc_cols(sdat, sfx)
        shift <- sum(colMeans(x)[cn] * brms_fe_cols(fe, cn))
        out[[nm]] <- as.numeric(fe[["(Intercept)"]] + shift)
      }
    } else if (grepl("^bsp(_(.+))?$", nm)) {
      sfx <- brms_dpar_of(sub("^bsp_?", "", nm))
      fe <- brms_fe_of(fit, sfx)
      known <- brms_coef_to_frm(colnames(brms_X_of(sdat, sfx)))
      sp <- fe[setdiff(names(fe), known)]
      out[[nm]] <- array(unname(sp), length(sp))
    } else if (identical(nm, "ordered_Intercept")) {
      # brms identifies a mixture by ordering the component intercepts:
      # ordered_Intercept[k] IS Intercept_mu<k>, declared ordered so
      # that label switching cannot happen. The entries are the centered
      # intercepts, exactly as for any other dpar.
      ks <- grep("^mu[0-9]+$", names(links), value = TRUE)
      ks <- ks[order(as.integer(sub("^mu", "", ks)))]
      out[[nm]] <- vapply(ks, function(k) {
        fe <- brms_fe_of(fit, k)
        x <- if (is.null(sdat[[paste0("X_", k)]])) NULL else {
          brms_X_of(sdat, k)
        }
        shift <- if (is.null(x)) 0 else {
          cn <- brms_Xc_cols(sdat, k)
          sum(colMeans(x)[cn] * unname(fe[brms_coef_to_frm(cn)]))
        }
        as.numeric(fe[["(Intercept)"]] + shift)
      }, numeric(1), USE.NAMES = FALSE)
      if (is.unsorted(out[[nm]])) {
        stop("frmtmb's mixture components are not in brms's increasing ",
             "intercept order, so the component labels differ")
      }
    } else if (grepl("^bcs(_(.+))?$", nm)) {
      # brms declares bcs as matrix[Kcs, nthres]: one row per
      # category-specific covariate, one column per threshold. frmtmb
      # stores it as one bcs<j> vector of length nthres per covariate.
      kcs <- sdat[["Kcs"]]
      nth <- sdat[["nthres"]]
      keys <- grep("^bcs[0-9]+$", names(fit$estimates), value = TRUE)
      keys <- keys[order(as.integer(sub("^bcs", "", keys)))]
      v <- unlist(lapply(keys, function(k) fit$estimates[[k]]))
      if (length(v) != kcs * nth) {
        stop("brms wants ", kcs * nth, " category-specific coefficients ",
             "but frmtmb holds ", length(v))
      }
      out[[nm]] <- matrix(v, nrow = kcs, ncol = nth, byrow = TRUE)
    } else if (grepl("^simo_", nm)) {
      # brms spells a simplex outside mu as simo_<dpar>_<j>. Reading
      # only the trailing integer would alias it onto mu's sequence and
      # hand over mu's simplex silently, at mu's length; refuse it by
      # name instead. No row here fits mo() outside mu, and matching
      # brms's per-dpar numbering is a separate decision.
      if (!grepl("^simo_[0-9]+$", nm)) {
        stop("Stan parameter ", nm, " is a monotonic simplex outside ",
             "mu, which has no translation rule")
      }
      # brms numbers 1..Imo over mu's special terms. frmtmb's zeta<j>
      # continues the family's extra parameters, so an ordinal or cox
      # fit puts its first simplex in zeta2 and the index is NOT the
      # zeta number. Map by POSITION in the frame's mo list, which the
      # frame built in brms's own special-term order.
      j <- as.integer(sub("^simo_", "", nm))
      mo <- brms_mo_terms_of(fit, "mu")
      if (j > length(mo)) {
        stop("brms declares ", nm, " but frmtmb's mu has ",
             length(mo), " monotonic term(s)")
      }
      # the simplex through the package's own map (mo_simplex())
      out[[nm]] <- frmtmb:::mo_simplex(fit$estimates[[mo[[j]][["zeta"]]]])
    } else if (grepl("^(sd|z|L)_\\d+$", nm)) {
      i <- as.integer(sub("^[a-zA-Z]+_", "", nm))
      if (is.null(rtab)) {
        stop("Stan parameter ", nm, " needs the brms ranef table")
      }
      gp <- brms_group_pars(fit, sdat, rtab, i)
      if (startsWith(nm, "sd")) {
        out[[nm]] <- array(gp$sd, length(gp$sd))
        jac <- jac + gp$logJ
      } else if (startsWith(nm, "z")) {
        out[[nm]] <- gp$z
      } else {
        out[[nm]] <- gp$L
      }
    } else if (grepl("^(Ymi|Yl)(_|$)", nm)) {
      # mi(): brms declares Ymi_<resp> for the missing entries of a plain
      # mi() response and Yl_<resp> for EVERY entry of a measurement-error
      # one (Ymi and Yl on a model with one response), and merges each
      # with the observed data inside the program. frmtmb keeps both
      # kinds in one `miss` vector, per response in formula order, and
      # fit$frame$mi_map is the row-to-slot map. The map to brms is the
      # family's chart (mi_chart_inv()): brms's density has no Jacobian
      # under adjust_transform = FALSE, and frmtmb's objective carries the
      # chart's, which comes off through the log-Jacobian here.
      uni <- !grepl("_", nm, fixed = TRUE)
      resp <- if (uni) {
        names(fit$frame[["mi_map"]])[1L]
      } else {
        sub("^(Ymi|Yl)_", "", nm)
      }
      mm <- fit$frame[["mi_map"]][[resp]]
      if (is.null(mm)) {
        stop("brms declares ", nm, " but the frmtmb fit has no mi() ",
             "block for response ", resp)
      }
      sfx <- if (uni) "" else paste0("_", resp)
      want <- if (startsWith(nm, "Ymi")) {
        as.integer(sdat[[paste0("Jmi", sfx)]])
      } else {
        seq_len(sdat[[paste0("N", sfx)]])
      }
      # brms's program on the observed rows has no latent value at all
      # (brms_mi_observed()); on every row, a value no density reads has
      # left the fit, and it takes the frame's placeholder, a value in the
      # support, for a method that does not read it
      all_rows <- sort(c(mm$rows, mm$unread))
      if (!length(want) && length(mm$unread) && !length(mm$rows)) {
        out[[nm]] <- array(numeric(0), 0L)
        next
      }
      if (!identical(as.integer(all_rows), as.integer(want))) {
        stop("brms holds ", length(want), " latent values for ", resp,
             " and frmtmb ", length(all_rows), ", or in another order")
      }
      u <- as.numeric(unname(fit$estimates[["miss"]][mm$idx]))
      v <- fit$frame[["y"]][[resp]][all_rows]
      v[match(mm$rows, all_rows)] <- frmtmb:::mi_chart_inv(u, mm$chart)
      jac <- jac - sum(frmtmb:::mi_chart_logjac(u, mm$chart))
      # brms's program holds a density at the placeholder of a row that left
      # frm()'s objective (brms_mi_unread_ld())
      if (length(mm$unread)) {
        pos <- match(mm$unread, all_rows)
        # at the row's mean: a latent mi() the row reads has no slope in a
        # gaussian density there, so check C's gradient on that latent holds
        mu_r <- frmtmb:::eval_dpars(fit)[[resp]][["mu"]]
        if (!is.null(mu_r)) {
          v[pos] <- if (length(mu_r) > 1L) mu_r[mm$unread] else mu_r
        }
        mi_ld <- mi_ld + brms_mi_unread_ld(fit, resp, mm$unread, v[pos])
        mi_gone[[nm]] <- pos
      }
      out[[nm]] <- array(v, length(v))
    } else if (grepl("^(meanme|sdme|zme|Lme)_\\d+$", nm)) {
      # me(): brms numbers the hyperparameters and the Cholesky factor by
      # GROUP (one per distinct gr = ), and the standardized latent
      # values by group when the group is correlated and by term when it
      # is not. frmtmb holds the latent values themselves, so zme is
      # their standardization, and the linear map X = meanme + sdme * L z
      # adds N * (sum(log(sdme)) + sum(log(diag(L)))) to the log-Jacobian.
      me <- fit$frame[["me"]]
      if (is.null(me)) stop("brms declares ", nm, " but the fit has no me()")
      i <- as.integer(sub("^[A-Za-z]+_", "", nm))
      est <- fit$estimates
      grp <- me$groups[[min(i, length(me$groups))]]
      K <- grp$K
      if (startsWith(nm, "meanme")) {
        out[[nm]] <- array(unname(est$meanme[K]), length(K))
      } else if (startsWith(nm, "sdme")) {
        out[[nm]] <- array(unname(exp(est$logsdme[K])), length(K))
      } else if (startsWith(nm, "Lme")) {
        out[[nm]] <- as.matrix(us_chol_L(est$thetame[grp$th_idx], length(K)))
      } else if (i <= length(me$groups) && me$groups[[i]]$cor) {
        L <- us_chol_L(est$thetame[grp$th_idx], length(K))
        sdv <- exp(unname(est$logsdme[K]))
        X <- vapply(K, function(k) est$miss[me$terms[[k]]$idx],
                    numeric(grp$N))
        X <- matrix(X, nrow = grp$N)
        out[[nm]] <- solve(diag(sdv, length(K)) %*% L,
                           t(X) - unname(est$meanme[K]))
        jac <- jac + grp$N * (sum(log(sdv)) + sum(log(diag(L))))
      } else {
        t <- me$terms[[i]]
        sdk <- exp(unname(est$logsdme[i]))
        v <- (est$miss[t$idx] - unname(est$meanme[i])) / sdk
        out[[nm]] <- array(v, length(v))
        jac <- jac + length(v) * log(sdk)
      }
    } else if (grepl("^bs(_(.+))?$", nm)) {
      # the unpenalized part of a smooth. brms puts it in Xs, which it
      # does NOT center, and frmtmb names the same columns
      # "<term>.fx<j>" among the population-level effects. The two
      # spellings of the null space span the same columns on a
      # different scale, so the coefficients go through the change of
      # basis; `bs` carries no prior, so any invertible map will do.
      sfx <- brms_dpar_of(sub("^bs_?", "", nm))
      fe <- brms_fe_of(fit, sfx)
      v <- fe[grepl("[.]fx[0-9]+$", names(fe))]
      ks <- sdat[[if (identical(sfx, "mu")) "Ks" else paste0("Ks_", sfx)]]
      if (length(v) != ks) {
        stop("brms wants ", ks, " unpenalized spline coefficients but ",
             "frmtmb holds ", length(v))
      }
      xb <- as.matrix(sdat[[if (identical(sfx, "mu")) "Xs" else {
        paste0("Xs_", sfx)
      }]])
      xf <- brms_lp_of(fit, sfx)$X
      xf <- as.matrix(xf)[, names(v), drop = FALSE]
      v <- brms_basis_map(xb, xf, orthogonal = FALSE) %*% unname(v)
      out[[nm]] <- array(as.numeric(v), length(v))
    } else if (grepl("^sds_", nm)) {
      # one smoothing SD per basis of the term. frmtmb makes each basis
      # its own homogeneous-diagonal block, so the SD is the square root
      # of any diagonal entry of that block's covariance.
      ip <- brms_idx_parts(nm, "sds")
      bks <- brms_smooth_term(fit, ip$dpar, ip$idx[[1]])
      sdv <- vapply(bks, function(b) {
        sqrt(brms_block_cov(fit, b)[1, 1])
      }, numeric(1))
      out[[nm]] <- array(unname(sdv), length(sdv))
      jac <- jac + sum(vapply(bks, `[[`, 0, "dim") * log(sdv))
    } else if (grepl("^zs_", nm)) {
      # brms builds s = sds[j] * zs, so zs is the wiggly part divided by
      # its own SD, as in the z rule for a group with one coefficient,
      # with the coefficients put in brms's basis first. Both packages
      # call mgcv::smoothCon() with diagonal.penalty = TRUE, so for s()
      # the map is the identity; it has to be orthogonal or the two
      # i.i.d. priors are not the same prior, and brms_basis_map()
      # checks that.
      ip <- brms_idx_parts(nm, "zs")
      bk <- brms_smooth_term(fit, ip$dpar, ip$idx[[1]])[[ip$idx[[2]]]]
      sdv <- sqrt(brms_block_cov(fit, bk)[1, 1])
      amat <- brms_basis_map(
        as.matrix(sdat[[paste0("Zs_", ip$idx[[1]], "_", ip$idx[[2]])]]),
        brms_smooth_z(fit, ip$dpar, bk))
      v <- as.numeric(amat %*% brms_block_b(fit, bk)) / sdv
      out[[nm]] <- array(v, length(v))
    } else if (grepl("^(sdgp|lscale)_", nm)) {
      # A gp(by = ) term is Kgp_<i> sub-GPs in brms, one sdgp entry and
      # one lscale row each, and one frmtmb block each, in the same
      # order: the by-factor's design columns.
      pre <- sub("_.*$", "", nm)
      ip <- brms_idx_parts(nm, pre)
      i <- ip$idx[[1]]
      # the data carry brms's prefix too: Kgp_sigma_1, Kgp_y_1
      gsfx <- if (identical(ip$dpar, "mu")) "" else
        paste0(ip$dpar, "_")
      bks <- brms_gp_term(fit, ip$dpar, i)
      kgp <- as.integer(sdat[[paste0("Kgp_", gsfx, i)]])
      if (length(bks) != kgp) {
        stop("brms splits GP term ", i, " into ", kgp, " sub-GPs and ",
             "frmtmb holds ", length(bks), " blocks for it")
      }
      if (identical(pre, "sdgp")) {
        out[[nm]] <- array(vapply(bks, function(bk) {
          exp(fit$estimates[["theta"]][bk[["theta_idx"]]][[1]])
        }, 0), kgp)
      } else {
        # brms declares one length scale per sub-GP when isotropic and
        # one per covariate otherwise
        dgp <- if (isTRUE(bks[[1L]][["gp_iso"]])) 1L else {
          as.integer(sdat[[paste0("Dgp_", gsfx, i)]])
        }
        rho <- t(vapply(seq_len(kgp), function(j) {
          bk <- bks[[j]]
          th <- fit$estimates[["theta"]][bk[["theta_idx"]]]
          r <- exp(th[-1])
          if (identical(bk[["covstruct"]], "gp")) {
            # An exact gp() measures distances on the DATA scale in
            # frmtmb and on brms's unit-maximum-distance scale in Stan,
            # so the two length-scales differ by dmax, which brms takes
            # per sub-GP. The HSGP form rescales its inputs the same way
            # brms does and needs no correction.
            byfac <- !is.null(sdat[[paste0("Igp_", gsfx, i, "_1")]])
            # brms ships no dmax under scale = FALSE: nothing was divided
            dm <- sdat[[paste0("dmax_", gsfx, i, if (byfac) paste0("_", j))]]
            if (!is.null(dm)) r <- r / dm
          }
          r
        }, numeric(dgp)))
        out[[nm]] <- matrix(rho, nrow = kgp, ncol = dgp)
      }
    } else if (grepl("^zgp_", nm)) {
      # brms builds the GP as L z with L the Cholesky factor of the
      # kernel, so z inverts it. For the HSGP the "kernel" is the
      # diagonal of spectral densities and this reduces to f / sd.
      #
      # For the EXACT form the two kernels are not the same matrix: see
      # the nugget divergence in dev/brms-likelihood-tests.md. A z read
      # through frmtmb's factor rebuilds, in brms's program, a field a
      # nugget's width from frmtmb's.
      # zgp_<i>_<j> is sub-GP j of a gp(by = ) term
      ip <- brms_idx_parts(nm, "zgp")
      bks <- brms_gp_term(fit, ip$dpar, ip$idx[[1]])
      bk <- bks[[if (length(ip$idx) > 1L) ip$idx[[2]] else 1L]]
      kb <- brms_block_cov(fit, bk)
      fv <- brms_block_b(fit, bk)
      # the HSGP covariance is diagonal: its square root is elementwise,
      # which stays defined where a spectral density underflows a
      # Cholesky factorization's pivot tolerance
      lmat <- if (identical(bk[["covstruct"]], "hsgp")) {
        diag(sqrt(diag(kb)), nrow(kb))
      } else {
        # L z in brms's program is position by position, so z must come
        # from the factor in brms's order of the positions
        io <- brms_gp_order(sdat, nm)
        kb <- kb[io, io, drop = FALSE]
        fv <- fv[io]
        t(chol(kb))
      }
      v <- solve(lmat, fv)
      out[[nm]] <- array(as.numeric(v), length(v))
      jac <- jac + sum(log(diag(lmat)))
      # frmtmb holds an exact field as z too, so the joint needs no map; its
      # z runs farthest-first and brms's over first appearance, hence v
      if (identical(bk[["covstruct"]], "gp")) jac <- jac - sum(log(diag(lmat)))
    } else if (!is.null(brms_latres_of(fit, nm))) {
      # a latent residual term: a field of frmtmb's `b`, with brms's names
      lr <- brms_latres_pars(fit, brms_latres_of(fit, nm), nm)
      out[[nm]] <- lr$value
      jac <- jac + lr$logJ
    } else if (nm %in% c("ar", "ma", "cosy", "Lcortime")) {
      # Residual autocorrelation. frmtmb keeps these on unconstrained
      # scales in `thetaac` and has one internal function that puts them
      # back on brms's scale under brms's own names, so this reads that
      # rather than repeating the Levinson recursion.
      ac <- brms_autocor_of(fit)
      th <- fit$estimates[["thetaac"]][ac[["theta_idx"]]]
      if (identical(nm, "Lcortime")) {
        # the unstructured factor IS frmtmb's parameterization: a lower
        # triangular matrix with unit row norms is a Cholesky
        # correlation factor already
        out[[nm]] <- as.matrix(us_chol_L(th, ac[["d"]]))
      } else {
        nat <- autocor_natural(th, ac)
        v <- nat[startsWith(names(nat), nm)]
        if (!length(v)) {
          stop("frmtmb's autocorrelation block has no ", nm, " parameter")
        }
        out[[nm]] <- if (identical(nm, "cosy")) {
          as.numeric(v)
        } else {
          array(unname(v), length(v))
        }
      }
    } else if (nm %in% c("sdcar", "car", "rcar", "zcar")) {
      # car() is frmtmb.spatial's; its translator rows are in that
      # package's helper-brms.R and test-brms-likelihood-car.R
      stop("brms's ", nm, " belongs to a car() field, which frmtmb fits ",
           "only with frmtmb.spatial loaded")
    } else if (identical(nm, "Lrescor")) {
      out[[nm]] <- brms_lrescor(fit, sdat)
    } else if (grepl("^Llncor(_.+)?$", nm)) {
      # a logistic_normal() response's correlations: brms declares the
      # Cholesky factor of the matrix frmtmb holds in its lncor_raw chart,
      # with the categories in the same order on both sides. In a
      # multivariate model brms suffixes it with the response, Llncor_Y,
      # and frmtmb holds the chart under that response's own name
      # brms's suffix is the response's Stan name (Ya for Y_a)
      rs <- sub("^Llncor_?", "", nm)
      if (nzchar(rs)) {
        rn <- names(fit$spec$responses)
        rs <- rn[match(rs, brms_stan_name(rn))]
      }
      sx <- if (nzchar(rs)) {
        fit$spec$responses[[rs]]$family[["simplex"]]
      } else {
        family(fit)[["simplex"]]
      }
      comp <- extra_tpl_name(fit$frame, if (nzchar(rs)) rs, "lncor_raw")
      lmat <- t(chol(lncor_matrix(fit$estimates[[comp]],
                                  length(sx$pred))))
      lmat[upper.tri(lmat)] <- 0
      out[[nm]] <- unname(lmat)
    } else if (!is.null(brms_link_of(fit, brms_lp_parts(fit, nm)))) {
      # a dpar with no linear predictor: brms declares it on the natural
      # scale, frmtmb estimates it on the link scale. The link comes
      # through brms_link_of() rather than off `links` directly because
      # family(fit)$links is empty for a multivariate fit, where each
      # response carries its own family.
      fe <- brms_fe_of(fit, nm)
      link <- brms_link_of(fit, brms_lp_parts(fit, nm))
      out[[nm]] <- as.numeric(link$linkinv(fe[["(Intercept)"]]))
    } else {
      stop("no translation rule for Stan parameter ", nm)
    }
  }
  attr(out, "logJ") <- jac + mi_ld
  attr(out, "mi_ld") <- mi_ld
  attr(out, "mi_gone") <- mi_gone
  out
}

# The parameters that stand where frmtmb keeps an INNER parameter: the
# ones check C asserts a zero gradient on. Every one of them is declared
# unbounded by brms, so the map to unconstrained space is the identity
# and the bump below marks exactly its own slots.
#
#   z_<i>       group-level effects
#   zs_<i>_<j>  the penalized part of a smooth
#   zgp_<i>     the latent variables of a Gaussian process, zgp_<i>_<j>
#               for sub-GP j of a gp(by = ) term
#   Ymi_<r>     the missing entries of an mi() response
#   Yl_<r>      the latent values of a measurement-error response
#   rcar, zcar  a CAR field, on its own scale for the proper form and
#               standardized for the intrinsic one
#   zme_<i>     the standardized latent values of the me() terms
#   zerr        the standardized latent residuals of an autocor term
brms_inner_pat <- paste0(
  "^(z_\\d+|zs_\\d+_\\d+|zgp_([A-Za-z0-9]+_)*\\d+(_\\d+)?|Ymi(_.+)?|",
  "Yl_.+|rcar|zcar|zme_\\d+|zerr(_.+)?)$")

# The mi() blocks whose chart in frmtmb is Stan's own transform (log on
# real<lower=0>, logit on a bounded interval): frmtmb's inner mode is
# the mode of the density with that chart's Jacobian, so their gradient
# is read with Stan's Jacobian in it.
brms_mi_chart_pat <- function(fit) {
  mp <- fit$frame[["mi_map"]] %||% list()
  on <- names(mp)[vapply(mp, function(m) {
    !identical(m[["chart"]] %||% "identity", "identity")
  }, NA)]
  if (!length(on)) return(NULL)
  paste0("^(Ymi|Yl)(_(", paste(on, collapse = "|"), "))?$")
}

# The gradient of brms's log_prob at `upars` as check C reads it.
brms_lp_grad <- function(sf, upars, fit, pars) {
  grad <- rstan::grad_log_prob(sf, upars, adjust_transform = FALSE)
  pat <- brms_mi_chart_pat(fit)
  if (!is.null(pat)) {
    ix <- brms_inner_index(sf, pars, pat)
    grad[ix] <- rstan::grad_log_prob(sf, upars, adjust_transform = TRUE)[ix]
  }
  grad
}

# Two block shapes the core translator does not read, as a wrap.
#
# gr(g, cov = A) and mm(g1, g2, cov = A): brms draws
# r = (Lcov %x% diag(sd) L) z, so the standardized z the iid translation
# returns is multiplied by t(Lcov)^-1, and the change of variables adds
# M log|Lcov|.
#
# A mixture whose proportions have no predictor: brms declares
# simplex[K] theta; frmtmb carries theta1..theta(K-1) as intercepts on
# the logit (softmax, last component the reference) scale. The
# translator reads the parameter list off the code only, so the
# simplex is taken out of the list it reads and filled in here.
brms_orig_stan_pars <- stan_pars_from_fit
stan_pars_from_fit <- function(fit, sdat, code, rtab = NULL) {
  simplex_theta <- grepl("\n  simplex\\[[0-9]+\\] theta;", code)
  if (simplex_theta) {
    code <- sub("\n  simplex\\[[0-9]+\\] theta;[^\n]*", "", code)
  }
  pars <- brms_orig_stan_pars(fit, sdat, code, rtab)
  if (simplex_theta) {
    fe <- fixef_by_dpar(fit)
    a <- vapply(grep("^theta[0-9]+$", names(fe), value = TRUE),
                function(nm) unname(fe[[nm]][["(Intercept)"]]), 0)
    a <- c(a, 0)
    pars[["theta"]] <- exp(a) / sum(exp(a))
  }
  lj <- attr(pars, "logJ") %||% 0
  for (nm in grep("^Lcov_[0-9]+$", names(sdat), value = TRUE)) {
    i <- sub("^Lcov_", "", nm)
    zn <- paste0("z_", i)
    if (is.null(pars[[zn]])) next
    lc <- as.matrix(sdat[[nm]])
    z <- as.matrix(pars[[zn]])
    pars[[zn]] <- z %*% t(solve(lc))
    lj <- lj + nrow(z) * sum(log(diag(lc)))
  }
  attr(pars, "logJ") <- lj
  pars
}

# The latent residual block a Stan parameter belongs to, or NULL: `ar`,
# `ma`, `cosy`, `Lcortime`, `sderr` and `zerr`, with brms's response suffix
# in a multivariate model. A model with no such block keeps the rule for
# frmtmb's natural residual terms.
brms_latres_of <- function(fit, nm) {
  if (!grepl("^(ar|ma|cosy|Lcortime|sderr|zerr)(_.+)?$", nm)) return(NULL)
  lrs <- frame_latres(fit$frame)
  if (!length(lrs)) return(NULL)
  if (length(lrs) == 1L && !grepl("_", nm)) return(lrs[[1L]])
  lrs[[sub("^[^_]+_", "", nm)]]
}

# brms's Cholesky factor of a group of `k` rows, from its own definitions
# (fun_cholesky_cor_ar1.stan, _ma1, _arma1, _cosy), not from frmtmb's chain,
# so that the map to zerr states the model it is checked against.
brms_latres_chol <- function(a, th, k, J = NULL) {
  if (identical(a$kind, "unstr") && identical(as.integer(J), seq_len(a$d))) {
    return(as.matrix(us_chol_L(th, a$d)))
  }
  cf <- latres_coefs(th, a)
  C <- switch(a$kind,
    ar1 = cf$ar^abs(outer(seq_len(k), seq_len(k), "-")) / (1 - cf$ar^2),
    ma1 = {
      m <- diag(1 + cf$ma^2, k)
      m[abs(row(m) - col(m)) == 1L] <- cf$ma
      m
    },
    arma1 = {
      g1 <- (1 + cf$ar * cf$ma) * (cf$ar + cf$ma)
      lag <- abs(outer(seq_len(k), seq_len(k), "-"))
      m <- g1 * cf$ar^pmax(lag - 1, 0)
      diag(m) <- 1 + cf$ma^2 + 2 * cf$ar * cf$ma
      m / (1 - cf$ar^2)
    },
    cosy = {
      m <- matrix(cf$rho, k, k)
      diag(m) <- 1
      m
    },
    unstr = us_chol_cor(th, a$d)[J, J, drop = FALSE])
  t(chol(C))
}

# One Stan parameter of a latent residual, and the part of the map's
# log-Jacobian it carries, which for this block is the whole of
#
#   log N(zerr) - log p(b)
#
# at the conditional mode. `b` has `m` entries and `zerr` `n`. With `Q` the
# precision of `b`, Sylvester's identity says the two Laplace values agree
# when
#
#   joint_stan = joint_frm + (m - n) / 2 log(2 pi) - 1/2 log|Q|,
#
# and at the mode `b` is the point of least prior energy with the same err, so
# the quadratic forms agree too. log|Q| is `log(1 - phi^2)` per group for a
# stationary chain and 0 for iid latents.
brms_latres_pars <- function(fit, bk, nm) {
  a <- bk$aux
  theta <- fit$estimates[["theta"]][bk$theta_idx]
  th <- theta[-1L]
  stem <- sub("_.*$", "", nm)
  if (identical(stem, "sderr")) {
    return(list(value = exp(theta[1L]), logJ = 0))
  }
  if (stem %in% c("ar", "ma", "cosy")) {
    nat <- latres_natural_coefs(th, a)
    v <- unname(nat[startsWith(names(nat), stem)])
    return(list(value = if (identical(stem, "cosy")) v else array(v, length(v)),
                logJ = 0))
  }
  if (identical(stem, "Lcortime")) {
    return(list(value = as.matrix(us_chol_L(th, a$d)), logJ = 0))
  }
  b <- fit$estimates[["b"]][bk$b_idx]
  if (identical(a$kind, "condar")) {
    return(list(value = array(b, length(b)), logJ = 0))
  }
  # err / sderr in row order, then zerr in brms's sorted order, which is
  # the frame's only when the rows come sorted by group and time; the data
  # of every identity in the suite do
  s <- latres_expand(b, bk, c(0, th))
  n <- a$n
  G <- a$G
  z <- numeric(n)
  for (rows in split(seq_len(n), a$group)) {
    rows <- rows[order(a$tidx[rows])]
    L <- brms_latres_chol(a, th, length(rows), a$tidx[rows])
    z[rows] <- forwardsolve(L, s[rows])
  }
  m <- length(b)
  logQ <- if (a$kind %in% c("ar1", "arma1")) {
    -G * log(1 + th[1L]^2)
  } else 0
  list(value = z, logJ = (m - n) / 2 * log(2 * pi) - logQ / 2)
}

# Which entries of the unconstrained vector those blocks occupy, found
# by perturbing them and diffing, so it needs no knowledge of the
# declaration order or of any other parameter's unconstrained size.
brms_inner_index <- function(sf, pars, pattern = brms_inner_pat) {
  zn <- grep(pattern, names(pars), value = TRUE)
  if (!length(zn)) {
    return(integer())
  }
  bumped <- pars
  # toward the middle, so a block bounded on both sides stays inside
  for (nm in zn) bumped[[nm]] <- pars[[nm]] * 0.5 + 0.0123
  # a row that left frm()'s objective is no inner parameter of it
  gone <- attr(pars, "mi_gone")
  for (nm in names(gone)) bumped[[nm]][gone[[nm]]] <- pars[[nm]][gone[[nm]]]
  which(rstan::unconstrain_pars(sf, bumped) !=
          rstan::unconstrain_pars(sf, pars))
}

# A missing value no density reads has left frm()'s objective
# (mi_ml_frame()), so brms's comparable program is the same program on the
# observed rows. Where a response with such rows shares its rows with
# another response, there is no such data frame, and the caller reads the
# identity of brms_mi_unread_gap() instead.
brms_mi_observed <- function(fit, data) {
  mp <- fit$frame[["mi_map"]] %||% list()
  gone <- unlist(lapply(mp, `[[`, "unread"))
  if (!length(gone)) return(data)
  if (length(fit$spec$responses) > 1L) return(data)
  data[-gone, , drop = FALSE]
}

# The log density brms's program holds at a row that left frm()'s objective,
# at the value the translator gave it: frmtmb's family at that row's dpars.
# The value of the identity is then read from the rows that remain.
brms_mi_unread_ld <- function(fit, resp, rows, v) {
  fam <- fit$spec$responses[[resp]]$family
  at <- function(d) if (length(d) > 1L) d[rows] else d
  dp <- lapply(frmtmb:::eval_dpars(fit)[[resp]], at)
  av <- lapply(fit$frame[["aterm_values"]][[resp]], at)
  sum(fam$lpdf(v, dp, av))
}

# The identity behind that route, on brms's program with every row: its
# log_prob minus the density at Ymi equals frm()'s complete-case logLik,
# whatever Ymi is. `dens(y, fit)` is the family's log density of a value at
# its row's fitted parameters, written by the caller, so that it is an
# independent reference. Returns the gaps at each row of `ymi`, one per
# column of the value matrix.
brms_mi_unread_gap <- function(bform, family, data, fit, ymi, dens, ...) {
  mm <- fit$frame[["mi_map"]][[1L]]
  rows <- sort(c(mm$rows, mm$unread))
  prior <- brms_flat_prior(bform, data = data, family = family, ...)
  code <- brms::make_stancode(bform, data = data, family = family,
                              prior = prior, ...)
  sdat <- brms_standata(bform, data = data, family = family, prior = prior,
                        ...)
  mod <- brms_stan_model(code)
  sf <- suppressMessages(rstan::sampling(mod, data = sdat, chains = 0))
  pars <- stan_pars_from_fit(fit, sdat, code, NULL)
  vapply(seq_len(ncol(ymi)), function(j) {
    pars[["Ymi"]] <- array(ymi[, j], nrow(ymi))
    up <- rstan::unconstrain_pars(sf, pars)
    lp <- rstan::log_prob(sf, up, adjust_transform = FALSE, gradient = FALSE)
    lp - sum(dens(ymi[, j], fit, rows)) - as.numeric(logLik(fit))
  }, 0)
}

# The two checks of the plan, run at one point.
#
#   A  log_prob at frmtmb's estimates equals frmtmb's log density plus a
#      known constant.
#   B  the gradient there vanishes, which is what catches a wrong map:
#      a mistranslated parameter lands off brms's optimum.
#   C  when joint = TRUE the comparison is against minus RTMB's inner
#      objective plus the map's log-Jacobian, and B is asserted on the z
#      block only, because the outer gradient is not zero at that point.
brms_lp_check <- function(bform, family, data, fit, joint = FALSE,
                          const = 0, tol_grad = 1e-3, code_fix = NULL,
                          ...) {
  data <- brms_mi_observed(fit, data)
  prior <- brms_flat_prior(bform, data = data, family = family, ...)
  code <- brms::make_stancode(bform, data = data, family = family,
                              prior = prior, ...)
  # a repair of brms's program where brms's own generator is wrong, so
  # the model block it writes can still be evaluated; the caller says
  # what it repairs and why
  if (is.function(code_fix)) code <- code_fix(code)
  sdat <- brms_standata(bform, data = data, family = family,
                        prior = prior, ...)
  rtab <- brms_ranef_table(bform, data, family, prior, ...)
  mod <- brms_stan_model(code)
  sf <- suppressMessages(rstan::sampling(mod, data = sdat, chains = 0))

  pars <- stan_pars_from_fit(fit, sdat, code, rtab)
  upars <- rstan::unconstrain_pars(sf, pars)
  lp <- rstan::log_prob(sf, upars, adjust_transform = FALSE,
                        gradient = FALSE)

  if (joint) {
    ours <- -fit$obj$env$f(fit$obj$env$last.par.best) + attr(pars, "logJ")
  } else {
    ours <- as.numeric(logLik(fit)) + (attr(pars, "mi_ld") %||% 0)
  }
  tol <- 1e-6 * max(1, abs(ours))
  testthat::expect_lt(abs(lp - ours - const), tol)

  grad <- brms_lp_grad(sf, upars, fit, pars)
  if (joint) {
    idx <- brms_inner_index(sf, pars)
    testthat::expect_gt(length(idx), 0)
    grad <- grad[idx]
  }
  testthat::expect_lt(max(abs(grad)), tol_grad)

  # A row that drifts should report a number, not only a fail, and the
  # plan's results table is built from these two. Printing is opt-in so
  # that an ordinary run stays quiet:
  #   options(frmtmb.brms_lp_report = TRUE)
  if (isTRUE(getOption("frmtmb.brms_lp_report", FALSE))) {
    cat(sprintf("LPCHECK const %.10g grad %.3g ours %.10g\n",
                lp - ours, max(abs(grad)), ours))
  }
  invisible(list(lp = lp, ours = ours, measured_const = lp - ours,
                 max_grad = max(abs(grad)), pars = pars, sdat = sdat,
                 sf = sf))
}

# Round trip through Stan's own constraint machinery. This is the unit
# test on the map alone: a simplex that does not sum to one, or an L
# that is not a valid Cholesky correlation factor, comes back changed
# even though log_prob would still return a number.
expect_par_roundtrip <- function(sf, pars, tol = 1e-10) {
  back <- rstan::constrain_pars(sf, rstan::unconstrain_pars(sf, pars))
  for (nm in names(pars)) {
    testthat::expect_true(nm %in% names(back),
                          label = paste0("constrain_pars returned ", nm))
    testthat::expect_lt(max(abs(as.numeric(back[[nm]]) -
                                  as.numeric(pars[[nm]]))), tol)
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------
# Multivariate responses (rows 8 and 9).
#
# brms suffixes every parameter of a response with the response name and
# puts the dpar FIRST, so y1's sigma is `sigma_y1` and its distributional
# coefficients are `b_sigma_y1`. frmtmb keys its linear predictors the
# other way round, `y1_sigma`, so the two spellings are the same pair of
# names in the opposite order and one of them has to be rewritten.
# ---------------------------------------------------------------------

# The responses of a multivariate fit, in frmtmb's order. A univariate
# fit has none, which is what makes every rule below collapse to the
# spelling it had before this section existed.
brms_mv_resps <- function(fit) {
  if (!inherits(fit$bform, "frmtmb_mvformula")) {
    return(character())
  }
  names(fit$spec$responses)
}

# One brms parameter suffix, split into the response and the dpar it
# names, plus the key frmtmb files that linear predictor under. The
# longest matching response wins, because a response named `y` and one
# named `y_hi` would otherwise both match the suffix `sigma_y_hi`.
brms_lp_parts <- function(fit, sfx) {
  dp <- brms_dpar_of(sfx)
  resps <- brms_mv_resps(fit)
  # brms suffixes with the response's Stan name (Ya for Y_a), and
  # frmtmb files the predictor under its own name
  stan <- brms_stan_name(resps)
  at <- which(sfx == stan | endsWith(sfx, paste0("_", stan)))
  if (!length(at)) {
    return(list(resp = "", dpar = dp, frm = dp))
  }
  at <- at[[which.max(nchar(stan[at]))]]
  r <- resps[[at]]
  rs <- stan[[at]]
  dpar <- if (identical(sfx, rs)) "mu" else sub(paste0("_", rs, "$"), "", sfx)
  list(resp = r, dpar = dpar, frm = paste0(r, "_", dpar))
}

# The link frmtmb put on one dpar, or NULL when that dpar is not one of
# the family's. A univariate fit carries its links on the family object;
# for a multivariate fit family(fit)$links is EMPTY and there is one
# family per response instead, so the response has to choose it.
brms_link_of <- function(fit, parts) {
  fam <- family(fit)
  links <- if (nzchar(parts$resp)) fam[[parts$resp]]$links else fam$links
  links[[parts$dpar]]
}

# brms's response order, which is the row order of its `Y` array and so
# the order Lrescor's rows and columns are in. It is the order the
# responses appear in standata, not an alphabetical one.
brms_resp_order <- function(sdat) {
  sub("^Y_", "", grep("^Y_", names(sdat), value = TRUE))
}

# The residual-correlation Cholesky factor brms declares as Lrescor.
# frmtmb keeps the same matrix behind rescor_matrix(), which reads its
# `thetar` segment through the unit-row-norm parameterization, so the
# only work here is the factorization and putting the responses in
# brms's order.
brms_lrescor <- function(fit, sdat) {
  cmat <- rescor_matrix(fit)
  if (is.null(cmat)) {
    stop("brms declares Lrescor but the frmtmb fit has no rescor")
  }
  ord <- brms_resp_order(sdat)
  if (!all(ord %in% rownames(cmat))) {
    stop("brms orders the responses ", paste(ord, collapse = ", "),
         " but frmtmb has ", paste(rownames(cmat), collapse = ", "))
  }
  lmat <- t(chol(cmat[ord, ord, drop = FALSE]))
  lmat[upper.tri(lmat)] <- 0
  unname(lmat)
}

# ---------------------------------------------------------------------
# Latent blocks that are not group-level effects (rows 4, 10 and 11).
#
# frmtmb keeps a smooth's wiggly part, a GP's function values and an
# mi() response's imputations in the same inner parameter vector it uses
# for random effects, so all three are check C shapes: brms declares a
# standardized version of each and multiplies it up inside the program.
# ---------------------------------------------------------------------

# The dpar or nlpar a frmtmb block belongs to, with mu spelled the same
# way on both sides.
brms_block_dpar <- function(bk) {
  dp <- bk[["dpar"]]
  if (is.null(dp) || !nzchar(dp)) "mu" else dp
}

# brms indexes these parameters by position: sds_1 is the first smooth
# term of mu, zs_1_2 its second basis, sdgp_2 the second GP term. The
# name carries an optional dpar between the prefix and the numbers.
brms_idx_parts <- function(nm, prefix) {
  rest <- sub(paste0("^", prefix, "_"), "", nm)
  parts <- strsplit(rest, "_", fixed = TRUE)[[1]]
  nums <- suppressWarnings(as.integer(parts))
  k <- which(!is.na(nums))
  if (!length(k)) {
    stop("Stan parameter ", nm, " carries no index")
  }
  list(dpar = if (min(k) > 1L) {
         paste(parts[seq_len(min(k) - 1L)], collapse = "_")
       } else "mu",
       idx = nums[k])
}

# Whether a block's brms prefix is `pre`: its dpar in a univariate
# model, and in a multivariate one the response, after the dpar when
# the dpar is not mu (brms's combine_prefix(): sigma_y, y).
brms_prefix_is <- function(b, pre) {
  dd <- brms_block_dpar(b)
  if (identical(dd, pre)) return(TRUE)
  key <- b$components[[1]]$lp_key %||% ""
  rr <- brms_stan_name(sub("[.][^.]*$", "", key))
  nzchar(rr) && identical(if (dd == "mu") rr else paste0(dd, "_", rr),
                          pre)
}

# frmtmb's blocks of one covariance structure under one linear
# predictor, in frmtmb's order, which is the formula order brms also
# numbers by.
brms_blocks_of <- function(fit, cs, dpar = "mu") {
  bks <- fit$frame[["re_blocks"]]
  keep <- vapply(bks, function(b) {
    b[["covstruct"]] %in% cs && brms_prefix_is(b, dpar)
  }, logical(1))
  bks[keep]
}

# One smooth TERM's blocks. brms gives a term one sds_<i> of length
# nb_<i> and one zs_<i>_<j> per basis, while frmtmb makes each basis its
# own block and labels them all with the term, so the term's blocks are
# the run that shares a label.
brms_smooth_term <- function(fit, dpar, i) {
  bks <- brms_blocks_of(fit, "smooth", dpar)
  if (!length(bks)) {
    stop("frmtmb fit has no smooth blocks under linear predictor ", dpar)
  }
  labs <- vapply(bks, `[[`, "", "term_label")
  terms <- split(bks, factor(labs, levels = unique(labs)))
  if (i > length(terms)) {
    stop("brms declares smooth term ", i, " but frmtmb has ",
         length(terms), " under linear predictor ", dpar)
  }
  terms[[i]]
}

# frmtmb's fitted values for one block, straight out of the inner
# parameter vector. There is no level reindexing here: the basis order
# of a smooth, and the unique-position order of a GP, are brms's own and
# are checked element for element in test-brms-agreement.R.
brms_block_b <- function(fit, bk) {
  # an exact gp()'s b is z, and its coefficients are the field
  if (identical(bk[["covstruct"]], "gp")) {
    return(as.numeric(coef_b(fit)[bk[["c_idx"]]]))
  }
  as.numeric(fit$estimates[["b"]][bk[["b_idx"]]])
}

# The block's covariance at frmtmb's estimates, from the same registry
# entry the objective uses. VarCorr() reports only the marginal SD for a
# smooth or a GP block, so it cannot serve here.
brms_block_cov <- function(fit, bk) {
  th <- fit$estimates[["theta"]][bk[["theta_idx"]]]
  as.matrix(cs_entry(bk[["covstruct"]])$vcov(th, bk))
}

# One GP term's frmtmb block. brms numbers gp() terms 1..n per linear
# predictor and frmtmb keeps them in the same formula order; the exact
# and Hilbert-space forms are one sequence, since brms declares the same
# three parameters for both.
brms_gp_block <- function(fit, dpar, i) {
  bks <- brms_gp_term(fit, dpar, i)
  if (length(bks) != 1L) {
    stop("GP term ", i, " is ", length(bks), " sub-GPs (a by = term); ",
         "read them with brms_gp_term()")
  }
  bks[[1L]]
}

# Where brms's latent positions sit in frmtmb's. Under gr = TRUE frmtmb
# sorts a term's distinct positions (R/frame.R) and brms keeps them in
# order of first appearance (brms:::.data_gp), so the i-th value of
# brms's vector is frmtmb's value number brms_gp_order()[i]. brms's
# inputs are frmtmb's divided by one positive number, which keeps the
# sort. Under gr = FALSE brms has no Jgp_ and both hold one value per
# row, in row order.
brms_gp_order <- function(sdat, zname) {
  xb <- sdat[[sub("^zgp_", "Xgp_", zname)]]
  if (is.null(sdat[[sub("^zgp_", "Jgp_", zname)]])) {
    return(seq_len(NROW(xb)))
  }
  order(do.call(order, as.data.frame(as.matrix(xb))))
}

# One GP TERM's frmtmb blocks, in sub-GP order. A gp(by = f) term is one
# block per design column of the by-factor, and the blocks of one term
# share the frame's term key, so a term is the run of blocks with one key.
brms_gp_term <- function(fit, dpar, i) {
  bks <- brms_blocks_of(fit, c("gp", "hsgp"), dpar)
  keys <- vapply(bks, function(b) b[["gp_brms"]][["term"]], "")
  terms <- split(bks, factor(keys, levels = unique(keys)))
  if (i > length(terms)) {
    stop("brms declares GP term ", i, " but frmtmb has ", length(terms),
         " under linear predictor ", dpar)
  }
  unname(terms[[i]])
}

# ---------------------------------------------------------------------
# Residual autocorrelation and CAR fields (rows 18 and 19).
# ---------------------------------------------------------------------

# The fit's single residual-autocorrelation block. brms declares `ar`,
# `cosy` and `Lcortime` once per model, with no response suffix in the
# univariate case, so a second block would make the name ambiguous.
brms_autocor_of <- function(fit) {
  acs <- fit$frame[["autocor"]]
  if (length(acs) != 1L) {
    stop("brms names its autocorrelation parameters once per model, so ",
         "this rule needs exactly one frmtmb block and the fit has ",
         length(acs))
  }
  acs[[1]]
}

# frmtmb's linear-predictor frame for one brms suffix. The frame keys
# these "<resp>.<dpar>" and brms names the dpar alone in the univariate
# case, so the response is matched by suffix.
brms_lp_of <- function(fit, sfx) {
  parts <- brms_lp_parts(fit, sfx)
  lps <- fit$frame[["linpreds"]]
  hit <- names(lps)[endsWith(names(lps), paste0(".", parts$dpar)) &
                      (!nzchar(parts$resp) |
                         startsWith(names(lps), paste0(parts$resp, ".")))]
  if (length(hit) != 1L) {
    stop("frmtmb has no unique linear-predictor frame for ", sfx)
  }
  lps[[hit]]
}

# frmtmb's random-effect design columns for one block.
brms_smooth_z <- function(fit, dpar, bk) {
  as.matrix(brms_lp_of(fit, dpar)$Z)[, bk[["c_idx"]], drop = FALSE]
}

# The change of basis from frmtmb's design columns to brms's, read off
# the two design matrices: `zf = zb %*% A`, so a coefficient vector in
# frmtmb's basis becomes `A %*% v` in brms's.
#
# For a PENALIZED block the map must be orthogonal, because both
# packages put the same i.i.d. prior on the coefficients and only an
# orthogonal change of basis leaves that prior alone. For the
# unpenalized columns there is no prior and any invertible map is fine.
# A non-orthogonal penalized map would be a real divergence and is an
# error naming it rather than a silently different model.
brms_basis_map <- function(zb, zf, orthogonal = TRUE, tol = 1e-8) {
  zb <- as.matrix(zb)
  zf <- as.matrix(zf)
  if (!identical(dim(zb), dim(zf))) {
    stop("brms has a ", ncol(zb), "-column basis where frmtmb has ",
         ncol(zf))
  }
  amat <- solve(crossprod(zb), crossprod(zb, zf))
  if (max(abs(zf - zb %*% amat)) > tol * max(1, max(abs(zf)))) {
    stop("the two bases do not span the same space")
  }
  if (orthogonal &&
        max(abs(crossprod(amat) - diag(ncol(amat)))) > 1e-8) {
    stop("the change of basis between frmtmb's design and brms's is ",
         "not orthogonal, so the two i.i.d. priors are not the same ",
         "prior and the models differ")
  }
  amat
}

# Write a compiled program to the Stan cache under its final name only
# once it is whole: saveRDS() to a temporary file in the same directory,
# then rename. A run killed during a plain saveRDS() left a truncated
# RDS under the final name, and CI now saves the cache of a job that
# failed or timed out, so such a file would reach later runs. The
# rename replaces an existing file on R 4.6 for Windows, but it can
# still fail there while another process holds the target open; the
# target is then a program another run wrote, so the copy in hand is
# dropped. Only a rename that fails with no target is an error.
stan_cache_write <- function(mod, path) {
  tmp <- tempfile(paste0(basename(path), "-"), tmpdir = dirname(path),
                  fileext = ".part")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(mod, tmp)
  moved <- suppressWarnings(file.rename(tmp, path))
  if (!moved && !file.exists(path)) {
    stop("could not move ", tmp, " to ", path, call. = FALSE)
  }
  invisible(path)
}
