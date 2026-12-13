# Evaluate `expr`, muffling only the warnings whose message contains one
# of the strings in `allowed`. Every other warning still escapes to
# testthat, which counts and prints it.
#
# Why not expect_warning(): in testthat 3 it absorbs the FIRST warning
# it matches and lets the rest escape, so a fit that warns ten times on
# purpose left nine warnings in the suite's WARN count, beside the ones
# nobody expected. Why not
# suppressWarnings(): it would also hide a warning nobody expected.
#
# `require` names messages that MUST occur, each at least once, for a
# test whose point is that the warning is raised. The expression is
# evaluated lazily in the caller's frame, so `allow_warnings(fit <-
# frm(...), ...)` assigns `fit` there.
# The warning of class frmtmb_interop_se_part: marginaleffects on a fit with a
# variance no parameter of get_coef() holds (a me() draw, a latent residual, a
# fit that integrates its group-level effects out). A test whose point is
# something else allows it.
mfx_se_part <- "standard errors from the parameters get_coef() holds"

allow_warnings <- function(expr, allowed, require = character()) {
  seen <- character()
  val <- withCallingHandlers(expr, warning = function(w) {
    m <- conditionMessage(w)
    if (any(vapply(allowed, function(a) grepl(a, m, fixed = TRUE), NA))) {
      seen <<- c(seen, m)
      invokeRestart("muffleWarning")
    }
  })
  for (r in require) {
    testthat::expect_true(any(grepl(r, seen, fixed = TRUE)),
                          info = paste0("expected a warning containing '",
                                        r, "'"))
  }
  invisible(val)
}

# Whether one of `conds` is a verdict of the certificate with one of
# `reasons` (the reasons of R/cert.R's cert_reasons), for a test whose
# point is one reason of a level.
has_reason <- function(conds, reasons) {
  any(vapply(conds, cert_has_reason, NA, reasons = reasons))
}

# The names of a condition for a test: its certificate reasons, or its
# first class for a condition that is not the certificate's.
cond_names <- function(cnd) {
  r <- cert_reason(cnd)
  if (length(r)) r else class(cnd)[1L]
}

# The edge reasons a boundary message of the standard-error check, a
# family limit or a gp() white limit carries.
edge_message_reasons <- c("boundary", "limit", "gp_basis", "gp_white")

# The certificate's reasons of a gp() field at or under the white limit of
# its basis or its positions: the edge messages, the warnings of a field
# short of its maximum, and of one a prior on lscale holds
gp_reasons <- c("gp_basis", "gp_white", "gp_basis_short", "gp_white_short",
                "gp_basis_undetermined")

# Evaluate `expr`, muffling the boundary (singular) fit message of the
# standard-error check (class frmtmb_cert_edge, a message) and nothing
# else, for a test whose data happen to put a variance component at zero
# and whose point is some other condition. `require = TRUE` asserts the
# message was given.
allow_boundary <- function(expr, require = FALSE) {
  seen <- 0L
  val <- withCallingHandlers(expr, frmtmb_cert_edge = function(m) {
    if (inherits(m, "message") &&
          cert_has_reason(m, edge_message_reasons)) {
      seen <<- seen + 1L
      invokeRestart("muffleMessage")
    }
  })
  if (require) {
    testthat::expect_gt(seen, 0L)
  }
  invisible(val)
}

# Evaluate `expr`, muffling the edge message of a gp() field at the white
# limit (an approximate gp() at the limit of its basis, an exact one below
# its positions' distances, a boundary fit) and nothing else, for a test
# whose field ends there and whose point is something else. Narrower than
# allow_boundary(), which would also hide a singular fit's message. The
# warning of a field short of its maximum is left to allow_warnings().
allow_gp_basis <- function(expr) {
  withCallingHandlers(expr, frmtmb_cert_edge = function(m) {
    if (inherits(m, "message") &&
          cert_has_reason(m, c("gp_basis", "gp_white"))) {
      invokeRestart("muffleMessage")
    }
  })
}
