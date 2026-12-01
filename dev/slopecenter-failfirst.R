# Lane slopecenter, fix round 2: the last two tests of
# tests/testthat/test-slope-center.R with one function of the lane's
# build replaced in this session only (nothing on disk changes), to see
# them fail without the change they test.
#   built:     as built
#   norb:      autoscale_route_b() returns NULL (R7)
#   nojoint:   centered_joint() returns NULL; the lossy warning stands (R1)
#   silent:    as nojoint, and joint_lossy_warn() says nothing (R1)
# fix round 3 (second re-review):
#   anyfactor: cov_held_as_factor() refuses any factor, as before (F1)
#   usercoord: interop_joint_centered() returns NULL and
#              centered_mfx_refused() FALSE, as before (F2)
#   usertape:  prefit_outer_hessian() only on route (b), as before (F3)
#   noprior:   no centered tape under a prior, as before (F5)
# fix round 4 (third re-review):
#   nocenter:  interop_centered() returns NULL: the user's coordinates
#              and the cancellation gate, as before (G1)
#   userscores: the cluster scores of the user's tape, as before (G1)
#   hypgate:   a test of the coefficients refused with the gate (G1)
#   noreml:    no centered tape and no route (b) under REML or profile,
#              as before (G2)
# Usage: Rscript dev/slopecenter-failfirst.R <arm>
arm <- commandArgs(TRUE)[1]
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages(library(testthat))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
swap <- function(name, value) {
  unlockBinding(name, ns); assign(name, value, envir = ns)
  lockBinding(name, ns)
}
if (arm == "norb") swap("autoscale_route_b", function(...) NULL)
if (arm %in% c("nojoint", "silent")) swap("centered_joint", function(...) NULL)
if (arm == "silent") swap("joint_lossy_warn", function(...) invisible(NULL))
if (arm == "anyfactor") swap("cov_held_as_factor", function(fit, ...) {
  sdr <- frmtmb:::sdr_joint_of(fit)
  !is.null(sdr$cov_fixed_root) || !is.null(sdr$joint_root)
})
if (arm == "usercoord") {
  swap("interop_joint_centered", function(...) NULL)
  swap("centered_mfx_refused", function(...) FALSE)
}
if (arm == "usertape") {
  old <- get("prefit_outer_hessian", envir = ns)
  swap("prefit_outer_hessian", function(fit, U) {
    if (is.null(fit$opt$prefit_point)) NULL else old(fit, U)
  })
}
if (arm == "noprior") {
  old0 <- get("centered_tape0", envir = ns)
  swap("centered_tape0", function(fit) {
    if (length(fit$resolved_prior)) NULL else old0(fit)
  })
}
if (arm == "nocenter") swap("interop_centered", function(...) NULL)
if (arm == "userscores") swap("cluster_scores_at", function(fit, cl) {
  frmtmb:::cluster_scores_on(fit, cl, fit$frame, fit$obj, fit$opt$par)
})
if (arm == "hypgate") {
  oldh <- get("cov_held_as_factor", envir = ns)
  swap("cov_held_as_factor", function(fit, cancel = TRUE) oldh(fit, TRUE))
}
if (arm == "noreml") {
  old0 <- get("centered_tape0", envir = ns)
  swap("centered_tape0", function(fit) {
    if (isTRUE(fit$REML) || isTRUE(fit$control$profile)) NULL else old0(fit)
  })
  oldb <- get("autoscale_route_b", envir = ns)
  swap("autoscale_route_b", function(pre, obj, opt, frame) {
    if (isTRUE(pre$fit$REML)) NULL else oldb(pre, obj, opt, frame)
  })
}
src <- readLines("tests/testthat/test-slope-center.R")
t0 <- grep("^test_that", src)
keep <- c(seq_len(t0[1] - 1L),
          grep("test_that(\"a fit far out", src, fixed = TRUE):length(src))
tf <- file.path(tempdir(), "test-failfirst.R")
writeLines(src[keep], tf)
env <- testthat::test_env("frmtmb")
for (h in "tests/testthat/helper-warnings.R") sys.source(h, envir = env)
res <- testthat::test_file(tf, package = "frmtmb", env = env,
                           load_helpers = FALSE,
                           reporter = "silent")
r <- as.data.frame(res)
cat(sprintf("RESULT %s pass=%d fail=%d err=%d skip=%d warn=%d\n", arm,
            sum(r$nb) - sum(r$failed) - sum(r$skipped),
            sum(r$failed), sum(r$error), sum(r$skipped), sum(r$warning)))
for (t in res) {
  for (e in t$results) {
    if (inherits(e, c("expectation_failure", "expectation_error",
                      "expectation_warning"))) {
      cat("  ", class(e)[1], "[", t$test, "]:",
          substr(gsub("\n", " ", conditionMessage(e)), 1, 300), "\n")
    }
  }
}
