# Merge step 2 of the 0.86.0 consolidation: a gp() fit at its white
# limit whose standard-error check waits for the first standard-error use
# (se_check_at_fit() forced FALSE by setting se_check_np_free and
# se_check_share to 0) still reports through gp's message, and not twice.
# Rows: test-gp-exact-white.R's gpw_row(3, seed), seeds 2 and 4.
#   Rscript dev/rel086-gpdefer.R <lib>
args <- commandArgs(trailingOnly = TRUE)
lib <- args[[1]]
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")

gpw_row <- function(rep, seed, k = 0) {
  set.seed(7700 + 10 * rep + seed)
  xs <- sort(stats::runif(40, 0, 10))
  u <- stats::rnorm(40)
  x <- rep(xs, each = rep)
  y <- rep(u, each = rep) + 0.3 * stats::rnorm(40 * rep)
  data.frame(x = x, y = y * (1 + 2e-15 * k))
}
said <- function(expr) {
  cls <- character(0)
  val <- withCallingHandlers(expr,
    message = function(m) {
      cls <<- c(cls, paste0("M:", paste(class(m)[1:2], collapse = "/")))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      cls <<- c(cls, paste0("W:", paste(class(w)[1:2], collapse = "/")))
      invokeRestart("muffleWarning")
    })
  list(value = val, said = cls)
}
show <- function(x) if (length(x)) paste(x, collapse = ",") else "-"

np0 <- get("se_check_np_free", ns)
sh0 <- get("se_check_share", ns)
for (arm in c("at-fit", "deferred")) {
  if (arm == "deferred") {
    utils::assignInNamespace("se_check_np_free", 0L, ns)
    utils::assignInNamespace("se_check_share", 0, ns)
  } else {
    utils::assignInNamespace("se_check_np_free", np0, ns)
    utils::assignInNamespace("se_check_share", sh0, ns)
  }
  for (seed in c(2L, 4L)) {
    f <- said(frm(bf(y ~ gp(x)), data = gpw_row(3, seed),
                  family = gaussian()))
    fit <- f$value
    waits <- !is.null(fit$cache$se_deferred)
    s1 <- said(summary(fit))
    s2 <- said(summary(fit))
    v <- said(vcov(fit, full = TRUE))
    se <- sqrt(diag(v$value))
    cat(sprintf("GPDEFER %s seed %d waits %s | frm: %s | summary 1: %s | summary 2: %s | vcov: %s | last two SE %s\n",
                arm, seed, waits, show(f$said), show(s1$said), show(s2$said),
                show(v$said), paste(signif(utils::tail(se, 2), 4),
                                    collapse = " ")))
  }
}
cat("GPDEFER END\n")
