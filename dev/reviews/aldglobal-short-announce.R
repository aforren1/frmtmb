# Short review of aldglobal fix round 1, items 4 and 6. (4) The scan is
# gated by announce_start: does a user's own update() with new data, and
# frm_multiple(), still run it? (6) The one check_convergence() change:
# is the generic convergence warning kept on fits outside the scan?
#   Rscript dev/reviews/aldglobal-short-announce.R <lane|base>
lib_arg <- commandArgs(TRUE)[1]
source("dev/reviews/aldglobal-review-common.R")
cls <- function(r) paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")
say <- function(tag, r) {
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("%-44s ERROR %s\n", tag, substr(conditionMessage(f), 1, 150)))
    return(invisible(NULL))
  }
  cat(sprintf("%-44s code %s elf_scan %-5s | %s\n", tag,
              paste(f$opt$convergence %||% NA, collapse = ","),
              !is.null(f$opt$elf_scan), cls(r)))
  invisible(f)
}
# the lane's tooth data (test-families-quantile.R), smoothing 0.25
set.seed(20261123)
n <- 80
d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(n / 4), each = 4)))
u <- stats::rnorm(n / 4, 0, 0.7)[as.integer(d$g)]
d$y <- 1 + 0.5 * d$x + u + stats::rnorm(n)
fo <- bf(y ~ x + (1 | g), quantile = 0.9)
f <- say("frm() tooth fit", cap(frm(fo, family = quantile_elf(smoothing = 0.25),
                                    data = d)))
d2 <- d
d2$y <- d$y * (1 + 2e-15)
say("update(fit, data = d2) (same data to 2e-15)",
    cap(update(f, data = d2)))
say("update(fit, newdata = d2)", cap(update(f, newdata = d2)))
say("update(fit) (no change)", cap(update(f)))
say("update(fit, . ~ . + 0) formula", cap(update(f, formula. = ~ .)))
mm <- cap(frm_multiple(fo, data = list(d, d2),
                       family = quantile_elf(smoothing = 0.25)))
if (inherits(mm$v, "error")) {
  cat("frm_multiple ERROR", conditionMessage(mm$v), "\n")
} else {
  fits <- mm$v$fits %||% mm$v[["fit"]] %||% NULL
  cat("frm_multiple warnings:", cls(mm), "\n")
  if (is.list(fits)) for (k in seq_along(fits)) {
    cat(sprintf("  imputation %d: code %s elf_scan %s\n", k,
                fits[[k]]$opt$convergence, !is.null(fits[[k]]$opt$elf_scan)))
  } else cat("  (fits element not found; names:", paste(names(mm$v), collapse = ","), ")\n")
}
say("refit(fit, y) (by design no scan)",
    cap(refit(f, d2$y)))
# (6) the generic warning on fits outside the scan
ctl <- frmtmb_control(optCtrl = list(iter.max = 3), restarts = 0)
set.seed(3)
dg <- data.frame(x = stats::rnorm(100), g = factor(rep(1:20, each = 5)))
dg$y <- 1 + dg$x + stats::rnorm(20)[as.integer(dg$g)] + stats::rnorm(100)
say("gaussian (1|g), iter.max 3", cap(frm(y ~ x + (1 | g), data = dg,
                                          control = ctl)))
say("gaussian, iter.max 3", cap(frm(y ~ x, data = dg, control = ctl)))
say("quantile_elf no RE, iter.max 3",
    cap(frm(bf(y ~ x, quantile = 0.5), family = quantile_elf(), data = dg,
            control = ctl)))
say("quantile_elf (1|g), iter.max 3",
    cap(frm(bf(y ~ x + (1 | g), quantile = 0.5), family = quantile_elf(),
            data = dg, control = ctl)))
say("tooth fit, iter.max 3",
    cap(frm(fo, family = quantile_elf(smoothing = 0.25), data = d,
            control = ctl)))
cat("DONE\n")
