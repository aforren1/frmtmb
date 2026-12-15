# Reviewer (narrow check): se_lost_undetermined() on a student-t block
# beside a gaussian one on the same columns, as se_report() calls it at
# the fit when the SE check loses the two sds as "flat" from tier 3's
# subspace: the fit's own verdict names and its flat sources replaced by
# that loss, in this process only. The gaussian alias for contrast.
# Usage: Rscript dev/certlow-rev-p12.R rev
.libPaths(c("C:/Users/adf44/source/r/wt-certlow-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
src <- readLines("tests/testthat/test-se-lost-re-predict.R")
i0 <- grep("^alias_data <- function", src)
i1 <- i0 + which(src[(i0 + 1):length(src)] == "}")[1]
eval(parse(text = src[i0:i1]))
lost <- c(theta_1 = "flat", theta_2 = "flat")
assignInNamespace("se_flat_src", function(fit) c(theta_1 = "subspace", theta_2 = "subspace"), ns = "frmtmb")
# the flat test never confirms here, so a TRUE can only come from the exact-null tag
assignInNamespace("cert_flat_check", function(fit, ...) list(flat = FALSE), ns = "frmtmb")
call_it <- function(f) { f$cache$cert_named <- NULL; ns$se_lost_undetermined(f, lost) }
for (s in 1:2) {
  fs <- suppressWarnings(frm(y ~ x + (1 | gr(g, dist = "student")) + (1 | g2), data = alias_data(s)))
  fg <- suppressWarnings(frm(y ~ x + (1 | g) + (1 | g2), data = alias_data(s)))
  cat(sprintf("seed %d student (student block: %s): lost_flat %s | gaussian alias: lost_flat %s\n", s,
              paste(vapply(fs$frame$re_blocks, ns$is_student_block, NA), collapse = "/"),
              paste(call_it(fs), collapse = ","), paste(call_it(fg), collapse = ",")))
}
cat("REV-P12 DONE\n")
