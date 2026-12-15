# Re-review R3: hyp_prop_var()'s one warning on a constructed case, a
# variance component at its boundary (column 1) beside a decaying
# run-off (column 2). The row moves along the boundary column, which
# makes it NaN, and by 1e-4 per unit along the run-off, which alone
# would not. Its warning belongs to the boundary message, so `warn`
# must be FALSE. No fit: a boundary beside a run-off is not cheap to
# draw, and the question is only whether jc_drop_boundary() keeps the
# marks.
.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")),
    "lib:", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
N <- cbind(c(1, 0, 0), c(0, 1, 0))
attr(N, "limit") <- c(FALSE, TRUE)
attr(N, "runoff") <- c(FALSE, TRUE)
jc <- list(null = N, boundary = c(TRUE, FALSE))
G <- rbind(c(1, 1e-4, 1), c(0, 1e-4, 1), c(0, 1e-2, 1))
pc <- list(Vp = diag(3), jc = jc, jc_pos = 1:3)
v <- ns$hyp_prop_var(pc, G)
cat("lost:", attr(v, "lost"), "\nwarn:", attr(v, "warn"), "\n")
d <- ns$jc_drop_boundary(jc)
cat("marks after jc_drop_boundary: limit", attr(d$null, "limit"),
    "runoff", attr(d$null, "runoff"), "\n")
