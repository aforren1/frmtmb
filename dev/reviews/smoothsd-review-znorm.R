# Review of lane smoothsd: what an sd at the skip line (0.01 of the
# term's scale) still moves. For each smooth block: the rms over rows of
# the row norm of its Z (Zlocal of each component), so 0.01 * that is
# the sd the smooth's wiggly part adds to the predictor at the line, in
# units of the term's scale.
# Lane build. Usage: Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
source("dev/smoothsd-designs.R")
ns <- asNamespace("frmtmb")
for (id in c("f11", "add4", "pois2", "t2", "byfac", "binom")) {
  ds <- smoothsd_design(id, 1)
  f <- suppressWarnings(smoothsd_fit(ds))
  for (bk in f$frame$re_blocks) {
    if (!identical(bk$covstruct, "smooth")) next
    k <- bk$theta_idx[1]
    sc <- ns$se_sd_scale(f, k)
    rn <- vapply(bk$components, function(cp) {
      sqrt(mean(Matrix::rowSums(cp$Zlocal^2)))
    }, 0)
    cat(sprintf(paste0("%-8s %-22s thetas %s dpar %s scale %.3g ",
                       "rms row norm of Z %s\n"),
                id, bk$term_label %||% bk$group_name %||% "?",
                paste(bk$theta_idx, collapse = ","),
                bk$components[[1]]$dpar, sc,
                paste(sprintf("%.3g", rn), collapse = " ")))
  }
}
