# Lane slopecenter: look at the frame of the failing designs (block
# structure, components, covstruct, plan) on rellib-r23.
# Usage: Rscript dev/slopecenter-probe.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
source("dev/reviews/slopetrig-review-designs.R")
for (nm in c("two_slopes", "nested_year", "cs_year", "grby_year",
             "fac_year", "mm_year", "subset_year")) {
  ds <- designs[[nm]]
  d <- ds$data(1)
  fr <- frm(ds$form, data = d, family = ds$family, dry_run = "frame")
  cat("=====", nm, "\n")
  for (bk in fr$re_blocks) {
    cat(" block cs", bk$covstruct, "dim", bk$dim, "nlev", bk$n_levels,
        "theta_idx", bk$theta_idx, "b_idx[1:6]", head(bk$b_idx, 6),
        "c_idx[1:6]", head(bk$c_idx, 6), "\n")
    for (cp in bk$components) {
      cat("   comp lp_key", cp$lp_key, "offset", cp$offset, "dim", cp$dim,
          "cnms", cp$cnms, "mo_re", !is.null(cp$mo_re),
          "names", paste(names(cp), collapse = ","), "\n")
    }
  }
  pl <- ns$autoscale_plan(fr)
  for (k in names(pl)) for (zz in pl[[k]]$z) {
    cat("  z", k, zz$label, "theta", zz$theta, "scale", signif(zz$scale, 4),
        "ratio", signif(zz$ratio, 4), "\n")
  }
}
