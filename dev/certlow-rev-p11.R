# Reviewer (narrow check): the corpus case d-alias-slope-cor, draws 0..4
# (response times 1 + 2e-15 k): level, reasons, SE losses and their
# sources, and whether re_alias_outer() names the lost parameters. The
# alias is exact by construction (g2 a relabeled g); see p10b for flatness.
# Usage: Rscript dev/certlow-rev-p11.R <rev|base>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (a[1] == "rev") "C:/Users/adf44/source/r/wt-certlow-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
source("dev/fitcorpus/cases/d-alias-slope-cor.R")
for (k in 0:4) {
  d <- case$data(case$seed)
  d$y <- d$y * (1 + 2e-15 * k)
  f <- suppressWarnings(suppressMessages(case$fit(d)))
  lost <- f$cert$evidence$se_lost
  line <- sprintf("k%d level %-12s reasons %-28s code %s | lost %s", k, f$cert$level,
                  paste(names(f$cert$reasons), collapse = ";"), f$opt$convergence,
                  paste(names(lost), lost, sep = "=", collapse = ","))
  if (a[1] == "rev") {
    src <- ns$se_flat_src(f)
    ao <- ns$re_alias_outer(f)
    line <- paste0(line, " | src ", paste(unique(paste(names(src), src, sep = "=")), collapse = ","),
                   " | alias rows ", if (NCOL(ao)) paste(rownames(ao)[rowSums(abs(ao)) > 1e-8 * max(abs(ao))], collapse = ",") else "NULL")
  }
  cat(line, "\n")
}
cat("REV-P11 DONE\n")
