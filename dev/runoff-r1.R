# Re-review R1: on the ordbeta draws where the Hessian lost every run-off
# parameter, what se_null holds and how much variance N keeps in
# cov_fixed_prop (N'PN over N'N, against the largest kept variance).
# Usage: Rscript dev/runoff-r1.R [fixture k ...]; default: the 20 draws of
# both no-0 fixtures, detail on k 15 and 5.
.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")),
    "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
ns <- asNamespace("frmtmb")
npn <- function(f) {
  sdr <- ns$sdr_of(f)
  N <- f$cache$se_runoff_null
  P <- sdr$cov_fixed_prop
  if (is.null(P) || is.null(N)) return(c(NA, NA))
  ok <- is.finite(diag(P)); P[!ok, ] <- 0; P[, !ok] <- 0
  ro <- ns$outer_par_names(f) %in% f$cache$se_runoff_named
  c(max(colSums(N * (P %*% N)) / colSums(N^2)), max(diag(P)[ok & !ro]))
}
for (nm in c("ordbeta_no0", "ordbeta_no0_xig")) {
  for (k in 0:19) {
    f <- suppressWarnings(suppressMessages(runoff_fixtures[[nm]](k)))
    v <- npn(f)
    sdr <- ns$sdr_of(f)
    U <- sdr$se_null
    cat(sprintf("%s k=%2d %-9s N'PN %.3g kept max %.3g ratio %.3g | lost %s | se_null cols %d limit %s runoff %s flat %s\n",
                nm, k, f$cert$level, v[1], v[2], v[1] / v[2],
                paste(names(sdr$se_lost), sdr$se_lost, sep = "=", collapse = ","),
                NCOL(U), paste(attr(U, "limit"), collapse = ","),
                paste(attr(U, "runoff"), collapse = ","),
                paste(sdr$se_null_flat$cols, collapse = ",")))
    if ((nm == "ordbeta_no0" && k == 15) || (nm == "ordbeta_no0_xig" && k == 5)) {
      print(signif(U, 4)); Nn <- f$cache$se_runoff_null; print(signif(Nn, 4))
      for (c in seq_len(NCOL(U))) { u <- U[, c]; b <- qr.coef(qr(Nn), u); b[is.na(b)] <- 0
        cat("se_null col", c, "off span(N) by", signif(sqrt(sum((u - Nn %*% b)^2)) / sqrt(sum(u^2)), 3), "of its length\n") }
    }
  }
}
