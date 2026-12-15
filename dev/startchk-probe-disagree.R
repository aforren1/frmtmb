# Lane startchk: where starts_disagree fires in join-m7, what each draw's
# higher end is. Refits every draw of the cases where it fires and prints
# the certificate's reasons, the warnings, each start's end (value,
# admitted) and the reported fit's own state (convergence verdicts, pdHess,
# non-finite SEs, outer parameters).
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe-disagree.R
source("dev/startchk-corpus/lib.R")
fc_setup("C:/Users/adf44/source/r/wt-startchk-lib;C:/Users/adf44/source/r/rellib-r31")
ns <- asNamespace("frmtmb")
ids <- c("d-gp-byiso-step", "d-gp-hsgp-sigz", "d-nl-hill3-probe-dense14",
         "d-nl-hill3-probe-hole19", "d-nl-loose-pole", "d-nl-pole-four",
         "d-nl-pole-reslope")
cases <- fc_load_cases(paste(ids, collapse = ","))
for (cs in cases) {
  for (p in cs$packages) suppressPackageStartupMessages(library(p, character.only = TRUE))
  for (k in seq_len(cs$draws) - 1L) {
    d <- fc_draw_data(cs, k)
    cap <- fc_capture(cs$fit(d))
    fit <- cap$value
    cat("\n=== ", cs$id, " k", k, "\n", sep = "")
    if (inherits(fit, "error")) { cat("ERROR", conditionMessage(fit), "\n"); next }
    rs <- fit$cert$reasons
    rn <- names(rs)
    kinds <- vapply(rn, function(x) ns$cert_reasons[[x]]$kind %||% "?", "")
    lev <- vapply(rs, function(r) r$level, "")
    cat("level", fit$cert$level, "| reasons",
        paste0(rn, "(", lev, ",", kinds, ")", collapse = " "), "\n")
    cat("warnings", paste(unique(cap$wcls), collapse = ";"), "| messages",
        paste(unique(cap$mcls), collapse = ";"), "\n")
    for (m in unique(cap$wmsg)) cat("  W:", m, "\n")
    ev <- fit$cert$evidence$starts
    cat("starts moved", ev$moved, "gain", format(signif(ev$gain, 6)), "reach", ev$reach,
        "agree", ev$agree, "refit", ev$refit, "vfit", format(ev$value, digits = 12), "\n")
    ru <- ev$runs
    if (is.matrix(ru)) {
      v <- ru[, "value"]; ad <- ru[, "admitted"]
      o <- order(v, na.last = NA)
      cat("ends (best 4, value - vfit, admitted, code, evals):",
          paste(sprintf("s%d %.4g a%s c%s e%s", o[1:4], v[o[1:4]] - ev$value,
                        ad[o[1:4]], ru[o[1:4], "conv"], ru[o[1:4], "evals"]),
                collapse = " | "), "\n")
      cat("ends NA", sum(is.na(v)), "not admitted", sum(ad == 0, na.rm = TRUE), "\n")
    }
    sdr <- tryCatch(ns$sdr_of(fit), error = function(e) NULL)
    se <- if (!is.null(sdr)) sqrt(diag(sdr$cov.fixed)) else NA
    cat("reported fit: objective", format(fit$opt$objective, digits = 12), "| code",
        fit$opt$convergence, fit$opt$message, "| classes",
        paste(fit$cache$conv_classes, collapse = ","), "| pdHess",
        if (is.null(sdr)) NA else sdr$pdHess, "| SE nonfinite",
        sum(!is.finite(se)), "of", length(se), "| max|grad|",
        format(signif(max(abs(fit$obj$gr(fit$opt$par))), 3)), "\n")
    p <- fit$opt$par
    cat("par:", paste(sprintf("%s=%.4g", names(p), p), collapse = " "), "\n")
    if (length(se) == length(p))
      cat("se :", paste(sprintf("%.3g", se), collapse = " "), "\n")
  }
}
cat("PROBE DISAGREE DONE\n")
