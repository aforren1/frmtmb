# Lane startchk: each start check of one vignette, with its seconds: the
# formula, the family, k, the evidence (moved, reach, refit, failed) and
# the seconds of the starts, the reading and the refit.
#   bash dev/fitcorpus/rscript.sh dev/startchk-cost2.R <vignette.Rmd>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
# knitr captures what a chunk prints, so each check goes to its own file
C2_OUT <- file.path("C:/Users/adf44/source/r/frmtmb-wt-startchk/dev/startchk-out",
                    paste0("cost2-", sub("[.]Rmd$", "", a[1]), ".checks"))
cat("", file = C2_OUT)
suppressMessages(trace("cert_starts_route", where = ns, print = FALSE,
  tracer = quote(assign("C2_T0", proc.time()[["elapsed"]], globalenv())),
  exit = quote({
    r <- returnValue()
    e <- r$fit$cache$cert_starts
    s <- proc.time()[["elapsed"]] - get("C2_T0", globalenv())
    tier <- tryCatch(cert_tier(fit), error = function(x) NA_character_)
    ru <- e$runs
    ev <- if (is.matrix(ru)) ru[, "evals"] else NA
    ra <- if (is.matrix(ru)) ru[, "reach_at"] else NA
    sec <- if (is.matrix(ru)) ru[, "sec"] else NA
    va <- if (is.matrix(ru) && "value" %in% colnames(ru)) ru[, "value"] else NA
    ad <- if (is.matrix(ru) && "admitted" %in% colnames(ru)) ru[, "admitted"] else NA
    cat(sprintf(paste0("CHECK %.2f s | %s | %s | tier %s | k %s | moved %s gain %s reach %s refit %s failed %s",
                       " | starts %.2f read %.2f refit %.2f | evals sum %s max %s at cap %s",
                       " | reach_at %s | evals %s | sec %s | nomax %s",
                       " | vfit %s | values %s | admitted %s\n"),
                s, paste(deparse(fit$call$formula %||% fit$call[[2]]), collapse = ""),
                fit$family$family %||% "?", tier, e$k %||% NA,
                e$moved %||% NA, format(signif(e$gain %||% NA_real_, 4)), e$reach %||% NA,
                e$refit %||% NA, e$failed %||% NA,
                e$seconds[["starts"]] %||% NA, e$seconds[["read"]] %||% NA,
                e$seconds[["refit"]] %||% NA,
                sum(ev), max(ev), sum(ev >= cert_starts_eval_max),
                paste(ifelse(is.na(ra), "-", ra), collapse = ","),
                paste(ev, collapse = ","),
                paste(format(round(sec, 2)), collapse = ","),
                paste(fit$cache$cert_starts_nomax %||% "", collapse = ","),
                sprintf("%.17g", e$value %||% NA_real_),
                paste(ifelse(is.na(va), "-", sprintf("%.17g", va)), collapse = ","),
                paste(ifelse(is.na(ad), "-", ad), collapse = ",")),
    file = C2_OUT, append = TRUE)
  })))
wd <- file.path(tempdir(), "vig")
dir.create(wd)
file.copy(list.files("C:/Users/adf44/source/r/frmtmb-wt-startchk/vignettes", full.names = TRUE),
          wd, recursive = TRUE)
setwd(wd)
t0 <- proc.time()[["elapsed"]]
suppressWarnings(suppressMessages(knitr::knit(a[1], output = tempfile(fileext = ".md"),
                                              quiet = TRUE, envir = new.env(parent = globalenv()))))
cat(sprintf("VIGNETTE %s %.1f s\n", a[1], proc.time()[["elapsed"]] - t0))
cat("COST2 DONE\n")
