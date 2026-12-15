# Reviewer (re-review): brms example 1 (test-se-conv's fit) with the
# default control: what the start check now reports.
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-rev-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb", as.character(packageVersion("frmtmb")),
    find.package("frmtmb"), "\n")
ex <- get("brmsfit_example1", envir = asNamespace("brms"))
d <- as.data.frame(ex$data); attr(d, "terms") <- NULL
w <- character()
fit <- withCallingHandlers(frm(bf(count ~ Trt * Age + mo(Exp) + s(Age) + volume +
                               offset(Age) + (1 + Trt | visit) + arma(visit, patient), sigma ~ Trt),
                            family = student(), data = d),
  warning = function(x) { w <<- c(w, paste(class(x)[1], substr(conditionMessage(x), 1, 300))); invokeRestart("muffleWarning") },
  message = function(x) invokeRestart("muffleMessage"))
ev <- fit$cert$evidence$starts
cat(sprintf("ll %.4f code %d level %s | moved %s gain %s reach %s refit %s | reasons %s\n",
            as.numeric(logLik(fit)), fit$opt$convergence, fit$cert$level, ev$moved,
            format(signif(ev$gain, 4)), ev$reach, ev$refit, paste(names(fit$cert$reasons), collapse = ",")))
cat(paste("  W:", w), sep = "\n")
cat("EX1 DONE\n")
