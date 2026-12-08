# Lane seremeas: the fixture of test-se-axis.R's short-stop test, outside
# testthat, printing the stop and every condition of fit and fitted().
#   Rscript dev/seremeas-dbg-short.R <base|lane> <seed> <ks> <f_effect>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-seremeas/tests/testthat/test-se-axis.R")
i <- grep("^cum5_data <- function", src)
j <- i + which(src[(i + 1):length(src)] == "}")[1]
eval(parse(text = src[i:j]))
for (k in eval(parse(text = a[3]))) {
  w <- character(0)
  fit <- withCallingHandlers(frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g),
                                 data = cum5_data(as.integer(a[2]), k, a[4] == "1"),
                                 family = cumulative(), REML = TRUE),
    warning = function(x) { w <<- c(w, paste("FIT W:", substr(conditionMessage(x), 1, 120))); invokeRestart("muffleWarning") },
    message = function(x) { w <<- c(w, paste("FIT M:", substr(conditionMessage(x), 1, 120))); invokeRestart("muffleMessage") })
  fi <- withCallingHandlers(fitted(fit),
    warning = function(x) { w <<- c(w, paste("FITTED W:", substr(conditionMessage(x), 1, 160))); invokeRestart("muffleWarning") })
  s <- frmtmb:::sdr_of(fit)
  cat(sprintf("k %d: code %d theta %.4g lost [%s] fitted NaN %d\n", k, fit$opt$convergence,
              fit$estimates$theta[1], paste(names(s$se_lost), s$se_lost, collapse = ","),
              sum(is.nan(fi[, "Est.Error", ]))))
  cat(paste0("   ", w), sep = "\n")
}
