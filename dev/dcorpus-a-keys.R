# Scratch (lane dcorpus, helper a): fits one case at draw 0 and prints
# its outer keys, estimate, SEs, objective, code and conditions.
#   bash dev/fitcorpus/rscript.sh dev/dcorpus-a-keys.R <case id>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases(a[1])[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
d <- cs$data(cs$seed)
cat("rows", nrow(d), "\n")
t0 <- proc.time()[["elapsed"]]
cap <- fc_capture(cs$fit(d))
cat("seconds", proc.time()[["elapsed"]] - t0, "\n")
fit <- cap$value
cat("warnings:", paste(cap$wcls, collapse = " | "), "\n")
cat("wmsg:", paste(cap$wmsg, collapse = "\n  "), "\n")
cat("messages:", paste(cap$mcls, collapse = " | "), "\n")
cat("mmsg:", paste(cap$mmsg, collapse = "\n  "), "\n")
if (inherits(fit, "error")) {
  cat("ERROR", class(fit), conditionMessage(fit), "\n")
  quit("no")
}
keys <- fc_outer_keys(fit)
p <- as.numeric(fit$opt$par)
se <- tryCatch(suppressWarnings(fc_pkg_se(fit)), error = function(e) NULL)
print(data.frame(key = keys, par = p,
                 se = if (is.null(se)) NA else se[keys]))
cat(sprintf("fn %.10f code %s msg %s\n", fit$obj$fn(p),
            format(fit$opt$convergence), format(fit$opt$message)))
