# the mixture of probe15/16: certificate, records, flat reading, the held
# set, the lost reasons and the summary's clauses, on the scratch build
`%||%` <- function(x, y) if (is.null(x)) y else x
.libPaths(c(Sys.getenv("PROBE_LIB"), "C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "| La:", La_library(), "\n")
set.seed(20261005 + 31)
n <- 400
x <- rnorm(n)
invisible(list(rnorm(n), sample(c("a", "b"), n, TRUE), rbinom(n, 1, 0.4),
               rlogis(n), runif(n), runif(n, 0.5, 2)))
cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
w <- character(0)
fit <- withCallingHandlers(frm(bf(y ~ x), family = mixture(cumulative("probit"), sratio("cloglog"), acat()), data = d),
  warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
  message = function(m) { w <<- c(w, conditionMessage(m)); invokeRestart("muffleMessage") })
for (x in w) cat("FIT:", substr(gsub("\\s+", " ", x), 1, 400), "\n")
ce <- fit$cert
cat("level", ce$level, "| se", ce$evidence$se, "| flat", format(ce$evidence$flat$flat), "ratio", signif(ce$evidence$flat$ratio %||% NA, 4), "se_first", format(ce$evidence$flat$se_first), "\n")
for (r in names(ce$reasons)) cat("record", r, ce$reasons[[r]]$level, "pars:", paste(ce$reasons[[r]]$pars, collapse = ", "), "\n")
lab <- ns$cert_flat_names(fit)
cat("held now:", paste(lab[ns$cert_flat_explained(fit)], collapse = ", "), "\n")
cat("free now:", paste(lab[-ns$cert_flat_explained(fit)], collapse = ", "), "\n")
sdr <- ns$sdr_of(fit)
cat("se_lost:", paste(names(sdr$se_lost), sdr$se_lost, sep = "=", collapse = ", "), "\n")
s <- withCallingHandlers(summary(fit), warning = function(x) { cat("SUMMARY WARN:", substr(gsub("\\s+", " ", conditionMessage(x)), 1, 600), "\n"); invokeRestart("muffleWarning") })
for (cl in s$se_lost) cat("CLAUSE:", substr(cl, 1, 400), "\n")
p <- tryCatch(suppressWarnings(fitted(fit)[1:3, , 1]), error = function(e) conditionMessage(e))
cat("fitted rows 1-3:\n"); print(p)
cat("PM DONE\n")
