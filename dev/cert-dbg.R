.libPaths(c("C:/Users/adf44/source/r/wt-cert-lib", "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ex <- get("brmsfit_example1", envir = asNamespace("brms"))
d <- as.data.frame(ex$data); attr(d, "terms") <- NULL
f <- withCallingHandlers(frm(bf(count ~ Trt * Age + mo(Exp) + s(Age) + volume +
                             offset(Age) + (1 + Trt | visit) +
                             arma(visit, patient), sigma ~ Trt),
                          family = student(), data = d),
  warning = function(w) { cat("W:", paste(class(w)[1:2]), "|", paste(frmtmb:::cert_reason(w)), "\n", substr(conditionMessage(w), 1, 300), "\n"); invokeRestart("muffleWarning") },
  message = function(m) { cat("M:", class(m)[1], "\n"); invokeRestart("muffleMessage") })
print(f$cert)
