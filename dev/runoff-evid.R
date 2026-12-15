# Does the certificate's evidence line name the run-off parameters the
# sdreport names? thres() probit fixture of the tests, draw 0.
.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "brms", as.character(packageVersion("brms")), "\n")
set.seed(3)
x0 <- rnorm(200)
y <- cut(x0 + rnorm(200), c(-Inf, -0.5, 0.5, Inf), labels = FALSE)
d <- data.frame(y = y, x = x0)
ns <- asNamespace("frmtmb")
trace("cert_evidence", where = ns, print = FALSE, tracer = quote({
  cat("at cert_evidence: cache sdr", !is.null(fit$cache$sdr), "lost:",
      paste(names(fit$cache$sdr$se_lost), fit$cache$sdr$se_lost), "| an lost:",
      paste(names(fit$cache$se_fit_an$lost), fit$cache$se_fit_an$lost),
      "| runoff named:", fit$cache$se_runoff_named, "\n")
}))
fit <- suppressWarnings(frm(y | thres(4) ~ x, data = d, family = cumulative("probit")))
cat("evidence:", paste(names(fit$cert$evidence$se_lost), fit$cert$evidence$se_lost), "\n")
cat("sdr_of:", paste(names(frmtmb:::sdr_of(fit)$se_lost), frmtmb:::sdr_of(fit)$se_lost), "\n")
cat("fit_cert:", paste(names(frmtmb:::fit_cert(fit)$evidence$se_lost), frmtmb:::fit_cert(fit)$evidence$se_lost), "\n")
