# Does clmm reach the package's value with a tighter control?
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases("c-cum-ri-a")[[1]]
d <- cs$data(cs$seed)
f <- suppressWarnings(suppressMessages(cs$fit(d)))
cat("frm", -as.numeric(logLik(f)), "\n")
for (ctl in list(ordinal::clmm.control(),
                 ordinal::clmm.control(method = "nlminb"),
                 ordinal::clmm.control(method = "ucminf", gradTol = 1e-10,
                                       innerCtrl = "noWarn"),
                 ordinal::clmm.control(method = "nlminb", gradTol = 1e-10))) {
  m <- ordinal::clmm(factor(y, ordered = TRUE) ~ x + (1 | g), data = d,
                     control = ctl)
  cat(ctl$method, -as.numeric(logLik(m)), "\n")
}
m <- ordinal::clmm(factor(y, ordered = TRUE) ~ x + (1 | g), data = d,
                   nAGQ = -1)
cat("nAGQ -1 (Laplace, exact?)", -as.numeric(logLik(m)), "\n")
