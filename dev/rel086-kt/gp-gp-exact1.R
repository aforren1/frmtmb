# Lane gp, 4991: one fit per process of dev/gpselimit-exact.R's rep 3
# seed 2 (dev/gpselimit-exact2.R's order: the standard errors read first),
# so that a run over many processes shows the verdict on each core type
# (dev/rtmb-pitfalls.md, item 21). Args: arm (base|lane) tag [rep] [seed]
args <- commandArgs(TRUE)
arm <- args[1]; tag <- args[2]
rep <- if (length(args) > 2) as.numeric(args[3]) else 3
seed <- if (length(args) > 3) as.integer(args[4]) else 2L
libs <- c("C:/Users/adf44/source/r/rellib-r24",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/rellib-r25", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
grab <- function(expr) {
  wc <- character(0); mc <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    wc <<- c(wc, class(e)[1]); invokeRestart("muffleWarning")
  }, message = function(e) {
    mc <<- c(mc, class(e)[1]); invokeRestart("muffleMessage")
  })
  list(v = v, w = wc, m = mc)
}
set.seed(7700 + 10 * rep + seed)
xs <- sort(runif(40, 0, 10))
u <- rnorm(40)
x <- rep(xs, each = rep)
y <- rep(u, each = rep) + 0.3 * rnorm(40 * rep)
q <- grab(frm(bf(y ~ gp(x)), data = data.frame(x = x, y = y), family = gaussian()))
fit <- q$v
s <- grab(summary(fit))
se <- sqrt(diag(vcov(fit, full = TRUE)))
lost <- fit$cache$sdr$se_lost %||% fit$cache$se_fit_an$lost
th <- fit$estimates$theta
cat(sprintf(paste("EX1 %s %s rep %g seed %d | ll %.9f ls %.6g sd %.6g | se %s |",
                  "tier %s | lost [%s] | kind [%s] | fit w [%s] m [%s] | summary w [%s]\n"),
            arm, tag, rep, seed, as.numeric(logLik(fit)), exp(th[2]), exp(th[1]),
            paste(format(utils::tail(se, 2), digits = 3), collapse = ","),
            format(fit$cache$se_fit_an$tier %||% NA),
            paste(paste0(names(lost), "=", lost), collapse = ","),
            paste(paste0(names(fit$cache$se_boundary_kind), "=",
                         fit$cache$se_boundary_kind), collapse = ","),
            paste(unique(q$w), collapse = ";"), paste(unique(q$m), collapse = ";"),
            paste(unique(s$w), collapse = ";")))
