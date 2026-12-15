# Reviewer (narrow check): cert_named_live() after the punch list. p7's
# nested fit, nested collectors, and the stack after errors (a stop
# inside a collector, a frm() that fails inside one, check_se = "error").
# Usage: Rscript dev/certlow-rev-p7b.R rev
.libPaths(c("C:/Users/adf44/source/r/wt-certlow-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
depth <- function() length(ns$cert_live$stack)
set.seed(1)
d <- data.frame(x = rnorm(60))
d$y <- 1 + 0.5 * d$x + rnorm(60, sd = 0.3)
fo <- bf(y ~ a + exp(b), a ~ 1 + x, b ~ 1, nl = TRUE)
show <- function(lab, f) cat(sprintf("%-8s level %-12s reasons %s\n", lab, f$cert$level,
                                     paste(names(f$cert$reasons), collapse = ";")))
f0 <- suppressWarnings(frm(fo, data = d, family = gaussian()))
show("alone", f0)
on <- ns$outer_par_names(f0)
got <- suppressWarnings(ns$cert_collect({
  ns$cert_signal("outer verdict", "boundary", pars = on)
  frm(fo, data = d, family = gaussian())
}))
show("nested", got$value)
cat("depth after nested fit:", depth(), "\n")
inner <- suppressWarnings(ns$cert_collect({
  ns$cert_signal("outer", "boundary", pars = "A")
  ns$cert_collect({
    ns$cert_signal("inner", "boundary", pars = "B")
    ns$cert_named_live()
  })$value
}))
cat("inner collector reads:", inner$value, "\n")
r1 <- tryCatch(suppressWarnings(ns$cert_collect({
  ns$cert_signal("v", "boundary", pars = "A"); stop("boom") })), error = function(e) "err")
cat("after stop inside a collector:", r1, "depth", depth(), "\n")
r2 <- tryCatch(suppressWarnings(ns$cert_collect(frm(y ~ nosuch, data = d))), error = function(e) "err")
cat("after a failing frm() inside a collector:", r2, "depth", depth(), "\n")
r3 <- tryCatch(suppressWarnings(frm(fo, data = d, control = frmtmb_control(check_se = "error"))),
               error = function(e) paste("err:", class(e)[1]))
cat("check_se = error:", if (is.character(r3)) r3 else "no error", "depth", depth(), "\n")
r4 <- tryCatch(suppressWarnings(ns$cert_collect(ns$cert_collect(stop("deep")))), error = function(e) "err")
cat("after a stop two collectors deep:", r4, "depth", depth(), "\n")
cat("REV-P7B DONE\n")
