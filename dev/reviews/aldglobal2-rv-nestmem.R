# Reviewer of lane aldglobal2: a quantile_elf() model with two nested
# grouping factors is now routed to nested quadrature by default. The
# nested rule refuses at fit time above frmtmb_control(quad_max_gb = 4).
# Read the predicted memory with a tiny limit (no tape is built), then
# fit with the default at a size the prediction puts below 4 GB only
# when it is small.
#   Rscript dev/reviews/aldglobal2-rv-nestmem.R <base|lane> <n list>
a <- commandArgs(TRUE)
lib_arg <- a[1]
ns_ <- eval(parse(text = a[2]))
setwd("C:/Users/adf44/source/r/frmtmb-wt-aldglobal2")
source("dev/aldglobal2-common.R")
for (n in ns_) {
  set.seed(20261210)
  G <- n / 10
  d <- data.frame(x = rnorm(n), g = factor(rep(seq_len(G), each = 10)),
                  k = factor(rep(1:2, length.out = n)))
  d$y <- 1 + 0.5 * d$x + rnorm(G, 0, 0.7)[d$g] + rnorm(n)
  fo <- bf(y ~ x + (1 | g / k), quantile = 0.5)
  r <- cap(frm(fo, family = quantile_elf(), data = d,
               control = frmtmb_control(quad_max_gb = 1e-4)))
  msg <- if (inherits(r$v, "error")) conditionMessage(r$v) else "no error"
  gb <- regmatches(msg, regexpr("about [0-9.e+-]+ GB", msg))
  cat(sprintf("NESTMEM %s n %d | tiny limit: %s | %s\n", lib_arg, n,
              if (inherits(r$v, "error")) "refused" else
                sprintf("fit quad %s", isTRUE(r$v$quadrature)),
              if (length(gb)) gb else substr(gsub("\\s+", " ", msg), 1, 200)))
}
cat("DONE\n")
