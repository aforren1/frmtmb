# Lane certlow item 4: the off fit of test-fit-restart.R's "a fit on a
# ridge beyond a band" (binomial Vm * xp / (K + xp), nl_starts = FALSE),
# seeds 9001 and 9002, 20 ulp draws of xp each. Per fit: level, the
# reasons with their pars.
# Usage: Rscript dev/certlow-p4.R <before|after> [ndraw]
source("dev/certlow-head.R")
bf <- frmtmb::bf
a <- commandArgs(trailingOnly = TRUE)
ndraw <- if (length(a) >= 2) as.integer(a[[2]]) else 20L
fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
ctl <- frmtmb_control(nl_starts = FALSE)
tab <- list()
for (seed in c(9001, 9002)) {
  set.seed(seed)
  xp <- runif(200, 0.1, 5)
  d0 <- data.frame(xp = xp, nt = 10L)
  d0$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
  for (k in seq_len(ndraw) - 1L) {
    d <- d0
    d$xp <- d0$xp * (1 + 2e-15 * k)
    f <- suppressMessages(suppressWarnings(
      frm(fm, family = binomial(), data = d, control = ctl)))
    rs <- f$cert$reasons
    desc <- paste(vapply(names(rs), function(r) {
      paste0(r, "[", paste(rs[[r]]$pars, collapse = ","), "]")
    }, ""), collapse = " ")
    cat(sprintf("seed %d k %2d level %-12s %s\n", seed, k, f$cert$level, desc))
    tab[[length(tab) + 1]] <- data.frame(
      seed = seed, level = f$cert$level,
      lim = "nl_limit" %in% names(rs),
      limpars = "nl_limit" %in% names(rs) && length(rs$nl_limit$pars) > 0,
      flat = any(c("nl_flat", "flat") %in% names(rs)))
  }
}
o <- do.call(rbind, tab)
for (s in unique(o$seed)) {
  z <- o[o$seed == s, ]
  cat(sprintf("SUMMARY seed %d: nl_limit %d/%d, with pars %d, flat verdict %d, levels %s\n",
              s, sum(z$lim), nrow(z), sum(z$limpars), sum(z$flat),
              paste(names(table(z$level)), table(z$level), sep = "=", collapse = " ")))
}
cat("P4 DONE\n")
