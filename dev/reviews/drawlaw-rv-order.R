# Review of lane drawlaw (option (c)): does the sequential direction law
# depend on the order of its firing ends? (1) Each fit refitted on its
# response times 1 + 2e-15 k, k = 0 to 20: the ends, their order, the
# maps kept, and the new level's widths (4000 draws, seed 1). (2) At
# k = 0, the law built with the ends in every other order (the cached
# verdict's stat permuted), with the same widths.
# Usage: Rscript drawlaw-rv-order.R <lib> <id> [...]
args <- commandArgs(TRUE)
.libPaths(c(args[1], "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
setwd("C:/Users/adf44/source/r/frmtmb-wt-drawlaw")
cat("lib:", dirname(find.package("frmtmb")), "\n")
source("dev/drawlaw-cases.R")
q <- function(expr) suppressMessages(suppressWarnings(expr))
w <- function(p, a) unname(diff(stats::quantile(p, c(a / 2, 1 - a / 2))))
perms <- function(n) {
  if (n <= 1) return(list(seq_len(n)))
  out <- list()
  for (i in seq_len(n)) for (r in perms(n - 1)) {
    rest <- setdiff(seq_len(n), i)
    out[[length(out) + 1L]] <- c(i, rest[r])
  }
  out
}
nw <- function(fit, nd) {
  set.seed(1)
  p <- q(predict(fit, newdata = nd, allow_new_levels = TRUE, ndraws = 4000,
                 summary = FALSE))[, 1]
  c(w(p, 0.1), w(p, 0.02))
}
for (id in args[-1]) {
  cs <- q(dl_case(id))
  d <- cs$d
  yv <- if (grepl("^slp", id)) "Reaction" else "y"
  fo <- if (grepl("^slp", id)) bf(Reaction ~ Days + (Days | Subject)) else
    bf(y ~ x + (1 + x | g))
  for (k in 0:20) {
    dk <- d
    dk[[yv]] <- dk[[yv]] * (1 + 2e-15 * k)
    fit <- q(frm(fo, data = dk))
    ww <- nw(fit, cs$nd)
    chk <- fit$cache[["draw_check"]]
    dl <- fit$cache[["draw_dir_law"]]
    e <- chk$ends
    cat(sprintf("%s k %2d wo %s ends %s | maps %s | w90 %.3f w98 %.3f | ll %.10f\n",
                id, k, isTRUE(chk$warn_only),
                if (NROW(e)) paste(sprintf("%d%+d:%.4f", e$pos, e$side,
                                           e$stat)[order(-e$stat)],
                                   collapse = ";") else "-",
                if (is.list(dl)) paste(vapply(dl, function(m)
                  sprintf("%+d", m$side), ""), collapse = "") else "-",
                ww[1], ww[2], -fit$opt$objective))
    if (k == 0L && NROW(e) > 1L && isTRUE(chk$warn_only)) {
      for (pp in perms(NROW(e))) {
        c2 <- chk
        # order(-stat) gives pp
        c2$ends$stat[pp] <- rev(seq_len(NROW(e))) * 1000
        assign("draw_check", c2, envir = fit$cache)
        rm("draw_dir_law", envir = fit$cache)
        ww2 <- nw(fit, cs$nd)
        dl2 <- fit$cache[["draw_dir_law"]]
        cat(sprintf("%s order %s | maps %s | w90 %.3f w98 %.3f\n", id,
                    paste(sprintf("%d%+d", e$pos[pp], e$side[pp]),
                          collapse = ">"),
                    if (is.list(dl2)) length(dl2) else "-", ww2[1], ww2[2]))
      }
      assign("draw_check", chk, envir = fit$cache)
    }
  }
}
cat("DONE\n")
