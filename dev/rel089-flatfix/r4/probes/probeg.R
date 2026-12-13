`%||%` <- function(x, y) if (is.null(x)) y else x
.libPaths(c(Sys.getenv("PROBE_LIB"), "C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
set.seed(5)
d <- data.frame(x = round(stats::runif(60, 0, 6), 1),
                f = factor(rep(c("a", "b", "c"), length.out = 60)))
set.seed(31)
d$y2 <- 1 + cos(d$x) * (d$f == "a") + stats::rnorm(60, 0, 0.4)
set.seed(41)
d$ys <- 1 + 0.5 * d$x + stats::rnorm(60, 0, 0.2)
fo <- mvbf(bf(ys ~ gp(x, k = 6, c = 5/4) + gp(x, k = 6, c = 1.25)),
           bf(y2 ~ gp(x, k = 6))) + set_rescor(FALSE)
fit <- suppressWarnings(suppressMessages(frm(fo, data = d)))
for (bk in fit$frame$re_blocks) {
  key <- ns$gp_block_lp(bk, fit$frame)
  cat("group_name:", bk$group_name %||% "NULL", "| term_label:", bk$term_label %||% "NULL",
      "| lp:", key, "| resp:", fit$frame$linpreds[[key]]$resp %||% "NULL",
      "| outer:", ns$gp_block_outer(fit, bk), "\n")
}
on <- ns$outer_par_names(fit); nm <- ns$cert_flat_names(fit)
print(rbind(on, nm))
