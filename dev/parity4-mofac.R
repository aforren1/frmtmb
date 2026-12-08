# brms 2.24.0 on mo(x) * f with a three-level f (brms#1828): its Stan
# code, its data and its simo names, against frmtmb's. No compile.
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(frmtmb); library(brms)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
set.seed(1)
n <- 300
dd <- data.frame(x = sample(0:3, n, TRUE),
                 f = factor(sample(c("a", "b", "c"), n, TRUE)),
                 z = stats::rnorm(n), w = stats::rnorm(n))
dd$y <- stats::rnorm(n)
for (fo in list(y ~ mo(x) * f, y ~ mo(x):f, y ~ f + mo(x):f)) {
  cat("\n=====", deparse(fo), "\n")
  sc <- brms::stancode(fo, data = dd)
  ln <- strsplit(as.character(sc), "\n")[[1]]
  print(grep("Csp|mo\\(|simo|bsp", ln, value = TRUE))
  sd <- brms::standata(fo, data = dd)
  print(names(sd)[grepl("Csp|Ksp|Imo|Xmo|Jmo|con_simo", names(sd))])
  if (!is.null(sd$Csp_1)) print(table(sd$Csp_1))
  if (!is.null(sd$Csp_2)) print(table(sd$Csp_2))
  if (!is.null(sd$Csp_3)) print(table(sd$Csp_3))
  print(table(dd$f))
  dp <- suppressMessages(brms::default_prior(fo, data = dd))
  cat("brms simo:", sort(dp$coef[dp$class == "simo"]), "\n")
  cat("brms bsp:", dp$coef[dp$class == "b" & grepl("mo", dp$coef)], "\n")
  fit <- frm(frmtmb::bf(fo), family = gaussian(), data = dd)
  lp <- fit$frame$linpreds[[1L]]
  cat("frmtmb mo labels:", vapply(lp$mo, `[[`, "", "label"), "\n")
  cat("frmtmb fixef:", rownames(fixef(fit)), "\n")
}
cat("DONE\n")
