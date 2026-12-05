# Lane ordbeta, probe 11: what resolve_prior_input() gives for priors on
# kappa and xi, and which linpred fields carry group-level terms and
# offsets. Output: dev/ordbeta-out/probe11.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
set.seed(1)
n <- 200
d <- data.frame(x = rnorm(n), g = factor(rep(1:10, 20)), off = runif(n))
d$y <- c(0, 0.5, runif(n - 2, 0.05, 0.95))
fit <- frm(bf(y ~ x, kappa ~ 1 + x + (1 | g) + offset(off)),
           family = ordbeta(), data = d)
lp <- fit$frame$linpreds[["y.kappa"]]
cat("kappa linpred fields:", names(lp), "\n")
cat("par", lp$par, "idx", lp$idx, "Z dim", dim(lp$Z), "offset",
    length(lp$offset), "\n")
lpx <- fit$frame$linpreds[["y.xi"]]
cat("xi par", lpx$par, "idx", lpx$idx, "Z", is.null(lpx$Z), dim(lpx$Z), "\n")
for (pr in list(set_prior("normal(1, 0.5)", class = "kappa"),
                set_prior("normal(1, 0.5)", class = "Intercept", dpar = "kappa"),
                set_prior("normal(0, 1)", class = "b", coef = "x", dpar = "kappa"),
                set_prior("normal(0, 1)", class = "xi"),
                set_prior("", class = "b", dpar = "kappa"),
                set_prior("normal(0, 1)", class = "sd", dpar = "kappa"))) {
  f2 <- tryCatch(frm(bf(y ~ x), family = ordbeta(), data = d, prior = pr,
                     dry_run = "frame"), error = function(e) e)
  ff <- if (grepl("kappa ~|dpar = \"kappa\"", deparse(pr)[1])) NULL
  ent <- tryCatch({
    f3 <- frm(bf(y ~ x, kappa ~ 1 + x), family = ordbeta(), data = d,
              prior = pr)
    frmtmb:::resolve_prior_input(list(frame = f3$frame, spec = f3$spec),
                                 f3$prior)$entries
  }, error = function(e) conditionMessage(e))
  cat("\n== prior:", format(pr$prior), pr$class, pr$coef, pr$dpar, "\n")
  if (is.character(ent)) cat(" ", ent, "\n") else
    for (e in ent) cat("  comp", e$comp, "idx", e$idx, "names",
                       paste(names(e), collapse = ","), "kind",
                       e$dist$kind %||% "?", "\n")
}
cat("DONE\n")
