# Lane smallsilent, item 6128: what anova()'s same-data check reads, on
# pairs that differ in an addition term and on controls with the same
# data.
#   Rscript dev/smallsilent-anova.R <base|lane>
arm <- commandArgs(TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "lane")) {
  libs <- c("C:/Users/adf44/source/r/wt-smallsilent-lib", libs)
}
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "lib", dirname(find.package("frmtmb")), "\n")
try_s <- function(e) {
  r <- tryCatch(withCallingHandlers({force(e); "ran"},
                  warning = function(w) invokeRestart("muffleWarning"),
                  message = function(m) invokeRestart("muffleMessage")),
                error = function(err) paste("ERROR:",
                  substr(gsub("\n", " ", conditionMessage(err)), 1, 110)))
  r
}
q <- function(...) suppressWarnings(suppressMessages(frm(...)))
say <- function(lab, want, e) {
  cat(sprintf("%-44s want %-6s %s\n", lab, want, try_s(e)))
}
set.seed(11)
n <- 80
d <- data.frame(x = rnorm(n), z = rnorm(n))
d$y <- d$x + rnorm(n)
d$c1 <- ifelse(d$y > 1, "right", "none")
d$c2 <- "none"
d$ci <- ifelse(d$y < -1, "interval", "none")
d$ya <- d$y + 0.5
d$yb <- d$y + 0.7
d$w <- runif(n, 0.5, 2)
d$one <- 1
d$s <- runif(n, 0.5, 1.5)
d$nt <- 10L
d$k <- rbinom(n, 10, plogis(0.3 * d$x))
d$keep <- d$x > -1.5
d$keep2 <- d$x < 1.5
perm <- sample(n)
say("cens(c1) vs cens(c2)", "refuse",
    anova(q(y | cens(c1) ~ 1, data = d), q(y | cens(c2) ~ x, data = d)))
say("cens(c2), all none, vs no cens()", "ran",
    anova(q(y | cens(c2) ~ 1, data = d), q(y ~ x, data = d)))
say("cens(c1) ~ 1 vs cens(c1) ~ x", "ran",
    anova(q(y | cens(c1) ~ 1, data = d), q(y | cens(c1) ~ x, data = d)))
say("cens(c1) vs cens(c1) on shuffled rows", "ran",
    anova(q(y | cens(c1) ~ 1, data = d),
          q(y | cens(c1) ~ x, data = d[perm, ])))
say("cens(c1) vs no cens()", "refuse",
    anova(q(y | cens(c1) ~ 1, data = d), q(y ~ x, data = d)))
say("cens(ci, ya) vs cens(ci, yb)", "refuse",
    anova(q(y | cens(ci, ya) ~ 1, data = d),
          q(y | cens(ci, yb) ~ x, data = d)))
say("cens(ci, ya) vs cens(ci, ya)", "ran",
    anova(q(y | cens(ci, ya) ~ 1, data = d),
          q(y | cens(ci, ya) ~ x, data = d)))
say("weights(w) vs none", "refuse",
    anova(q(y | weights(w) ~ 1, data = d), q(y ~ x, data = d)))
say("weights(one) vs none", "ran",
    anova(q(y | weights(one) ~ 1, data = d), q(y ~ x, data = d)))
say("weights(w) ~ 1 vs weights(w) ~ x", "ran",
    anova(q(y | weights(w) ~ 1, data = d), q(y | weights(w) ~ x, data = d)))
say("se(s) vs none", "ran",
    anova(q(y | se(s) ~ 1, data = d), q(y ~ x, data = d)))
say("trunc(lb = -5) vs none", "ran",
    anova(q(y | trunc(lb = -5) ~ 1, data = d), q(y ~ x, data = d)))
say("trials(nt) vs trials(10)", "ran",
    anova(q(k | trials(nt) ~ 1, family = binomial(), data = d),
          q(k | trials(10) ~ x, family = binomial(), data = d)))
dm <- d
dm$y[1:5] <- NA
say("y | mi() ~ x vs y | mi() ~ x + z", "ran",
    anova(q(bf(y | mi() ~ x), data = dm), q(bf(y | mi() ~ x + z), data = dm)))
say("mvbf subset(keep) vs subset(keep2)", "refuse",
    anova(q(mvbf(bf(y | subset(keep) ~ 1), bf(z ~ 1)), data = d),
          q(mvbf(bf(y | subset(keep2) ~ x), bf(z ~ 1)), data = d)))
say("mvbf subset(keep) vs subset(keep)", "ran",
    anova(q(mvbf(bf(y | subset(keep) ~ 1), bf(z ~ 1)), data = d),
          q(mvbf(bf(y | subset(keep) ~ x), bf(z ~ 1)), data = d)))
say("mvbf cens(c1) on y vs cens(c2) on y", "refuse",
    anova(q(mvbf(bf(y | cens(c1) ~ 1), bf(z ~ 1)), data = d),
          q(mvbf(bf(y | cens(c2) ~ x), bf(z ~ 1)), data = d)))
say("mvbf subset(keep) + cens(c1) vs + cens(c2)", "refuse",
    anova(q(mvbf(bf(y | subset(keep) + cens(c1) ~ 1), bf(z ~ 1)), data = d),
          q(mvbf(bf(y | subset(keep) + cens(c2) ~ x), bf(z ~ 1)),
            data = d)))
cat("done\n")
