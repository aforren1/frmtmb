# Reviewer of lane smallsilent, item 6128: anova() pairs beyond the
# lane's: same data spelled differently (must run) and other data
# (should refuse, or is recorded as compared).
#   Rscript smallsilent-rv-anova.R <lane|base>
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "lib", dirname(find.package("frmtmb")), "\n")
nw <- 0L
try_s <- function(e) {
  tryCatch(withCallingHandlers({force(e); "ran"},
    warning = function(w) {
      nw <<- nw + 1L
      cat("   warning:", substr(conditionMessage(w), 1, 100), "\n")
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage")),
    error = function(err) paste("ERROR:",
      substr(gsub("\n", " ", conditionMessage(err)), 1, 120)))
}
q <- function(...) suppressWarnings(suppressMessages(frm(...)))
say <- function(lab, want, e) cat(sprintf("%-52s want %-6s %s\n", lab, want,
                                          try_s(e)))
set.seed(12)
n <- 90
d <- data.frame(x = rnorm(n), z = rnorm(n), o = runif(n))
d$y <- d$x + rnorm(n)
d$c_chr <- ifelse(d$y > 1, "right", ifelse(d$y < -1.5, "left", "none"))
d$c_num <- ifelse(d$y > 1, 1, ifelse(d$y < -1.5, -1, 0))
d$c_fac <- factor(d$c_chr)
d$c_pre <- substr(d$c_chr, 1, 1)
d$rc_lgl <- d$y > 1
d$rc_chr <- ifelse(d$y > 1, "right", "none")
d$ci <- ifelse(d$y < -1, "interval", "none")
d$ci_num <- ifelse(d$y < -1, 2, 0)
d$ya <- d$y + 0.5
d$ya_na <- ifelse(d$ci == "interval", d$ya, NA)
d$ya_junk <- ifelse(d$ci == "interval", d$ya, 999)
d$w <- runif(n, 0.5, 2)
d$w2 <- 2 * d$w
d$wi <- sample(1:3, n, TRUE)
d$wd <- as.numeric(d$wi)
d$one <- 1L
d$k <- rbinom(n, 10, plogis(0.3 * d$x))
d$nt <- 10L
d$nt2 <- 12L
d$keep <- d$x > -1.5
cat("-- same data, spelled differently: must run --\n")
say("cens chr vs cens num codes", "ran",
    anova(q(y | cens(c_chr) ~ 1, data = d), q(y | cens(c_num) ~ x, data = d)))
say("cens chr vs cens factor", "ran",
    anova(q(y | cens(c_chr) ~ 1, data = d), q(y | cens(c_fac) ~ x, data = d)))
say("cens chr vs cens prefixes", "ran",
    anova(q(y | cens(c_chr) ~ 1, data = d), q(y | cens(c_pre) ~ x, data = d)))
say("cens(right chr) vs cens(logical)", "ran",
    anova(q(y | cens(rc_chr) ~ 1, data = d), q(y | cens(rc_lgl) ~ x, data = d)))
say("cens(ci, ya) vs cens(ci_num, ya_na)", "ran",
    anova(q(y | cens(ci, ya) ~ 1, data = d),
          q(y | cens(ci_num, ya_na) ~ x, data = d)))
say("cens(ci, ya) vs cens(ci, ya_junk) (y2 off-interval)", "ran",
    anova(q(y | cens(ci, ya) ~ 1, data = d),
          q(y | cens(ci, ya_junk) ~ x, data = d)))
say("weights(wi) integer vs weights(wd) double", "ran",
    anova(q(y | weights(wi) ~ 1, data = d), q(y | weights(wd) ~ x, data = d)))
say("weights(w, scale=T) vs weights(w2, scale=T)", "ran",
    anova(q(y | weights(w, scale = TRUE) ~ 1, data = d),
          q(y | weights(w2, scale = TRUE) ~ x, data = d)))
say("weights(one) integer 1 vs none", "ran",
    anova(q(y | weights(one) ~ 1, data = d), q(y ~ x, data = d)))
say("cens + weights, rows reversed", "ran",
    anova(q(y | cens(c_chr) + weights(w) ~ 1, data = d),
          q(y | cens(c_chr) + weights(w) ~ x, data = d[rev(seq_len(n)), ])))
say("cens(c) all none vs cens(c) all none + interval y2", "ran",
    anova(q(y | cens(c2) ~ 1, data = transform(d, c2 = "none")),
          q(y | cens(c2, ya) ~ x, data = transform(d, c2 = "none"))))
say("gaussian vs student of same y, same cens", "ran",
    anova(q(y | cens(c_chr) ~ 1, data = d),
          q(y | cens(c_chr) ~ x, family = student(), data = d)))
dm <- d
dm$y[1:6] <- NA
say("mi(): y | mi() + weights(w), x vs x + z", "ran",
    anova(q(bf(y | mi() + weights(w) ~ x), data = dm),
          q(bf(y | mi() + weights(w) ~ x + z), data = dm)))
cat("-- other data or other weighting: refuse --\n")
say("weights(w) vs weights(w, scale = TRUE)", "refuse",
    anova(q(y | weights(w) ~ 1, data = d),
          q(y | weights(w, scale = TRUE) ~ x, data = d)))
say("weights(w) vs weights(w2)", "refuse",
    anova(q(y | weights(w) ~ 1, data = d), q(y | weights(w2) ~ x, data = d)))
say("cens(c_chr) left/right vs cens(rc_chr) right only", "refuse",
    anova(q(y | cens(c_chr) ~ 1, data = d), q(y | cens(rc_chr) ~ x, data = d)))
say("mvbf: weights on y in one fit only", "refuse",
    anova(q(mvbf(bf(y | weights(w) ~ 1), bf(z ~ 1)), data = d),
          q(mvbf(bf(y ~ x), bf(z ~ 1)), data = d)))
say("mvbf: cens on z in one fit only", "refuse",
    anova(q(mvbf(bf(y ~ 1), bf(z | cens(rc_chr) ~ 1)), data = d),
          q(mvbf(bf(y ~ x), bf(z ~ 1)), data = d)))
cat("-- other model of the same data: compare (record) --\n")
say("offset(o) vs none", "ran",
    anova(q(y ~ 1 + offset(o), data = d), q(y ~ x, data = d)))
say("trunc(lb = -6) vs trunc(lb = -5)", "ran",
    anova(q(y | trunc(lb = -6) ~ 1, data = d),
          q(y | trunc(lb = -5) ~ x, data = d)))
say("trials(nt) vs trials(nt2), same k", "ran?",
    anova(q(k | trials(nt) ~ 1, family = binomial(), data = d),
          q(k | trials(nt2) ~ x, family = binomial(), data = d)))
cat("warnings", nw, "\n")
cat("done\n")
