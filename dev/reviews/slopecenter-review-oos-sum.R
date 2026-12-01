# Summary of slopecenter-review-oos.R: short = more than 1e-3 below the
# reference (max of lme4 and the centered frmtmb twin, and every arm of
# both libraries), silent = short with no warning.
b <- read.delim("dev/reviews/slopecenter-review-oos-before.tsv",
                strip.white = TRUE, colClasses = "character")
a <- read.delim("dev/reviews/slopecenter-review-oos-after.tsv",
                strip.white = TRUE, colClasses = "character")
num <- c("llD", "llF", "llT", "llZ", "llL", "nwD", "nwF", "tD", "tF")
for (v in num) { b[[v]] <- as.numeric(b[[v]]); a[[v]] <- as.numeric(a[[v]]) }
k <- paste(a$design, a$seed)
b <- b[match(k, paste(b$design, b$seed)), ]
ref <- pmax(a$llZ, a$llL, b$llZ, b$llL, a$llD, b$llD, a$llF, a$llT, b$llT,
            na.rm = TRUE)
refext <- pmax(a$llZ, a$llL, b$llL, na.rm = TRUE)
cat("max(arm) - max(lme4, twin):", signif(max(ref - refext), 3), "\n")
sh <- function(ll, i = seq_along(ref)) ref[i] - ll
tab <- do.call(rbind, lapply(split(seq_len(nrow(a)), a$design), function(i) {
  data.frame(design = a$design[i[1]], n = length(i),
             engB = sum(b$auto[i] == "TRUE"), engA = sum(a$auto[i] == "TRUE"),
             shF = sum(sh(a$llF[i], i) > 1e-3),
             shD_b = sum(sh(b$llD[i], i) > 1e-3),
             silD_b = sum(sh(b$llD[i], i) > 1e-3 & b$nwD[i] == 0),
             maxD_b = signif(max(sh(b$llD[i], i)), 3),
             shD_a = sum(sh(a$llD[i], i) > 1e-3),
             silD_a = sum(sh(a$llD[i], i) > 1e-3 & a$nwD[i] == 0),
             maxD_a = signif(max(sh(a$llD[i], i)), 3),
             shT_b = sum(sh(b$llT[i], i) > 1e-3), shT_a = sum(sh(a$llT[i], i) > 1e-3),
             falseD_b = sum(sh(b$llD[i], i) <= 1e-3 & b$nwD[i] > 0),
             falseD_a = sum(sh(a$llD[i], i) <= 1e-3 & a$nwD[i] > 0),
             silF_b = sum(sh(b$llF[i], i) > 1e-3 & b$nwF[i] == 0),
             silF_a = sum(sh(a$llF[i], i) > 1e-3 & a$nwF[i] == 0),
             tDF_b = signif(median(b$tD[i] / b$tF[i]), 3),
             tDF_a = signif(median(a$tD[i] / a$tF[i]), 3))
}))
print(tab, row.names = FALSE)
cat("TOTAL n", nrow(a), "; D short before", sum(sh(b$llD) > 1e-3),
    "after", sum(sh(a$llD) > 1e-3), "; silent before",
    sum(sh(b$llD) > 1e-3 & b$nwD == 0), "after",
    sum(sh(a$llD) > 1e-3 & a$nwD == 0), "; false warn before",
    sum(sh(b$llD) <= 1e-3 & b$nwD > 0), "after",
    sum(sh(a$llD) <= 1e-3 & a$nwD > 0),
    "; F silent short before", sum(sh(b$llF) > 1e-3 & b$nwF == 0),
    "after", sum(sh(a$llF) > 1e-3 & a$nwF == 0), "\n")
cat("\nwarnings of D after, where at the maximum:\n")
i <- which(sh(a$llD) <= 1e-3 & a$nwD > 0)
for (j in i) cat(a$design[j], a$seed[j], ":", a$wD[j], "\n")
cat("\nshort D after:\n")
i <- which(sh(a$llD) > 1e-3)
for (j in i) cat(a$design[j], a$seed[j], signif(sh(a$llD[j], j), 3), ":", a$wD[j], "\n")
cat("\nF short with no warning after but warned before:\n")
i <- which(sh(a$llF) > 1e-3 & a$nwF == 0 & b$nwF > 0)
for (j in i) cat(a$design[j], a$seed[j], signif(sh(a$llF[j], j), 3),
                 "before:", b$wF[j], "\n")
cat("\nF short, warnings after vs before (counts):",
    sum(a$nwF[sh(a$llF) > 1e-3]), "vs", sum(b$nwF[sh(b$llF) > 1e-3]), "\n")
