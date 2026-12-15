# Lane certlow item 6: the corpus draws whose level moved from "se" to
# "undetermined" on the item-6 build, with the SEs they lost and whether
# the reference has those SEs finite (se_lost_wrong) or not
# (se_lost_right).
source("dev/certlow-corpus/lib.R")
a <- fc_read_tsv("dev/certlow-join-after/results.tsv")
b <- fc_read_tsv("dev/certlow-join-after6/results.tsv")
key <- function(x) paste(x$id, x$k)
m <- match(key(b), key(a))
nz <- function(x) ifelse(is.na(x), "", as.character(x))
ch <- nz(a$wcls[m]) != nz(b$wcls)
cat("draws whose warning classes changed:", sum(ch), "\n")
print(b[ch, c("id", "k", "outcome", "se_scored", "se_lost", "se_lost_wrong",
              "se_lost_right", "se_keys_scored", "ref_settled", "se_settled")],
      right = FALSE)
cat("of them, with a lost SE the reference has finite (se_lost_wrong):",
    sum(nzchar(nz(b$se_lost_wrong[ch]))), "\n")
cat("controls among them:", sum(b$kind[ch] == "CONTROL"), "\n")
