f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/links.R"
s <- paste(readLines(f), collapse = "\n")
r <- function(s, a, b) { stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1); sub(a, b, s, fixed = TRUE) }
s <- r(s, "#' | `cauchit` | `tan(pi (mu - 0.5))` | `0.5 + atan(eta) / pi` | the unit interval | `logit_eta` |",
          "#' | `cauchit` | `tan(pi (mu - 0.5))` | `0.5 + atan(eta) / pi` | the unit interval | |")
s <- r(s, "#' saturates AND an exact form exists. `cauchit` saturates late, because
#' its tails are polynomial: the plain round trip keeps eight digits out
#' to a linear predictor of 3.2e9, but the difference of two of its
#' values, an ordinal category's probability, is lost from 1e8.",
"#' saturates AND an exact form exists. `cauchit` has no such field: its
#' tails are polynomial, so the plain round trip keeps eight digits out
#' to a linear predictor of 3.2e9. The difference of two of its values,
#' an ordinal category's probability, is lost from 1e8, so the ordinal
#' families read each tail of the Cauchy distribution function
#' directly.")
writeLines(strsplit(s, "\n")[[1]], f)
cat("E5 DONE\n")
