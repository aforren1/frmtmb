# Lane routeb: before against after on one grid of dev/routeb-grid.R. Lists
# every fit that changed its warnings or messages, its logLik by more than
# 1e-6 relative, or any standard error of vcov() or VarCorr() (relative
# change above 1e-10), and counts the fits that are identical in all of
# them.
# Usage: Rscript dev/routeb-gridcmp.R <before.tsv> <after.tsv>
a <- commandArgs(TRUE)
rd <- function(f) utils::read.delim(f, stringsAsFactors = FALSE, quote = "",
                                    colClasses = c(se = "character",
                                                   vcse = "character",
                                                   w = "character",
                                                   m = "character"))
b <- rd(a[1])
l <- rd(a[2])
stopifnot(identical(b$id, l$id))
num <- function(s) suppressWarnings(as.numeric(strsplit(s, ",")[[1]]))
srel <- function(x, y) {
  u <- num(x)
  v <- num(y)
  if (length(u) != length(v)) return(Inf)
  if (!length(u)) return(0)
  if (!identical(is.finite(u), is.finite(v))) return(Inf)
  ok <- is.finite(u)
  if (!any(ok)) return(0)
  max(abs(u[ok] - v[ok]) / pmax(abs(v[ok]), 1e-300))
}
na0 <- function(s) ifelse(is.na(s), "", s)
dw <- na0(b$w) != na0(l$w)
dm <- na0(b$m) != na0(l$m)
dll <- abs(l$ll - b$ll) > 1e-6 * abs(b$ll)
dll[is.na(dll)] <- !(is.na(l$ll) & is.na(b$ll))[is.na(dll)]
dse <- vapply(seq_len(nrow(b)), function(i) srel(b$se[i], l$se[i]), 0)
dvc <- vapply(seq_len(nrow(b)), function(i) srel(b$vcse[i], l$vcse[i]), 0)
ch <- dw | dm | dll | dse > 1e-10 | dvc > 1e-10
same_bits <- !dw & !dm & b$ll %in% l$ll & b$se == l$se & b$vcse == l$vcse
cat(sprintf(paste("fits %d | identical (ll bitwise, SE strings, conditions)",
                  "%d | changed %d: warnings %d, messages %d, ll > 1e-6 rel",
                  "%d, vcov SE > 1e-10 rel %d, VarCorr SE > 1e-10 rel %d |",
                  "route b boundary before %d after %d\n"),
            nrow(b), sum(same_bits), sum(ch), sum(dw), sum(dm), sum(dll),
            sum(dse > 1e-10), sum(dvc > 1e-10), sum(b$rbb %in% TRUE),
            sum(l$rbb %in% TRUE)))
for (i in which(ch)) {
  cat(sprintf(paste("  %s | ll %.9f -> %.9f (point %.9f -> %.9f) | rb %s%s ->",
                    "%s%s | W [%s] -> [%s] | M [%s] -> [%s] | se %.2g",
                    "vcse %.2g\n"),
              b$id[i], b$ll[i], l$ll[i], b$llc[i], l$llc[i],
              b$rb[i], if (isTRUE(b$rbb[i])) "B" else "", l$rb[i],
              if (isTRUE(l$rbb[i])) "B" else "",
              gsub("frmtmb_", "", na0(b$w[i])), gsub("frmtmb_", "", na0(l$w[i])),
              gsub("frmtmb_", "", na0(b$m[i])), gsub("frmtmb_", "", na0(l$m[i])),
              dse[i], dvc[i]))
}
cat(sprintf("elapsed: before median %.3f total %.1f | after median %.3f total %.1f\n",
            stats::median(b$el), sum(b$el), stats::median(l$el), sum(l$el)))
cat("END\n")
