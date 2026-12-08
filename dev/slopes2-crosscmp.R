# Lane slopes2: compare two dev/slopes2-cross.R outputs (base, lib):
# cases whose default decision moved, or whose ratio crossed
# autoscale_slope_ratio (2). Usage: Rscript dev/slopes2-crosscmp.R b a
a <- commandArgs(TRUE)
b <- utils::read.delim(a[1]); l <- utils::read.delim(a[2])
stopifnot(identical(b$key, l$key))
grp <- sub(" .*", "", sub("^(calib2?|oos) (gau|pois) ", "\1-\2 ", b$key))
cat("cases", nrow(b), "by set:\n"); print(table(sub(" .*", "", b$key)))
mv <- b$eng != l$eng
cr <- (b$ratio > 2) != (l$ratio > 2)
ch <- abs(l$ratio - b$ratio) > 1e-12 * pmax(1, abs(b$ratio))
cat("decision moved", sum(mv), "(engaged before", sum(b$eng), "after", sum(l$eng),
    "); ratio crossed 2:", sum(cr, na.rm = TRUE), "; ratio changed:", sum(ch, na.rm = TRUE), "\n")
print(data.frame(key = b$key, eng_b = b$eng, eng_a = l$eng,
                 ratio_b = signif(b$ratio, 4), ratio_a = signif(l$ratio, 4))[mv | cr, ])
