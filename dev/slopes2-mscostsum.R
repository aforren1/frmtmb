# Lane slopes2, fix round: dev/slopes2-mscost.R, lib over base per cell.
# Usage: Rscript dev/slopes2-mscostsum.R <base.tsv> <lib.tsv>
a <- commandArgs(TRUE)
b <- utils::read.delim(a[1]); l <- utils::read.delim(a[2])
k <- c("n", "fam", "slopes", "kind")
stopifnot(identical(do.call(paste, b[k]), do.call(paste, l[k])))
r <- l$t / b$t
x <- data.frame(b[k], t_base = b$t, t_lib = l$t, ratio = round(r, 2),
                mem_base = round(b$mem), mem_lib = round(l$mem),
                dll = signif(l$ll - b$ll, 3))
print(x, row.names = FALSE)
cat("time ratio lib / base: median", format(median(r), digits = 3),
    "worst", format(max(r), digits = 3), "| by kind: year median",
    format(median(r[b$kind == "year"]), digits = 3), "plain median",
    format(median(r[b$kind == "plain"]), digits = 3), "\n")
cat("memory (gc max used, MB) lib / base: median",
    format(median(l$mem / b$mem), digits = 3), "worst",
    format(max(l$mem / b$mem), digits = 3), "\n")
