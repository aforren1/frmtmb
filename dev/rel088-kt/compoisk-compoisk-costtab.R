# Lane compoisk, fix round: the interleaved cost table from
# dev/compoisk-out/cost2-a.txt and cost2-b.txt (dev/compoisk-cost-driver.sh).
#   Rscript dev/compoisk-costtab.R > dev/compoisk-out/costtab.txt
wt <- "C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-kt/out/compoisk"
L <- c(readLines(file.path(wt, "cost2-a.txt")),
       readLines(file.path(wt, "cost2-b.txt")))
L <- L[grepl("^COST (before|after) ", L)]
num <- function(pat, s) as.numeric(sub(pat, "\\1", s))
f <- strsplit(sub(" [|].*$", "", L), " +")
d <- data.frame(arm = vapply(f, `[`, "", 2), case = vapply(f, `[`, "", 4),
                fam = vapply(f, `[`, "", 5), form = vapply(f, `[`, "", 6),
                fn = num(".*5 fn ([0-9.]+) s.*", L),
                gr = num(".*5 gr ([0-9.]+) s.*", L),
                fit = num(".*fit ([0-9.]+) s.*", L),
                nnz = sub(".*nnz ([^ ]+) [|].*", "\\1", L),
                ll = num(".*logLik ([-0-9.]+)$", L))
b <- d[d$arm == "before", ]
a <- d[d$arm == "after", ]
k <- match(paste(b$case, b$fam, b$form), paste(a$case, a$fam, a$form))
out <- data.frame(case = b$case, family = b$fam, form = b$form,
                  fit_base = b$fit, fit_rows = a$fit[k],
                  ratio = round(a$fit[k] / b$fit, 2),
                  fn5_base = b$fn, fn5_rows = a$fn[k],
                  nnz = paste(b$nnz, a$nnz[k], sep = "/"),
                  logLik_diff = signif(a$ll[k] - b$ll, 3))
print(out, row.names = FALSE)
