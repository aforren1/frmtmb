# Lane gratia, fix round 2: render man/frm_curve.Rd and print the two
# paragraphs about gratia in full, as a reader sees them.
f <- "C:/Users/adf44/source/r/frmtmb-wt-gratia/man/frm_curve.Rd"
txt <- capture.output(tools::Rd2txt(f, options = list(underline_titles = FALSE)))
a <- grep("gratia::confint", txt)
b <- grep("0[.]52", txt)
cat(txt[a:(a + 24L)], sep = "\n")
cat("....\n")
cat(txt[(b - 10L):b], sep = "\n")
cat("test-file names in the rendered page:",
    sum(grepl("test-[a-z-]+[.]R", txt)), "\n")
