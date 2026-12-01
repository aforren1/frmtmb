# Lane gratia: render man/frm_curve.Rd and print the paragraphs that
# state the gratia relation, to check the rendered text, not the source.
f <- "C:/Users/adf44/source/r/frmtmb-wt-gratia/man/frm_curve.Rd"
txt <- capture.output(tools::Rd2txt(f, options = list(underline_titles = FALSE)))
hit <- grep("gratia|test-curve", txt)
for (i in hit) cat(sprintf("%4d %s\n", i, txt[i]))
