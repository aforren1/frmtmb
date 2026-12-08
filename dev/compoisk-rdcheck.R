# Lane compoisk: roxygenise, then render ?frmtmb-families and check it
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
roxygen2::roxygenise(compoisk_wt)
rd <- file.path(compoisk_wt, "man/frmtmb-families.Rd")
print(tools::checkRd(rd))
txt <- capture.output(tools::Rd2txt(rd, options = list(underline_titles = FALSE)))
i <- grep("The price is time", txt)
cat(txt[i:(i + 45)], sep = "\n")
