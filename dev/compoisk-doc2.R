source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
db <- tools::Rd_db("RTMB")
nm <- grep("DataEval|TMB-interface|Tape", names(db), value = TRUE)
for (n in nm) { cat("=====", n, "\n"); tools::Rd2txt(db[[n]], options = list(underline_titles = FALSE)) }
print(RTMB::DataEval)
