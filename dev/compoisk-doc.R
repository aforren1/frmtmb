source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
db <- tools::Rd_db("RTMB")
for (nm in c("ADjoint.Rd", "Tape.Rd", "ADvector.Rd", "TMB-interface.Rd")) {
  if (nm %in% names(db)) {
    cat("=====", nm, "\n")
    tools::Rd2txt(db[[nm]], options = list(underline_titles = FALSE))
  }
}
cat(names(db), sep = "\n")
