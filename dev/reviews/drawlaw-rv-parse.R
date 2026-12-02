for (f in Sys.glob("C:/Users/adf44/source/r/frmtmb-wt-drawlaw/dev/reviews/drawlaw-rv-*.R")) {
  r <- tryCatch({parse(f); "ok"}, error = function(e) conditionMessage(e))
  cat(basename(f), r, "\n")
}
