# Helper b: parse every case file, to see a broken one before a run.
for (f in list.files("dev/fitcorpus/cases", "[.]R$", full.names = TRUE)) {
  r <- tryCatch({ parse(f); "ok" }, error = function(e) conditionMessage(e))
  if (r != "ok") cat("PARSE FAIL", f, r, "\n")
}
cat("parsed\n")
