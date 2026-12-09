# Lane dcond helper: print the roxygen block (up to `max_lines` lines)
# and location of each named top-level definition, for reading the
# inventory's pieces. Usage: Rscript dev/dcond-docs.R <out> <max> name...
args <- commandArgs(TRUE)
out <- args[1L]
max_lines <- as.integer(args[2L])
want <- args[-(1:2)]
files <- c(Sys.glob("R/*.R"), Sys.glob("extensions/*/R/*.R"))
res <- character(0)
for (f in files) {
  lines <- readLines(f, warn = FALSE)
  hit <- grep("^[A-Za-z_.][A-Za-z0-9_.]* <- ", lines)
  nms <- sub(" <- .*", "", lines[hit])
  for (k in which(nms %in% want)) {
    l1 <- hit[k]
    j <- l1 - 1L
    while (j >= 1L && grepl("^#'", lines[j])) j <- j - 1L
    rox <- if (j + 1L <= l1 - 1L) lines[(j + 1L):(l1 - 1L)] else character(0)
    if (length(rox) > max_lines) {
      rox <- c(rox[seq_len(max_lines)],
               sprintf("#' ...(%d more)", length(rox) - max_lines))
    }
    res <- c(res, rox, sprintf("== %s %s:%d", nms[k], f, l1), "")
  }
}
writeLines(res, out)
