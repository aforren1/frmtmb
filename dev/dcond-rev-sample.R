# Reviewer (d089 dcond): the completeness sample. Frame: every top-level
# function in core R/ whose body matches a BROADER coordinate vocabulary
# than dev/dcond-scan.R's (decompositions, Hessians, steps, solves,
# optimizers, units, scales). 15 drawn at random (seed 20261209) from
# the frame; for each, whether the lane classified it. A second draw of
# 10 from the frame's members the lane did NOT classify (escapes).
# Run: Rscript dev/dcond-rev-sample.R > dev/dcond-rev-sample.log
root <- normalizePath(".", winslash = "/")
defs <- read.delim("dev/dcond-out/defs.tsv", stringsAsFactors = FALSE)
cls <- read.delim("dev/design-d089/dcond-classify.tsv", stringsAsFactors = FALSE)
broad <- paste0("eigen\\(|qr\\(|svd\\(|optimHess|nlminb\\(|optim\\(|chol\\(|",
                "solve\\(|hessian|Hessian|_steps|step|scale|center|units|",
                "kappa|jacobian|basis|whiten|sdreport|obj\\$he\\(|obj\\$gr\\(")
fr <- defs[defs$kind == "function" & grepl("^R/", defs$file), ]
body <- vapply(seq_len(nrow(fr)), function(i) {
  l <- readLines(file.path(root, fr$file[i]), warn = FALSE)
  paste(l[fr$line[i]:min(length(l), fr$line[i] + fr$nlines[i] - 1L)], collapse = "\n")
}, "")
fr$broad <- grepl(broad, body)
frame <- fr[fr$broad, ]
frame$classified <- frame$id %in% cls$id
cat("core functions:", nrow(fr), " in the broad frame:", nrow(frame),
    " of which the lane classified:", sum(frame$classified), "\n")
set.seed(20261209)
s1 <- frame[sample(nrow(frame), 15), c("id", "file", "line", "nlines", "classified")]
s1$lane_class <- cls$class[match(s1$id, cls$id)]
cat("BEGIN sample15\n"); print(s1, row.names = FALSE); cat("END sample15\n")
esc <- frame[!frame$classified, ]
s2 <- esc[sample(nrow(esc), 10), c("id", "file", "line", "nlines")]
cat("BEGIN escapes10\n"); print(s2, row.names = FALSE); cat("END escapes10\n")
