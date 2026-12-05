# Locate the bin-1 blocks of brms's suite (the release
# dev/brmsport-suite.R names) and every assertion inside them, by
# parsing, and check each block's count against the classification.
# Sourced by dev/brmsport-gen.R; run alone it prints the census.
#
# A block is matched to dev/brmssuite-classified.tsv by FILE and by its
# ORDINAL among that file's test_that() calls, because two files repeat
# a label (tests.stop2.R) and a label alone would be ambiguous. The
# ordinals are one release's, so dev/brmssuite-classify.R runs again
# whenever the release changes.
source("dev/brmsport-suite.R")
suite <- brms_suite_tests
brms_suite_check()

is_expect_name <- function(nm) {
  grepl("^expect_[a-z0-9_]+$", nm) & !grepl("^expected", nm)
}
n_expect <- function(e) {
  nms <- all.names(e, functions = TRUE, unique = FALSE)
  sum(is_expect_name(nms))
}

brms_bin1_blocks <- function() {
  cls <- utils::read.delim("dev/brmssuite-classified.tsv",
                           stringsAsFactors = FALSE)
  cls$ord <- stats::ave(seq_len(nrow(cls)), cls$file, FUN = seq_along)
  out <- list()
  for (f in unique(cls$file[cls$bin == "1"])) {
    ex <- parse(file.path(suite, f), keep.source = TRUE)
    srcs <- attr(ex, "srcref")
    k <- 0L
    for (i in seq_along(ex)) {
      e <- ex[[i]]
      if (!is.call(e) || !identical(e[[1]], as.name("test_that"))) next
      k <- k + 1L
      row <- cls[cls$file == f & cls$ord == k, ]
      stopifnot(nrow(row) == 1L)
      if (row$bin != "1") next
      label <- eval(e[[2]])
      stopifnot(identical(gsub("[\r\n\t]+", " ", label), row$desc) ||
                  grepl("^paste", row$desc))
      body <- e[[3]]
      bsrc <- attr(body, "srcref")
      stmts <- as.list(body)[-1]
      lines <- vapply(bsrc[-1], function(s) as.integer(s[1]), 1L)
      cols <- vapply(bsrc[-1], function(s) as.integer(s[5]), 1L)
      texts <- vapply(bsrc[-1], function(s) paste(as.character(s),
                                                  collapse = "\n"), "")
      out[[length(out) + 1L]] <- list(
        file = f, ord = k, label = label, tier = row$tier,
        line = as.integer(srcs[[i]][1]), expects = row$expects,
        stmts = stmts, lines = lines, cols = cols, texts = texts)
    }
  }
  out
}

if (sys.nframe() == 0L) {
  blocks <- brms_bin1_blocks()
  tot <- 0L
  for (b in blocks) {
    n <- sum(vapply(b$stmts, n_expect, 1L))
    stopifnot(n == b$expects)
    tot <- tot + n
    for (j in seq_along(b$stmts)) {
      s <- b$stmts[[j]]
      k <- n_expect(s)
      top <- is.call(s) && is_expect_name(deparse(s[[1]])[1])
      if (k > 0 && (!top || k > 1)) {
        cat(sprintf("NONTRIVIAL %s:%d k=%d top=%s: %s\n", b$file,
                    b$lines[j], k, top, substr(b$texts[j], 1, 70)))
      }
    }
  }
  cat(length(blocks), "blocks,", tot, "assertions\n")
}
