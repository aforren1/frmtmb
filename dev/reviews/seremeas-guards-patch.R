# Re-review of the seremeas guards: an instrumented copy of the lane's
# se_axis_remeasure(), put in the session's namespace (no shipped file is
# changed). `mode` is a character vector of:
#   "noguard1"  drop the outer_re_basis() return
#   "noguard2"  drop `|| any(worse)` from the replace test
#   "log"       print each asked row's measurements and verdicts
patch_remeasure <- function(mode = "log") {
  ns <- asNamespace("frmtmb")
  f <- get("se_axis_remeasure", ns)
  tx <- deparse(f, width.cutoff = 500L)
  if ("noguard1" %in% mode) {
    i <- grep("outer_re_basis(fit)", tx, fixed = TRUE)
    stopifnot(length(i) == 1L, grepl("return(NULL)", tx[i + 1L], fixed = TRUE))
    tx <- tx[-(i + 0:2)]
  }
  if ("noguard2" %in% mode) {
    i <- grep("any(worse)", tx, fixed = TRUE)
    stopifnot(length(i) == 1L)
    tx[i] <- sub(" || any(worse)", "", tx[i], fixed = TRUE)
  }
  if ("log" %in% mode) {
    i <- grep("if (!(w[i] > 0)", tx, fixed = TRUE)
    stopifnot(length(i) == 1L)
    lg1 <- paste(
      "{ .r <- abs(w - w2) / sc; .r4 <- abs(w2 - w4) / sc;",
      "cat(sprintf('  ASK row %d: d %.6g w %.6g w2 %.6g c0 %.6g c4/c0-1 %.2g w/c0-1 %.2g max|w-w2|/sc %.2g max|w2-w4|/sc %.2g\\n',",
      "i, d[i], w[i], w2[i], c0, c4 / c0 - 1, w[i] / c0 - 1, max(.r), max(.r4))) }")
    tx <- append(tx, lg1, after = i - 1L)
    j <- grep("worse <- seq_len(np)", tx, fixed = TRUE)
    stopifnot(length(j) == 1L)
    lg2 <- paste(
      "{ .rr <- abs(w) / sj; .nz <- abs(w - w2) / sj;",
      "cat(sprintf('  PASS row %d: keep %s | worse %s | r %s | noise/sj %s | bound %s\\n',",
      "i, abs(w[i] - d[i]) <= abs(w[i] - w2[i]),",
      "paste(which(worse), collapse = ','),",
      "paste(sprintf('%.6g', .rr), collapse = ' '),",
      "paste(sprintf('%.2g', .nz), collapse = ' '),",
      "paste(sprintf('%.2g', se_axis_agree * (1 - .rr)), collapse = ' '))) }")
    tx <- append(tx, lg2, after = j)
  }
  g <- eval(parse(text = tx), envir = ns)
  environment(g) <- ns
  utils::assignInNamespace("se_axis_remeasure", g, "frmtmb")
  invisible(g)
}
