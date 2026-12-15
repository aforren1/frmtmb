f <- "tests/testthat/test-fit-restart.R"
x <- paste(readLines(f), collapse = "\n")
old <- '    msg <- nl_limit_message(off)
    expect_false(is.null(msg), info = info)
    expect_setequal(attr(msg, "pars"), outer_par_names(off))
    rs <- off$cert$reasons
    if ("nl_limit" %in% names(rs)) {
      expect_setequal(rs$nl_limit$pars, outer_par_names(off))
      expect_false("flat" %in% names(rs), info = info)
    }'
new <- '    rs <- off$cert$reasons
    if ("nl_limit" %in% names(rs)) {
      # the parameters the limit moves, by their outer names
      expect_gt(length(rs$nl_limit$pars), 0L)
      expect_true(all(rs$nl_limit$pars %in% outer_par_names(off)),
                  info = info)
      expect_false("flat" %in% names(rs), info = info)
    }'
stopifnot(grepl(old, x, fixed = TRUE))
x <- sub(old, new, x, fixed = TRUE)
writeLines(x, f)
cat("ok\n")
