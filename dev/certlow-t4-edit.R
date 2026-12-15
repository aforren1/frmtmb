f <- "tests/testthat/test-fit-restart.R"
x <- readLines(f)
e <- grep('^test_that\\("two poles in one body are each moved to their gap"', x)
stopifnot(length(e) == 1)
add <- readLines("dev/certlow-t4.txt")
x <- c(x[seq_len(e - 2)], add, "", x[(e):length(x)])
writeLines(x, f)
cat("ok\n")
