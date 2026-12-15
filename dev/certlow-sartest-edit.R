f <- "extensions/frmtmb.spatial/tests/testthat/test-sar.R"
x <- readLines(f)
s <- grep('^test_that\\("a W whose extreme eigenvalue repeats warns that rho runs to$', x)
e <- grep('^test_that\\("sar\\(\\) works with a random effect beside it"', x)
stopifnot(length(s) == 1, length(e) == 1, e > s)
x <- c(x[seq_len(s - 1)], readLines("dev/certlow-sartest-new.txt"), "", x[e:length(x)])
writeLines(x, f)
cat("ok\n")
