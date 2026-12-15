f <- "tests/testthat/test-cert-flat.R"
x <- readLines(f)
e <- grep('^test_that\\("an alias beside a group sd at zero is still flat"', x)
stopifnot(length(e) == 1)
x <- c(x[seq_len(e - 2)], readLines("dev/certlow-t2.txt"), "", x[e:length(x)])
writeLines(x, f)
cat("ok\n")
