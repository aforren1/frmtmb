f <- "tests/testthat/test-cert-flat.R"
x <- readLines(f)
s <- grep('^test_that\\("a flat direction.s loadings below the cut leave other SEs"', x)
e <- grep('^test_that\\("an alias beside a group sd at zero is still flat"', x)
stopifnot(length(s) == 1, length(e) == 1, e > s)
x <- c(x[seq_len(s - 1)], readLines("dev/certlow-t2.txt"), "", x[e:length(x)])
writeLines(x, f)
cat("ok\n")
