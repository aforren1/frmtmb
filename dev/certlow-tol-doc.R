f <- "R/cert-flat.R"
x <- paste(readLines(f), collapse = "\n")
old <- "#' nonlinear ridge curved only by a weak prior (normal(0.5, 1000) on its
#' exponent), flat in its natural reading at 1.0e-7 to 6.7e-7, read
#' 5.2e-6 to 1.05e-4 on 25 fits over three data sets. The bound sits
#' about 10 times above the ridges and 77 times below the identified
#' fits."
new <- "#' nonlinear ridge curved only by a weak prior (normal(0.5, 1000) on its
#' exponent), flat in its natural reading at -5.8e-8 to 6.7e-7, read
#' -3.1e-5 to 1.05e-4 there on 89 fits (three data sets, under the
#' reference BLAS and OpenBLAS 0.3.26 and 0.3.32). The bound sits about
#' 10 times above the ridges and 77 times below the identified fits."
stopifnot(grepl(old, x, fixed = TRUE))
writeLines(sub(old, new, x, fixed = TRUE), f)
cat("ok\n")
