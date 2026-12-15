f <- "extensions/frmtmb.spatial/R/sar.R"
x <- readLines(f)
i <- grep("^#' A `W` whose extreme eigenvalue is repeated in all but one direction,", x)
stopifnot(length(i) == 1, grepl("end when the model has an intercept; frmtmb warns.", x[i + 2]))
x <- c(x[seq_len(i - 1)],
"#' At an end of rho's interval, \\eqn{I - \\rho W}{I - rho W} is singular.",
"#' If the mean can fit \\eqn{(I - \\rho W) y}{(I - rho W) y} (lag) or",
"#' \\eqn{(I - \\rho W)(y - \\mu)}{(I - rho W)(y - mu)} (error) exactly there,",
"#' the likelihood has no maximum and rho runs to that end; frmtmb warns",
"#' when it builds the model. On a complete graph, whose smallest",
"#' eigenvalue is repeated in all but one direction, the lag type has no",
"#' maximum when the mean's design spans the constant (an intercept, or",
"#' the levels of a factor), and the error type has none when a column of",
"#' the design has a sum other than 0.",
x[(i + 3):length(x)])
j <- grep("^  sar_warn_repeated\\(ev, tol\\)$", x)
stopifnot(length(j) == 1)
x <- x[-j]
s <- grep("^#' Warn when an extreme eigenvalue of `W` is repeated in all but one$", x)
e <- grep("^sar_warn_repeated <- function", x)
stopifnot(length(s) == 1, length(e) == 1)
close <- which(x == "}" & seq_along(x) > e)[1]
new <- readLines("dev/certlow-sar-new.txt")
x <- c(x[seq_len(s - 1)], new, x[(close + 1):length(x)])
writeLines(x, f)
cat("ok\n")
