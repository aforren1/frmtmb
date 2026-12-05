# An mrf smooth over a factor matrix, s(node, by = weight, bs = "mrf"):
# mgcv sums the basis over the matrix's columns, so each row is a
# weighted sum of nodes. brms 2.24.0 keeps the matrix structure of such
# a factor in newdata (brms #1935), reads a character matrix as one, and
# refuses a level newdata uses that the fit did not see. The data are
# brms 2.24.0's test case (tests.data-helpers.R), with more rows so that
# the model can be fitted. A factor `by` of a smooth is read the same way.

mrf_nodes <- paste0("n", 1:4)

mrf_fmat <- function(lab, levels = mrf_nodes, nr = 1L) {
  f <- factor(lab, levels = levels)
  dim(f) <- c(nr, length(lab) / nr)
  f
}

mrf_data <- function(weights, y = 0) {
  out <- data.frame(y = rep_len(y, nrow(weights)))
  out$node <- mrf_fmat(rep(mrf_nodes, each = nrow(weights)),
                       nr = nrow(weights))
  out$weight <- weights
  out
}

mrf_fit <- function() {
  set.seed(1935)
  W <- rbind(diag(4), diag(4), diag(4),
             matrix(stats::rexp(160), 40, 4))
  W <- W / rowSums(W)
  d <- mrf_data(W, drop(W %*% c(0.1, 0.5, 0.2, -0.3)) +
                  stats::rnorm(nrow(W), 0, 0.1))
  P <- crossprod(diff(diag(4)))
  list(data = d,
       fit = frm(bf(y ~ 0 + s(node, by = weight, bs = "mrf", k = 4,
                              xt = list(penalty = P))), data = d))
}

test_that("an mrf over a factor matrix fits and predicts on its rows", {
  m <- mrf_fit()
  # the fit stopped in its last step, on the data it hands marginaleffects
  expect_s3_class(m$fit, "frmtmb_fit")
  md <- attr(m$fit, "marginaleffects_modeldata")
  expect_identical(names(md)[names(md) != "y"][1:4],
                   paste0("node.", 1:4))
  expect_identical(levels(md[["node.1"]]), mrf_nodes)
  a <- fitted(m$fit)[, "Estimate"]
  b <- fitted(m$fit, newdata = m$data)[, "Estimate"]
  expect_lt(max(abs(a - b)) / max(abs(a)), 1e-10)
})

test_that("new rows of an mrf over a factor matrix sum the node effects", {
  m <- mrf_fit()
  unit <- fitted(m$fit, newdata = mrf_data(diag(4)))[, "Estimate"]
  sc <- max(abs(unit))
  w <- rbind(c(0.5, 0.5, 0, 0), c(0, 0, 1, 0), rep(0.25, 4))
  nd <- mrf_data(w)
  e <- fitted(m$fit, newdata = nd)[, "Estimate"]
  expect_lt(max(abs(e - drop(w %*% unit))) / sc, 1e-10)
  # brms 2.24.0 reads a character matrix as the factor matrix
  ndc <- nd
  ndc$node <- matrix(as.character(nd$node), nrow(w), 4)
  expect_lt(max(abs(fitted(m$fit, newdata = ndc)[, "Estimate"] - e)) / sc,
            1e-10)
  # levels match by label, and a level nothing uses is not a new level
  ndr <- nd
  ndr$node <- mrf_fmat(as.character(nd$node), rev(mrf_nodes), nrow(w))
  expect_lt(max(abs(fitted(m$fit, newdata = ndr)[, "Estimate"] - e)) / sc,
            1e-10)
  ndu <- nd
  ndu$node <- mrf_fmat(as.character(nd$node), c(mrf_nodes, "n9"), nrow(w))
  expect_lt(max(abs(fitted(m$fit, newdata = ndu)[, "Estimate"] - e)) / sc,
            1e-10)
})

test_that("a node the mrf did not see is refused, at any weight", {
  m <- mrf_fit()
  for (w in list(c(0.5, 0.5, 0, 0), c(0.5, 0, 0, 0.5))) {
    nd <- mrf_data(rbind(w))
    nd$node <- mrf_fmat(c("n1", "n2", "n3", "n9"), c(mrf_nodes, "n9"))
    expect_error(fitted(m$fit, newdata = nd), "did not see: 'n9'")
  }
})

test_that("a factor by of a smooth reads characters, refuses new levels", {
  set.seed(5)
  n <- 200
  d <- data.frame(x = stats::runif(n),
                  f = factor(sample(c("a", "b"), n, TRUE)))
  d$y <- ifelse(d$f == "a", sin(2 * pi * d$x), cos(2 * pi * d$x)) +
    stats::rnorm(n, 0, 0.3)
  fit <- frm(bf(y ~ s(x, by = f)), data = d)
  # a new level had no smooth row, and so took the intercept alone
  expect_error(fitted(fit, newdata = data.frame(
    x = 0.2, f = factor(c("a", "b", "c")))),
    "the smooth term s(x, by = f) did not see: 'c'", fixed = TRUE)
  a <- fitted(fit, newdata = data.frame(x = 0.2, f = factor(c("a", "b"))))
  b <- fitted(fit, newdata = data.frame(x = 0.2, f = c("a", "b")))
  expect_lt(max(abs(a[, "Estimate"] - b[, "Estimate"])) /
              max(abs(a[, "Estimate"])), 1e-10)
})

test_that("a vector mrf reads characters and refuses a new level", {
  set.seed(36)
  d <- data.frame(node = factor(sample(mrf_nodes, 80, TRUE),
                                levels = mrf_nodes))
  d$y <- c(0.1, 0.5, 0.2, -0.3)[as.integer(d$node)] + stats::rnorm(80, 0, 0.1)
  fit <- frm(bf(y ~ s(node, bs = "mrf",
                      xt = list(penalty = crossprod(diff(diag(4)))))),
             data = d)
  a <- fitted(fit, newdata = data.frame(node = factor(mrf_nodes)))
  b <- fitted(fit, newdata = data.frame(node = mrf_nodes))
  expect_lt(max(abs(a[, "Estimate"] - b[, "Estimate"])) /
              max(abs(a[, "Estimate"])), 1e-10)
  expect_error(fitted(fit, newdata = data.frame(node = c("n1", "n9"))),
               "did not see: 'n9'")
  expect_error(fitted(fit, newdata = data.frame(
    node = factor(c("n1", "n9")))), "did not see: 'n9'")
})
