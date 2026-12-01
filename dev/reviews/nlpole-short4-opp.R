# Fourth short check of lane nlpole (fix round 5): opposite-side pairs
# 7101, 7102 and the triple 7303 (copy of nlpole-short4-pair.R).
# On the same-side pairs,
# does the kept pole fit both named rows? Per named row: x, y, the kept
# fit's fitted value, and its gain over the fit beaten; and the clause.
setwd("C:/Users/adf44/source/r/frmtmb-wt-nlpole")
source("dev/reviews/nlpole-review-common.R")
f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
cap <- NULL; res <- NULL
suppressMessages(trace("nl_pole_carried",
  tracer = quote(cap <<- list(f0 = fit0, f1 = fit1, resp = resp)),
  exit = quote(res <<- returnValue()), print = FALSE, where = ns))
base_y <- function(x) 2 + 0.5 / (x + 0.5)
for (cs in list(c(7101, 8, -8), c(7102, 8, -8), c(7303, 8, 8, 8))) {
  s <- cs[1]; mv <- cs[-1]
  set.seed(s)
  x <- runif(400, 0, 4)
  y <- base_y(x) + rnorm(400, 0, 0.2)
  k <- order(x)[199 + seq_along(mv)]
  y[k] <- y[k] + mv
  cat("moved rows", k, "\n")
  d <- data.frame(x = x, y = y)
  cap <- NULL; res <- NULL
  r <- tt(frm(f_cab, data = d))
  b <- r$estimates$beta
  l0 <- ns$nl_row_loglik(cap$f0, cap$resp)
  l1 <- ns$nl_row_loglik(cap$f1, cap$resp)
  g <- l1 - l0
  cat(sprintf("PAIR %d | pole %.7f | named %s beside %s | gain %.2f\n", s,
              -b[3], paste(res$rows, collapse = ","),
              paste(res$beside, collapse = ","), sum(g)))
  for (i in res$rows) {
    fv <- b[1] + b[2] / (x[i] + b[3])
    cat(sprintf("   row %d x %.7f y %.3f fitted %.3f smooth %.3f gain %.3f (rank %d)\n",
                i, x[i], y[i], fv, base_y(x[i]), g[i],
                rank(-g)[i]))
  }
  cl <- regmatches(attr(r, "wt"), regexpr("The pole sits beside[^.]*",
                                         attr(r, "wt")))
  cat("   CLAUSE:", cl, "\n")
}
cat("DONE\n")
