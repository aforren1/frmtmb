# Reviewer re-check 2: the zero-difference skip of dev/dcond-measure-lib.R
# at a point far from 0, where small steps are below the parameter's
# resolution. 2-D, p0 = (1e8, 1e8), axes rotated 30 degrees:
#   a) curvatures 1 and 1e-6 (real, small)
#   b) curvatures 1 and 0 (exactly flat: the objective ignores direction 2)
#   c) as (a) with gradient noise sd 1e-9
# Expect: (a) direction 2 read near 1e-6, not flat; (b) flat; (c) not
# resolved below its noise but never "resolved" with a wrong value.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
source("dev/dcond-measure-lib.R")
options(width = 200)
rot <- function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
Q <- rot(pi / 6); p0 <- c(1e8, 1e8)
for (cs in list(list("a", 1e-6, 0), list("b", 0, 0), list("c", 1e-6, 1e-9))) {
  H <- Q %*% diag(c(1, cs[[2]])) %*% t(Q)
  ctr <- 0
  gr <- function(p) { ctr <<- ctr + 1
    d <- p - p0
    drop(H %*% d) + cs[[3]] * sin(ctr * 12.9898 + sum(p) * 1e-3) * sqrt(2) }
  m <- dcond_system(gr, p0, diag(2))
  cat("case", cs[[1]], "true curvatures 1 and", cs[[2]], "noise", cs[[3]], "\n")
  print(m$dirs[, c("k", "lambda", "c", "u", "s", "path", "verdict")])
}
cat("DONE\n")
