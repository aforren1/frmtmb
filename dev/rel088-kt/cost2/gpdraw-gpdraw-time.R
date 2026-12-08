# Lane gpdraw: the cost of predict()'s field draw on the Newton route, on
# the field alone (the route both arms take), base against lane. A poisson
# field at 300 positions (set.seed(5481), y ~ Poisson(exp(1 + sin(x))))
# and a gaussian one at 500 (set.seed(5482), 2 sin(x) + N(0, 0.3)), ML.
# predict() at 2 rows, ndraws 200, set.seed(1), elapsed time, best of 3,
# beside the same call with the field held at its mode (gp_field_draw_plan()
# returning NULL leaves the first-order draw, which costs no factor).
# Args: arm (base|lane)
args <- commandArgs(TRUE)
arm <- args[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/rellib-r28", libs[-1])
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
real_plan <- ns$gp_field_draw_plan
put <- function(f) {
  unlockBinding("gp_field_draw_plan", ns)
  assign("gp_field_draw_plan", f, envir = ns)
  lockBinding("gp_field_draw_plan", ns)
}
for (cs in c("poisson", "gaussian")) {
  if (cs == "poisson") {
    set.seed(5481)
    m <- 300
    d <- data.frame(x = sort(stats::runif(m, 0, 10)))
    d$y <- stats::rpois(m, exp(1 + sin(d$x)))
    fam <- poisson()
  } else {
    set.seed(5482)
    m <- 500
    d <- data.frame(x = sort(stats::runif(m, 0, 10)))
    d$y <- 2 * sin(d$x) + stats::rnorm(m, 0, 0.3)
    fam <- gaussian()
  }
  fit <- quiet(frm(bf(y ~ gp(x)), data = d, family = fam))
  nd <- d[c(10L, m %/% 2L), "x", drop = FALSE]
  tm <- c(own = Inf, held = Inf)
  for (r in 1:3) {
    for (pl in c("own", "held")) {
      put(if (pl == "own") real_plan else function(fit, gov) NULL)
      set.seed(1)
      t0 <- proc.time()[[3]]
      p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = 200))
      tm[pl] <- min(tm[pl], proc.time()[[3]] - t0)
    }
  }
  put(real_plan)
  cat(sprintf("TIME %s %s m %d | own %.2fs held %.2fs ratio %.2f\n", arm, cs,
              m, tm[["own"]], tm[["held"]], tm[["own"]] / tm[["held"]]))
}
cat("DONE\n")
