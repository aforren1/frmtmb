# Lane gp, 6390: profile of gsigma step 40 seed 1 over the gp() length scale
# (every other outer value optimized at each length scale, warm from the
# previous point), from the default fit's optimum outward both ways.
# Args: arm [seed] [n] [curve]
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "base"
seed <- if (length(args) > 1) as.integer(args[2]) else 1L
n <- if (length(args) > 2) as.integer(args[3]) else 40L
cn <- if (length(args) > 3) args[4] else "step"
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gp-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x), step = function(x) 2 * (x > 5) - 1)
set.seed(74000 + seed * 31 + n)
x <- sort(round(runif(n, 0, 10), 4))
d <- data.frame(x = x, z = rnorm(n), y = curves[[cn]](x) + 0.02 * rnorm(n))
fo <- bf(y ~ gp(x), sigma ~ z)
f <- suppressWarnings(frm(fo, data = d, family = gaussian()))
obj <- f$obj; par <- f$opt$par
cat("names", names(par), "\n")
cat("fit par", format(par, digits = 6), "ll", -f$opt$objective, "\n")
th <- which(names(par) == "theta")
il <- th[2]
prof <- function(lls, p0) {
  out <- NULL
  p <- p0
  for (l in lls) {
    fn <- function(q) { pp <- p; pp[-il] <- q; pp[il] <- l; obj$fn(pp) }
    gr <- function(q) { pp <- p; pp[-il] <- q; pp[il] <- l; obj$gr(pp)[-il] }
    o <- nlminb(p[-il], fn, gr)
    p[-il] <- o$par; p[il] <- l
    cat(sprintf("PROF lls %.4f ls %.4f ll %.6f conv %d par %s\n", l, exp(l),
                -o$objective, o$convergence,
                paste(format(p, digits = 5), collapse = " ")))
    out <- rbind(out, c(l, -o$objective))
  }
  invisible(out)
}
l0 <- par[il]
prof(l0 + seq(0, 1.5, by = 0.1), par)
prof(l0 - seq(0, 1.5, by = 0.1), par)
cat("DONE\n")
