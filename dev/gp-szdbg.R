# Lane gp, fix round 1, review finding 1: why gp_profile_relin() returns
# NULL on bf(y ~ gp(x), sigma ~ s(z, k = 5)) at gsigma step 40 seed 1.
# Replays the ladder of gp_profile_relin() at the fit's optimum with every
# step's value printed, at nlminb caps of 5 and 150 iterations, and the
# objective at the fit. Args: arm [cap list]
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "lane"
caps <- if (length(args) > 1) as.integer(strsplit(args[2], ",")[[1]]) else c(5L, 150L)
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gp-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
n <- 40L; seed <- 1L
set.seed(74000 + seed * 31 + n)
x <- sort(round(runif(n, 0, 10), 4))
z <- rnorm(n); e <- 0.02 * rnorm(n)
d <- data.frame(x = x, z = z, y = 2 * (x > 5) - 1 + e)
for (fo in list(bf(y ~ gp(x), sigma ~ s(z, k = 5)), bf(y ~ gp(x), sigma ~ z))) {
  fit <- suppressWarnings(suppressMessages(frm(fo, data = d, family = gaussian())))
  obj <- fit$obj; par <- fit$opt$par; frame <- fit$frame
  cat("==", deparse(fo$pforms$sigma %||% fo[[2]]), "ll", as.numeric(logLik(fit)),
      "names", paste(names(par), collapse = " "), "\n")
  cat("applies", ns$gp_profile_applies(frame), "\n")
  pl <- obj$env$parList(par)
  p0 <- ns$outer_from_template(pl, obj, frame)
  cat("p0 equals par", isTRUE(all.equal(unname(p0), unname(par), tolerance = 1e-12)),
      "max diff", max(abs(p0 - par)), "\n")
  keys <- ns$gp_mean_relin_keys(frame)
  bks <- Filter(function(bk) identical(bk$covstruct, "gp") && ns$gp_block_lp(bk, frame) %in% keys,
                frame$re_blocks)
  li <- unlist(lapply(bks, function(bk) bk$theta_idx[-1L]))
  pl2 <- pl; pl2$theta[li] <- pl2$theta[li] + 1
  p2 <- ns$outer_from_template(pl2, obj, frame)
  at <- which(p2 != p0)
  cat("li", li, "at", at, "\n")
  f0 <- obj$fn(par)
  for (cap in caps) for (dir in c(1, -1)) {
    p <- par
    for (k in 1:6) {
      p[at] <- p[at] + dir * log(1.5)
      fn <- function(q) { pp <- p; pp[-at] <- q; v <- obj$fn(pp); if (is.finite(v)) v else NaN }
      gr <- function(q) { pp <- p; pp[-at] <- q; as.numeric(obj$gr(pp))[-at] }
      o <- tryCatch(suppressWarnings(nlminb(p[-at], fn, gr,
             control = list(iter.max = cap, eval.max = 2L * cap))), error = function(e) e)
      if (inherits(o, "error")) { cat("cap", cap, "dir", dir, "step", k, "ERROR", conditionMessage(o), "\n"); break }
      cat(sprintf("cap %d dir %+d step %d ll %.6f (fit %.6f) conv %d iters %d msg %s\n", cap, dir, k,
                  -o$objective, -f0, o$convergence, o$iterations, o$message))
      if (!is.finite(o$objective)) break
      p[-at] <- o$par
      if (o$objective < f0 - 1e-10 * max(1, abs(f0))) break
    }
  }
  cat("relin start:", format(is.null(ns$gp_profile_relin(obj, frame, par))), "\n")
}
cat("DONE\n")
