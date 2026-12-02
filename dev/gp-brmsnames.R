# Lane gp, 5006: what brms 2.23.0 names two gp() terms on one covariate, and
# what frmtmb names them. brms: the Stan code's parameter names and the
# variables of a short fit (Stan cache dev/stan-cache). Args: arm [fitbrms 0/1]
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "base"
fitb <- if (length(args) > 1) as.integer(args[2]) else 1L
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gp-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages({library(frmtmb); library(brms)})
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")),
    "brms", as.character(packageVersion("brms")), "\n")
set.seed(5006)
n <- 60
d <- data.frame(x1 = sort(runif(n, 0, 10)), x2 = runif(n, 0, 10))
d$y <- sin(d$x1) + 0.2 * rnorm(n)
forms <- list(
  two_k = y ~ gp(x1, k = 10) + gp(x1, k = 5),
  exact_k = y ~ gp(x1) + gp(x1, k = 5),
  two_exact = y ~ gp(x1) + gp(x1),
  two_cov = y ~ gp(x1) + gp(x1, cov = "matern32"),
  pair = y ~ gp(x1, x2, k = 5) + gp(x1, k = 5))
for (nm in names(forms)) {
  fo <- forms[[nm]]
  cat("=====", nm, deparse(fo), "\n")
  sc <- tryCatch(brms::stancode(fo, data = d, family = gaussian()),
                 error = function(e) e)
  if (inherits(sc, "error")) {
    cat("BRMS stancode ERROR", conditionMessage(sc), "\n")
  } else {
    pl <- grep("(sdgp|lscale|zgp)_", strsplit(sc, "\n")[[1]], value = TRUE)
    cat("BRMS stancode lines:\n"); cat(paste0("  ", trimws(pl)), sep = "\n")
  }
  if (fitb) {
    bf_ <- tryCatch(suppressWarnings(brms::brm(fo, data = d, family = gaussian(),
                    chains = 1, iter = 300, warmup = 150, refresh = 0, seed = 1,
                    silent = 2)), error = function(e) e)
    if (inherits(bf_, "error")) {
      cat("BRMS fit ERROR", conditionMessage(bf_), "\n")
    } else {
      v <- brms::variables(bf_)
      cat("BRMS variables:", paste(grep("^(sdgp|lscale)_", v, value = TRUE), collapse = " "), "\n")
      cat("BRMS zgp:", paste(unique(sub("\\[.*", "", grep("^zgp_", v, value = TRUE))), collapse = " "), "\n")
      h <- tryCatch(brms::hypothesis(bf_, paste0(grep("^sdgp_", v, value = TRUE)[1], " > 0")),
                    error = function(e) e)
      cat("BRMS hypothesis on first sdgp:", if (inherits(h, "error")) conditionMessage(h) else "ok", "\n")
    }
  }
  ff <- tryCatch(suppressWarnings(suppressMessages(frm(fo, data = d, family = gaussian()))),
                 error = function(e) e)
  if (inherits(ff, "error")) { cat("FRM ERROR", conditionMessage(ff), "\n"); next }
  tl <- frmtmb:::gp_theta_labels(ff, names(ff$estimates$theta) %||%
                                   paste0("theta", seq_along(ff$estimates$theta)))
  cat("FRM theta labels:", paste(tl, collapse = " "), "\n")
  cat("FRM blocks:", paste(vapply(ff$frame$re_blocks, function(b)
    paste0(b$covstruct, ":", b$group_name), ""), collapse = " "), "\n")
  h <- tryCatch(suppressWarnings(frmtmb::hypothesis(ff, paste0(tl[1], " > 0"))),
                error = function(e) e)
  cat("FRM hypothesis", tl[1], ":", if (inherits(h, "error")) conditionMessage(h) else "ok", "\n")
}
cat("DONE\n")
