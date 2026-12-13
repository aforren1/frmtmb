# Lane sedrop (round R1): run R2 of lane dcert's dev/dcert-repro.R
# (source C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/dcert-repro.R, copied
# as dev/sedrop-repro.R; this file is its R2 section unchanged, with the
# library chosen by the first argument).
#   Rscript dev/sedrop-repro-r2.R before|after
# R2  nonlinear alias: the flat-direction warning removes the boundary
#     message of a group sd it does not name. Own data: the first seed of
#     77 to 96 whose control fit (no alias) gets the boundary message;
#     then 20 ulp draws of x for the alias model and its control.
arm <- commandArgs(TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r29",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "after")) libs <- c("C:/Users/adf44/source/r/wt-sedrop-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "\n")
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")

grab <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(expr,
    warning = function(x) {
      w[[length(w) + 1L]] <<- x; invokeRestart("muffleWarning")
    },
    message = function(x) {
      m[[length(m) + 1L]] <<- x; invokeRestart("muffleMessage")
    })
  list(value = v, w = w, m = m)
}
cls <- function(L) paste(vapply(L, function(x) class(x)[1L], ""),
                         collapse = ",")
said <- function(r) paste0("w=[", cls(r$w), "] m=[", cls(r$m), "]")
lost_of <- function(f) {
  an <- f$cache$se_fit_an %||% f$cache$se_analysis
  l <- an$lost
  if (!length(l)) return("none")
  paste(sort(unique(unname(l))), collapse = "/")
}
has_boundary <- function(r) {
  any(vapply(r$m, inherits, NA, "frmtmb_boundary_fit"))
}

## ---- R2 -----------------------------------------------------------------
mk2 <- function(seed) {
  set.seed(seed)
  n <- 240
  d <- data.frame(x = runif(n, -1, 1), g = factor(sample(1:15, n, TRUE)))
  d$y <- 2 - 0.7 * d$x + rnorm(n, 0, 0.4)
  d
}
fA <- bf(y ~ a + b + c * x, a ~ 1 + (1 | g), b + c ~ 1, nl = TRUE)
fC <- bf(y ~ a + c * x, a ~ 1 + (1 | g), c ~ 1, nl = TRUE)
cat("\n== R2 nonlinear alias + group sd at 0\n")
seed2 <- NA
for (s in 77:96) {
  r <- grab(frm(fC, data = mk2(s)))
  cat("seed", s, "control", said(r), "\n")
  if (has_boundary(r)) { seed2 <- s; break }
}
cat("R2 seed:", seed2, "\n")
if (!is.na(seed2)) {
  d2 <- mk2(seed2)
  tA <- tC <- character(0)
  for (k in 1:20) {
    dk <- d2
    dk$x <- d2$x * (1 + 2e-15 * k)
    rA <- grab(frm(fA, data = dk))
    rC <- grab(frm(fC, data = dk))
    tA <- c(tA, paste0(said(rA), " se_explained=",
                       format(rA$value$cache$se_explained), " lost=",
                       lost_of(rA$value)))
    tC <- c(tC, said(rC))
    if (k == 1L) {
      cat(sprintf("alias   obj=%.10g\ncontrol obj=%.10g\n",
                  rA$value$opt$objective, rC$value$opt$objective))
      if (length(rA$w)) {
        cat("alias warning class:", paste(class(rA$w[[1L]]), collapse = ","),
            "\n  text:", substr(conditionMessage(rA$w[[1L]]), 1L, 160L), "\n")
      }
      for (x in rA$m) {
        cat("alias message:", class(x)[1L], ":",
            substr(conditionMessage(x), 1L, 160L), "\n")
      }
      an <- rA$value$cache$se_fit_an %||% rA$value$cache$se_analysis
      cat("alias lost:", paste(names(an$lost), an$lost, sep = ":",
                               collapse = " "), "\n")
      cat("alias named:", format(rA$value$cache$se_explained_named), "\n")
    }
  }
  cat("alias model, 20 ulp draws:\n"); print(table(tA))
  cat("control model, 20 ulp draws:\n"); print(table(tC))
  cat("R2 boundary beside the alias warning:",
      sum(grepl("frmtmb_boundary_fit", tA) & grepl("w=\\[frmtmb_warning", tA)),
      "of", length(tA), "\n")
}
cat("done\n")
