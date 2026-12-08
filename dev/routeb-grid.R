# Lane routeb: the default (D) alone on the slopecenter calibration grids
# (calib, calib2: the cells of dev/slopecenter-calib.R and -calib2.R at
# c5198119, gaussian and poisson, both forms) and on the slopes2 grids
# (sweep: the review's designs of dev/reviews/slopes2-rv-bulk.R, seeds 1
# to 20; lane: outlier_dose, year_zero30 and outfar, seeds 1 to 40, as
# dev/slopes2-ms.R builds them), per library, for a before and after
# comparison (dev/routeb-gridcmp.R). Per fit: logLik, the point
# re-evaluated on the centered tape, the code, the warning and message
# classes, route (b) and its boundary branch, every standard error of
# vcov() and of VarCorr() at full precision, and the elapsed time.
# Usage: Rscript dev/routeb-grid.R <lib|r28|r27> <out.tsv> <calib|calib2|sweep|lane> [gau|pois] [id regex]
a <- commandArgs(TRUE)
arm <- a[1]
out <- a[2]
grid <- a[3]
fam <- if (length(a) > 3) a[4] else "gau"
.libPaths(c(if (arm == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            if (arm == "r27") "C:/Users/adf44/source/r/rellib-r27" else
              "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", arm, "grid", grid, fam, "frmtmb",
    as.character(packageVersion("frmtmb")), "lib:",
    dirname(find.package("frmtmb")), "\n")
cases <- list()
if (grid %in% c("calib", "calib2")) {
  cells <- list()
  if (grid == "calib") {
    for (c0 in c(0.1, 1, 10, 100, 1000))
      for (r in c(1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3, 1))
        cells[[length(cells) + 1L]] <- list(design = "unc", c0 = c0, r = r)
    for (s in c(1, 3, 10, 30))
      cells[[length(cells) + 1L]] <- list(design = "year", c0 = 2000,
                                          r = s / 2000)
    for (r in c(0.01, 0.03, 0.1, 0.3))
      cells[[length(cells) + 1L]] <- list(design = "dose", c0 = 1, r = r)
    cells[[length(cells) + 1L]] <- list(design = "twonz", c0 = 1, r = NA)
    cells[[length(cells) + 1L]] <- list(design = "ulpind", c0 = 0.3, r = NA)
    for (c0 in c(1, 10, 100))
      cells[[length(cells) + 1L]] <- list(design = "binlev", c0 = c0, r = NA)
    seeds <- 1:5
  } else {
    for (rho in c(2, 3, 4, 5, 7)) {
      r <- 1 / sqrt(rho^2 - 1)
      for (c0 in c(1, 10, 1000))
        cells[[length(cells) + 1L]] <- list(design = "unc", c0 = c0, r = r)
      cells[[length(cells) + 1L]] <- list(design = "dose", c0 = 1, r = r)
    }
    for (c0 in c(0.5, 1, 2, 3))
      cells[[length(cells) + 1L]] <- list(design = "binlev", c0 = c0, r = NA)
    seeds <- 1:10
  }
  mk <- function(cell, seed) {
    set.seed(seed)
    n <- 300
    g <- factor(rep(1:20, each = 15))
    trt <- rep(c(TRUE, FALSE), length.out = n)
    z <- rnorm(n)
    b0 <- rnorm(20, 0, 0.5)[g]
    b1 <- rnorm(20, 0, 0.5)[g]
    c0 <- cell$c0
    r <- cell$r
    x <- switch(cell$design,
      unc = c0 + r * c0 * z,
      year = c0 + r * c0 * z,
      dose = ifelse(trt, 1 + r * z, 0),
      twonz = ifelse(trt, sample(c(1, 1.01), n, TRUE), 0),
      ulpind = ifelse(trt, sample(c(0.3, 0.1 * 3), n, TRUE), 0),
      binlev = c0 + trt + 0.01 * z)
    eta <- if (cell$design %in% c("dose", "twonz", "ulpind")) {
      0.5 + b0 + (0.3 + b1) * x
    } else if (cell$design == "binlev") {
      0.5 + b0 + (0.3 + b1) * (x - c0)
    } else {
      0.5 + b0 + b1 * z + 0.3 * z
    }
    y <- if (fam == "gau") eta + rnorm(n) else rpois(n, exp(eta))
    data.frame(g = g, x = x, y = y)
  }
  fm <- if (fam == "gau") gaussian() else poisson()
  for (cell in cells) for (fo in c("y ~ 1 + (1 + x | g)", "y ~ x + (1 + x | g)"))
    for (seed in seeds) {
      cases[[length(cases) + 1L]] <- list(
        id = paste(grid, fam, cell$design, cell$c0, signif(cell$r, 4),
                   if (grepl("^y ~ x", fo)) "x" else "1", seed),
        data = local({
          cl <- cell
          sd <- seed
          function() mk(cl, sd)
        }), form = stats::as.formula(fo), family = fm)
    }
} else if (grid == "sweep") {
  src <- readLines("dev/reviews/slopes2-rv-bulk.R")
  i <- grep("^std <- function", src)
  j <- grep("^nms <- ", src) - 1L
  eval(parse(text = src[i:j]))
  for (nm in names(designs)) for (seed in 1:20) {
    cases[[length(cases) + 1L]] <- list(
      id = paste(grid, nm, seed),
      data = local({
        dd <- designs[[nm]]
        sd <- seed
        function() dd$data(sd)
      }), form = designs[[nm]]$form, family = gaussian())
  }
} else {
  source("dev/slopes2-designs.R")
  designs$outfar <- designs$outlier_dose
  designs$outfar$data <- function(seed) {
    d <- designs$outlier_dose$data(seed)
    d$x[c(7, 150, 290)] <- 5000
    d
  }
  for (nm in c("outlier_dose", "year_zero30", "outfar")) for (seed in 1:40) {
    cases[[length(cases) + 1L]] <- list(
      id = paste(grid, nm, seed),
      data = local({
        dd <- designs[[nm]]
        sd <- seed
        function() dd$data(sd)
      }), form = designs[[nm]]$form, family = designs[[nm]]$family)
  }
}
# probe mode (a fifth argument, a regular expression of case ids): per
# matching case, the default and the twin on the column standardized by
# its mean and sd, each condition word for word, and the relative
# difference of fitted() errors (with and without the group effects), the
# slope's sd error (in the twin's units) and sigma's error from the twin's
if (length(a) > 4) {
  held <- function(expr) {
    out <- character(0)
    v <- withCallingHandlers(expr, warning = function(x) {
      out <<- c(out, paste("W", class(x)[1], conditionMessage(x)))
      invokeRestart("muffleWarning")
    }, message = function(x) {
      out <<- c(out, paste("M", class(x)[1], conditionMessage(x)))
      invokeRestart("muffleMessage")
    })
    list(v = v, c = out)
  }
  rel <- function(x, y) {
    if (!identical(is.finite(x), is.finite(y))) return(Inf)
    ok <- is.finite(x)
    if (!any(ok)) return(0)
    max(abs(x[ok] - y[ok])) / max(abs(y[ok]))
  }
  q <- function(expr) suppressWarnings(suppressMessages(expr))
  for (cs in cases[grepl(a[5], vapply(cases, `[[`, "", "id"))]) {
    d <- cs$data()
    s <- stats::sd(d$x)
    dz <- d
    dz$x <- (d$x - mean(d$x)) / s
    f <- held(frm(cs$form, data = d, family = cs$family))
    z <- held(frm(cs$form, data = dz, family = cs$family))
    vf <- q(VarCorr(f$v))
    vz <- q(VarCorr(z$v))
    sdf <- vf$g$sd["x", "Est.Error"] * s
    sdz <- vz$g$sd["x", "Est.Error"]
    sgf <- if (!is.null(vf$residual__)) vf$residual__$sd[1, "Est.Error"] else NA
    sgz <- if (!is.null(vz$residual__)) vz$residual__$sd[1, "Est.Error"] else NA
    cat(sprintf(paste("%s | rb %s%s | ll-twin %.2e | rel to twin: fitted se",
                      "%.2e, pop se %.2e, sd_x se %.2e (%.4g vs %.4g), sigma se",
                      "%.2e | lost [%s] twin [%s]\n"),
                cs$id, !is.null(f$v$opt$prefit_point),
                if (isTRUE(f$v$opt$prefit_point$boundary)) "B" else "",
                as.numeric(logLik(f$v)) - as.numeric(logLik(z$v)),
                rel(q(fitted(f$v))[, 2], q(fitted(z$v))[, 2]),
                rel(q(fitted(f$v, re_formula = NA))[, 2],
                    q(fitted(z$v, re_formula = NA))[, 2]),
                rel(sdf, sdz), sdf, sdz, rel(sgf, sgz),
                paste(names(ns$sdr_of(f$v)$se_lost), ns$sdr_of(f$v)$se_lost,
                      collapse = ","),
                paste(names(ns$sdr_of(z$v)$se_lost), ns$sdr_of(z$v)$se_lost,
                      collapse = ",")))
    cat("  D:", paste(gsub("\n", " ", f$c), collapse = "\n     "), "\n")
    cat("  Z:", paste(gsub("\n", " ", z$c), collapse = "\n     "), "\n")
  }
  cat("PROBE DONE\n")
  quit(save = "no")
}
hdr <- !file.exists(out)
for (cs in cases) {
  d <- cs$data()
  wc <- character(0)
  mc <- character(0)
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(
    tryCatch(frm(cs$form, data = d, family = cs$family),
             error = function(e) e),
    warning = function(w) {
      wc <<- c(wc, class(w)[1])
      invokeRestart("muffleWarning")
    }, message = function(m) {
      mc <<- c(mc, class(m)[1])
      invokeRestart("muffleMessage")
    })
  el <- proc.time()[["elapsed"]] - t0
  if (inherits(f, "error")) {
    row <- data.frame(arm = arm, id = cs$id, ll = NA, llc = NA, code = NA,
                      w = paste("ERROR", substr(conditionMessage(f), 1, 60)),
                      m = "", rb = NA, rbb = NA, se = "", vcse = "", el = el)
  } else {
    llc <- tryCatch({
      ct <- ns$centered_tape(f)
      -as.numeric(ct$obj$fn(ct$pc))
    }, error = function(e) NA_real_)
    if (!length(llc)) llc <- NA_real_
    se <- tryCatch(suppressWarnings(suppressMessages(sqrt(diag(vcov(f))))),
                   error = function(e) NA)
    vc <- tryCatch(suppressWarnings(suppressMessages({
      v <- VarCorr(f)
      unlist(lapply(v, function(e) e$sd[, "Est.Error"]))
    })), error = function(e) NA)
    row <- data.frame(arm = arm, id = cs$id, ll = as.numeric(logLik(f)),
                      llc = llc, code = f$opt$convergence,
                      w = paste(wc, collapse = ","),
                      m = paste(mc, collapse = ","),
                      rb = !is.null(f$opt$prefit_point),
                      rbb = isTRUE(f$opt$prefit_point$boundary),
                      se = paste(format(se, digits = 17), collapse = ","),
                      vcse = paste(format(vc, digits = 17), collapse = ","),
                      el = el)
  }
  utils::write.table(row, out, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = hdr, append = !hdr)
  hdr <- FALSE
}
cat("DONE", length(cases), "cases\n")
