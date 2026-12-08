# Review of lane slopes2: designs where the bulk ratio may decide wrong.
# Per design and seed: the twin on a column the model absorbs (ref), the
# default (D), and on the base arm also autoscale = FALSE (F). Arm lib1 is
# the lane build with autoscale_slope_ratio set to 1 (engage on every
# qualifying column) as a threshold-free alternative.
# Usage: Rscript dev/reviews/slopes2-rv-bulk.R <base|lib|lib1> <out.tsv> <designs> <seeds>
a <- commandArgs(TRUE)
arm <- a[1]
out <- a[2]
seeds <- eval(parse(text = a[4]))
.libPaths(c(if (arm != "base") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
if (arm %in% c("lib1", "rob")) assignInNamespace("autoscale_slope_ratio", 1, "frmtmb")
if (arm == "rob") {
  # center and scale on the bulk (median, MAD) where the block's other
  # column is its intercept alone and the MAD is positive
  orig_center_on <- ns$autoscale_center_on
  rob_center_on <- function(zr, base) {
    pl <- orig_center_on(zr, base)
    s <- stats::mad(zr)
    if (length(base) == 1L && length(unique(base[[1]])) == 1L &&
          is.finite(s) && s > 0) {
      return(list(coef = stats::median(zr) / base[[1]][1], s = s))
    }
    pl
  }
  environment(rob_center_on) <- ns
  assignInNamespace("autoscale_center_on", rob_center_on, "frmtmb")
}
std <- function(x) (x - mean(x)) / sd(x)
gen <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  z2 <- rnorm(300)
  b0 <- rnorm(20, 0, 0.5)
  b1 <- rnorm(20, 0, 0.5)
  b2 <- rnorm(20, 0, 0.5)
  e <- rnorm(300)
  ht <- rt(300, df = 1) * 20
  list(g = g, z = z, z2 = z2, b0 = b0, b1 = b1, b2 = b2, e = e, ht = ht,
       i = seq_len(300))
}
ystd <- function(b) 0.5 + b$b0[b$g] + (0.3 + b$b1[b$g]) * b$z + b$e
mk <- function(xfun, form, ref = function(d) { d$x <- std(d$x); d },
               yfun = ystd) {
  list(data = function(seed) {
    b <- gen(seed)
    data.frame(g = b$g, h = factor(as.integer(b$g) > 10), x = xfun(b),
               x2 = b$z2, y = yfun(b))
  }, form = form, ref = ref)
}
f1 <- y ~ 1 + (1 + x | g)
f2 <- y ~ x + (1 + x | g)
designs <- list(
  # half near 0, half far: the median jumps across at 50 percent
  bimod45 = mk(function(b) ifelse(b$i %% 20 < 9, 0, 10) + 0.3 * b$z, f1),
  bimod55 = mk(function(b) ifelse(b$i %% 20 < 11, 0, 10) + 0.3 * b$z, f1),
  # a calendar year with a block of zeros of 45, 55 and 70 percent: MAD 0
  # above 50 percent
  yz45 = mk(function(b) ifelse(b$i %% 20 < 9, 0, 2000 + 3 * b$z), f1),
  yz55 = mk(function(b) ifelse(b$i %% 20 < 11, 0, 2000 + 3 * b$z), f1),
  yz70 = mk(function(b) ifelse(b$i %% 20 < 14, 0, 2000 + 3 * b$z), f1),
  # three rows at 5000: the mean and sd follow them, so centering on the
  # mean leaves the bulk far out after standardizing
  outfar = mk(function(b) { x <- 5 + 0.1 * b$z; x[c(7, 150, 290)] <- 5000; x },
              f2),
  # heavy tails: 5 percent of rows Cauchy * 20 around a dose at 5
  cauchy = mk(function(b) {
    w <- b$z
    k <- b$i %% 20 == 0
    w[k] <- b$ht[k]
    5 + 0.1 * w
  }, f2),
  # a slope block with no intercept: engaging can only scale
  noint = mk(function(b) { x <- 5 + 0.1 * b$z; x[c(7, 150, 290)] <- 50; x },
             y ~ x + (0 + x | g),
             ref = function(d) { d$x <- d$x / sd(d$x); d },
             yfun = function(b) 0.5 + (0.3 + b$b1[b$g]) * b$z + b$e),
  # two slopes on one term, one bulk-far (outlier dose), one near 0
  two = mk(function(b) { x <- 5 + 0.1 * b$z; x[c(7, 150, 290)] <- 50; x },
           y ~ x + x2 + (1 + x + x2 | g),
           yfun = function(b) 0.5 + b$b0[b$g] + (0.3 + b$b1[b$g]) * b$z +
             b$b2[b$g] * b$z2 + b$e),
  # gr(by =): a year with 30 percent zeros in each level of h
  grby = mk(function(b) ifelse(b$i %% 10 < 3, 0, 2000 + 3 * b$z),
            y ~ 1 + (1 + x | gr(g, by = h))),
  # must not move: bulk at 0 with three far rows, and a plain column
  near0 = mk(function(b) { x <- 0.1 * b$z; x[c(7, 150, 290)] <- 50; x }, f2),
  plain = mk(function(b) b$z, f2)
)
nms <- if (a[3] == "all") names(designs) else strsplit(a[3], ",")[[1]]
run1 <- function(expr) {
  wt <- character(0)
  bd <- 0L
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(w) {
      wt <<- c(wt, substr(conditionMessage(w), 1, 60))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      if (grepl("^Boundary", conditionMessage(m))) bd <<- bd + 1L
      invokeRestart("muffleMessage")
    })
  el <- proc.time()[["elapsed"]] - t0
  if (inherits(f, "error")) {
    return(list(fit = NULL, ll = NA, nw = NA, bd = NA, el = el,
                wt = conditionMessage(f)))
  }
  list(fit = f, ll = as.numeric(logLik(f)), nw = length(wt), bd = bd, el = el,
       wt = paste(gsub("[\t\n]", " ", wt), collapse = " || "))
}
ratio_of <- function(form, d) {
  fr <- tryCatch(frm(form, data = d, dry_run = "frame"), error = function(e) NULL)
  pl <- tryCatch(ns$autoscale_plan(fr), error = function(e) NULL)
  r <- unlist(lapply(pl, function(e) lapply(e$z, function(q) q$ratio)))
  if (length(r)) paste(format(r, digits = 4), collapse = ",") else NA
}
sefp <- function(f) {
  if (is.null(f)) return(NA)
  s <- tryCatch(sqrt(diag(vcov(f))), error = function(e) NA)
  paste(format(s, digits = 6), collapse = ",")
}
hdr <- !file.exists(out)
for (nm in nms) for (seed in seeds) {
  ds <- designs[[nm]]
  d <- ds$data(seed)
  rr <- run1(frm(ds$form, data = ds$ref(d)))
  rD <- run1(frm(ds$form, data = d))
  rF <- if (arm == "base") {
    run1(frm(ds$form, data = d, control = frmtmb_control(autoscale = FALSE)))
  } else list(ll = NA, nw = NA, bd = NA, wt = "")
  row <- data.frame(arm = arm, design = nm, seed = seed, ratio = ratio_of(ds$form, d),
    ll_ref = rr$ll, ll_D = rD$ll, ll_F = rF$ll, w_ref = rr$nw, w_D = rD$nw,
    w_F = rF$nw, bd_D = rD$bd, bd_F = rF$bd,
    as_D = isTRUE(rD$fit$autoscaled), conv_D = if (!is.null(rD$fit)) rD$fit$opt$convergence else NA,
    el_D = round(rD$el, 2),
    par_D = if (!is.null(rD$fit)) paste(format(rD$fit$opt$par, digits = 17), collapse = ",") else NA,
    se_D = sefp(rD$fit), wt_D = rD$wt, wt_F = rF$wt)
  utils::write.table(row, out, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = hdr, append = !hdr)
  hdr <- FALSE
  cat(nm, seed, "done", round(rD$el, 1), "\n")
}
cat("DONE\n")
