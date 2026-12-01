# The NEWS sections of frmtmb 0.85.0 and its changed extensions, built from
# each lane's own development section (read from the lane trees), grouped
# by subject. Rerunnable: the released sections are read from 00c68f48,
# never from this script's output. Adapted from dev/rel084-news.R.
#
#   Rscript dev/rel085-news.R
#
# NEWS carries no lane names, so the lane of each group is named only here:
# parity3: Methods, Autocorrelation, Documentation; slopecenter: Random
# slopes far from zero; cumse and quadanchor: Convergence and standard
# errors; smoothsd and nlpole: Fitting; aldglobal: asym_laplace() and
# quantile_elf(); quadanchor: Families; gratia: Curve inference.
# Extensions: frmtmb.spatial (parity3's bullet plus the floor), and the
# floors of frmtmb.sample, frmtmb.ode and frmtmb.survival, whose tests read
# the new shape of ranef() (parity3). The consolidation's own edits: the
# smoothsd wording of its short check 3 and its 100-column line; "before"
# in place of a version number in slopecenter's bullets; the reader of
# the joint covariance that replaced `ranef(condVar = TRUE)`; the release
# review's F1 sentence on the sparse route of a centered fit.
R <- "C:/Users/adf44/source/r"
REL <- file.path(R, "frmtmb-wt-rel085")
BASE <- "00c68f48"
Sys.setenv(GIT_OPTIONAL_LOCKS = "0")
rl <- function(p) sub("\r$", "", readLines(p, warn = FALSE))
wr <- function(x, p) {
  con <- file(p, open = "wb")
  on.exit(close(con))
  writeLines(x, con, sep = "\r\n")
}
git_show <- function(rev, f) {
  sub("\r$", "", system2("git", c("-C", REL, "show", paste0(rev, ":", f)),
                         stdout = TRUE))
}
# a lane's development section: the lines above its first released heading
dev_part <- function(lane, f) {
  x <- rl(file.path(R, paste0("frmtmb-wt-", lane), f))
  rel <- grep("^# \\S+ [0-9]", x)[1L]
  stopifnot(grepl("\\(development version\\)$", x[1L]))
  stopifnot(identical(x[rel:length(x)], git_show(BASE, f)))
  x <- x[seq_len(rel - 1L)][-1L]
  nz <- which(nzchar(trimws(x)))
  x[min(nz):max(nz)]
}
# "## Heading" -> lines under it (blank-trimmed)
sections <- function(x) {
  h <- grep("^## ", x)
  stopifnot(length(h) >= 1L, h[1L] == 1L)
  ends <- c(h[-1L] - 1L, length(x))
  out <- list()
  for (i in seq_along(h)) {
    body <- x[(h[i] + 1L):ends[i]]
    nz <- which(nzchar(trimws(body)))
    out[[sub("^## ", "", x[h[i]])]] <- body[min(nz):max(nz)]
  }
  out
}
# replace an exact run of lines once, or stop
swap <- function(x, old, new) {
  n <- length(old)
  hit <- which(vapply(seq_len(length(x) - n + 1L), function(i)
    identical(x[i:(i + n - 1L)], old), logical(1)))
  if (length(hit) != 1L) stop("swap: ", length(hit), " matches of ", old[1L])
  c(x[seq_len(hit - 1L)], new, x[-seq_len(hit + n - 1L)])
}

# ---- core ----
order <- list(
  "Methods" = "parity3",
  "Random slopes far from zero" = "slopecenter",
  "Convergence and standard errors" = c("cumse", "quadanchor"),
  "Fitting" = c("smoothsd", "nlpole"),
  "asym_laplace() and quantile_elf()" = "aldglobal",
  "Families" = "quadanchor",
  "Autocorrelation" = "parity3",
  "Curve inference" = "gratia",
  "Documentation" = "parity3")
secs <- list()
lanes <- unique(unlist(order))
for (l in lanes) {
  s <- sections(dev_part(l, "NEWS.md"))
  for (nm in names(s)) {
    if (!l %in% order[[nm]]) {
      stop("lane ", l, " has a section not in the plan: ", nm)
    }
    secs[[nm]] <- c(secs[[nm]], if (length(secs[[nm]])) "", s[[nm]])
  }
}
stopifnot(setequal(names(secs), names(order)))
# smoothsd short check 3: the side is read at up to three points, and
# the line of 100 columns
secs[["Fitting"]] <- swap(
  secs[["Fitting"]],
  c("  The side is read off the likelihood at one point, so it does not",
    "  depend on y's units. It keeps the higher maximum. The likelihood of a smooth's sd can have a local",
    "  maximum on one side of the boundary below a higher one on the other,"),
  c("  The side is read off the likelihood at one point, or at up to three",
    "  where it is not finite, so it does not depend on y's units. It keeps",
    "  the higher maximum. The likelihood of a smooth's sd can have a local",
    "  maximum on one side of the boundary below a higher one on the other,"))
rs <- secs[["Random slopes far from zero"]]
rs <- swap(rs,
  c("  term's columns that do not qualify leave of it. With an intercept",
    "  alone this is the rule of 0.84.0. With a treatment indicator it also"),
  c("  term's columns that do not qualify leave of it. With an intercept",
    "  alone this is the earlier rule. With a treatment indicator it also"))
# ranef(condVar = ) is removed in this release (the Methods section)
rs <- swap(rs,
  c("* The joint covariance of such a term's group effects, which in-sample",
    "  predictions and `ranef(condVar = TRUE)` read, is taken in the",
    "  centered coordinates too and mapped back exactly, at its first",
    "  reader, so `summary()` and `vcov()` do not pay for it. On"),
  c("* The joint covariance of such a term's group effects, which in-sample",
    "  predictions and the `Est.Error` of `ranef()` and `coef()` read, is",
    "  taken in the centered coordinates too and mapped back exactly, at its",
    "  first reader, so `summary()` and `vcov()` do not pay for it. On"))
rs <- swap(rs,
  "  with no warning, and so do they under a prior. On 0.84.0 the fitted",
  "  with no warning, and so do they under a prior. Before, the fitted")
rs <- swap(rs,
  "  0.64 s against 2.9 to 3.4 s on 0.84.0, because the products of the",
  "  0.64 s against 2.9 to 3.4 s before, because the products of the")
rs <- swap(rs,
  "  on the calibration grids of 0.84.0 (36 before); out of sample, 13 of",
  "  on the calibration grids (36 before); out of sample, 13 of")
secs[["Random slopes far from zero"]] <- rs
# the release review (dev/reviews/2026-12-01-rel085.md), F1: a centered
# fit holds its covariance as a factor and reads the sparse route
secs[["Methods"]] <- swap(
  secs[["Methods"]],
  c("  `options(frmtmb.ranef_dense_max = )` parameters (8000); above that",
    "  the columns are `NA` with a warning (class `frmtmb_ranef_dense`)."),
  c("  `options(frmtmb.ranef_dense_max = )` parameters (8000); above that",
    "  the columns are `NA` with a warning (class `frmtmb_ranef_dense`).",
    "  A fit with a random slope that autoscale centers holds its",
    "  covariance as a factor of the centered coordinates; where nothing",
    "  was repaired, it reads the centered joint precision by sparse",
    "  solves too."))
out <- c("# frmtmb 0.85.0", "")
for (nm in names(order)) {
  out <- c(out, paste("##", nm), "", secs[[nm]], "")
}
left <- grep("0[.][0-9]+[.][0-9]|dev/|lane ", out, value = TRUE)
left <- grep("gratia 0[.]1[12]|^  0[.]12[.]1 or later", left, value = TRUE,
             invert = TRUE)
if (length(left)) cat("CHECK (version, dev/ or lane):", left, sep = "\n  ")
wide <- out[nchar(out) > 80]
if (length(wide)) stop("over 80 columns: ", wide[1L])
wr(c(out, git_show(BASE, "NEWS.md")), file.path(REL, "NEWS.md"))
cat("core:", sum(grepl("^\\* ", out)), "bullets,",
    sum(grepl("^\\* BREAKING", out)), "BREAKING,", length(order), "sections\n")

# ---- extensions ----
needs <- c(
  "frmtmb.spatial" = "Needs frmtmb 0.85.0, whose `ranef()` reads the conditional",
  "frmtmb.sample" = "Needs frmtmb 0.85.0: its tests read `ranef()` and `coef()` in",
  "frmtmb.ode" = "Needs frmtmb 0.85.0: a test reads `ranef()` in",
  "frmtmb.survival" = "Needs frmtmb 0.85.0: its tests read `ranef()` in")
more <- list(
  "frmtmb.spatial" = c(
    "standard deviations of a `car()` field through its centering map and",
    "no longer reads the slot that `car()` registered."),
  "frmtmb.sample" = c(
    "brms's shape, one array per grouping factor. No change to the",
    "package's code."),
  "frmtmb.ode" = c(
    "brms's shape, one array per grouping factor. No change to the",
    "package's code."),
  "frmtmb.survival" = c(
    "brms's shape, one array per grouping factor. No change to the",
    "package's code."))
ver <- c("frmtmb.spatial" = "0.5.1", "frmtmb.sample" = "0.30.1",
         "frmtmb.ode" = "0.7.5", "frmtmb.survival" = "0.4.1")
for (p in names(ver)) {
  f <- file.path("extensions", p, "NEWS.md")
  x <- c(needs[[p]], more[[p]])
  if (p == "frmtmb.spatial") x <- c(x, "", dev_part("parity3", f))
  stopifnot(all(nchar(x) <= 80))
  wr(c(paste("#", p, ver[[p]]), "", x, "", git_show(BASE, f)),
     file.path(REL, f))
  cat(p, ver[[p]], ":", sum(grepl("^\\* ", x)), "bullets\n")
}
cat("NEWS DONE\n")
