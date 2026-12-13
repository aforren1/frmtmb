# Lane dcond (design round d089), phase 1a, item 3: summary of the
# calibration harvest with the version 2 instrument (punch round 1):
# dev/dcond-out/harvest2/*.rds from dev/dcond-harvest2.sh. Version 1's
# summary is dev/dcond-out/summary-v1.txt and its harvest
# dev/dcond-out/harvest/. Writes dev/design-d089/dcond-scale.tsv (one row
# per fit and coordinate system) and dev/dcond-out/per-fit.tsv, and prints
# the tables the findings quote, between BEGIN/END markers.
#
# Per fit and system (dev/dcond-measure-lib.R, version 2):
#   not built   the system could not be built (a start Hessian that is
#               not finite, no design basis); counted apart, never as
#               resolved
#   failed      built, but the measured matrix is not finite
#   below       a direction that is not flat whose measured eigenvalue is
#               off by more than 25 percent, or does not repeat
#   flat        a direction with no curvature distinguishable from 0
#   resolved    built, finite, and no direction below (flat ones allowed)
# A fit "has a flat direction" when any system finds one: the curvature
# along that direction is measured to be 0 within its uncertainty, a
# property of the likelihood whatever the coordinates.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
options(width = 220)
fs <- sort(Sys.glob("dev/dcond-out/harvest2/*.rds"))
sys <- c("natural", "units", "optimizer", "design", "jacobi_opt",
         "jacobi_start", "white_start", "package")
src <- list()
rows <- list()
ctx <- list()
keep <- c("id", "np", "system", "built", "finite", "kappa", "kappa_capped",
          "kappa_dir", "kappa_ref", "nneg", "nbelow", "nflat", "nunmeas",
          "nfull", "maxerr", "same_as", "note", "t_grad", "t_measure")
for (f in fs) {
  h <- readRDS(f)
  src[[f]] <- data.frame(
    source = basename(h$source), mode = h$mode,
    run = paste(names(h$run), h$run, sep = "=", collapse = " "),
    captured = h$captured, measured = h$measured,
    seconds = round(h$seconds), stringsAsFactors = FALSE)
  for (id in names(h$rows)) {
    r <- h$rows[[id]]
    for (k in setdiff(keep, names(r))) r[[k]] <- NA
    rows[[id]] <- r[, keep]
    if (!is.null(h$ctx[[id]])) ctx[[id]] <- h$ctx[[id]]
  }
}
src <- do.call(rbind, src)
rows <- do.call(rbind, rows)
ctx <- do.call(rbind, ctx)
rownames(rows) <- NULL
tab <- merge(rows, ctx[, setdiff(names(ctx), "np")], by = "id", all.x = TRUE)
tab$source <- sub("#.*", "", tab$id)
tab <- tab[order(tab$source, as.integer(sub(".*#", "", tab$id)),
                 match(tab$system, sys)), ]
dir.create("dev/design-d089", showWarnings = FALSE)
utils::write.table(tab, "dev/design-d089/dcond-scale.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE, na = "")

cat("BEGIN sources\n")
print(src, row.names = FALSE)
cat("END source list\n")
cat("BEGIN totals\n")
for (md in c("test", "rd")) {
  s <- src[src$mode == md, ]
  cat(sprintf("%-4s sources %3d  fits captured %4d  measured %4d\n", md,
              nrow(s), sum(s$captured), sum(s$measured)))
}
cap <- src[src$captured > src$measured, c("source", "captured", "measured")]
cat("sources where the cap of 60 measured fits applied:", nrow(cap), "\n")
if (nrow(cap)) print(cap, row.names = FALSE)
cat("sources with a failed or erroring run:",
    sum(!grepl("failed=0 error=0|examples=ok", src$run)), "\n")
measured <- unique(tab$id[!is.na(tab$system)])
nt <- tab[is.na(tab$system), ]
cat("fits captured:", sum(src$captured), " measured:", sum(src$measured),
    " with system rows:", length(measured), " without (no outer",
    "parameter, over the time budget, or an error):", nrow(nt), "\n")
if (nrow(nt)) print(table(sub(":.*", "", nt$note)))
cat("END totals\n\n")

ok <- tab[tab$id %in% measured, ]
st <- function(x) {
  ifelse(!x$built %in% TRUE, "not built",
         ifelse(!x$finite %in% TRUE, "failed",
                ifelse(x$nbelow > 0, "below",
                       ifelse(x$nunmeas > 0, "incomplete", "resolved"))))
}
ok$status <- st(ok)
cat("BEGIN systems\n")
kt <- do.call(rbind, lapply(sys, function(s) {
  x <- ok[ok$system == s, ]
  k <- x$kappa[is.finite(x$kappa)]
  data.frame(system = s, fits = nrow(x),
             not_built = sum(x$status == "not built"),
             failed = sum(x$status == "failed"),
             below = sum(x$status == "below"),
             incomplete = sum(x$status == "incomplete"),
             resolved = sum(x$status == "resolved"),
             with_flat = sum(x$nflat > 0, na.rm = TRUE),
             unmeasured = sum(x$nunmeas > 0, na.rm = TRUE),
             kappa_capped = sum(x$kappa_capped %in% TRUE),
             log10_kappa_med = if (length(k)) round(stats::median(log10(k)), 1) else NA,
             log10_kappa_p90 = if (length(k)) round(stats::quantile(log10(k), 0.9), 1) else NA)
}))
print(kt, row.names = FALSE)
cat("status: resolved = built, finite, no direction below (flat allowed);",
    "kappa_capped = smallest eigenvalue within 100 x the eigenvalue",
    "rounding of the largest, so no condition number is reported\n")
cat("END systems\n\n")

w <- reshape(ok[, c("id", "system", "status", "nflat", "kappa", "kappa_dir")],
             idvar = "id", timevar = "system", direction = "wide")
w <- merge(ctx[, c("id", "family", "np", "nre", "REML", "quadrature",
                   "route_b", "basis", "units", "beta_whiten", "conv",
                   "conv_classes")], w, by = "id")
w$class <- paste0(ifelse(w$nre > 0, "RE", "noRE"),
                  ifelse(w$REML, "+REML", ""),
                  ifelse(w$quadrature, "+quad", ""),
                  ifelse(w$route_b, "+routeb", ""),
                  ifelse(w$basis, "+basis", ""),
                  ifelse(w$units, "+units", ""))
w$warned <- nzchar(w$conv_classes) | w$conv != 0
S <- function(s) w[[paste0("status.", s)]]
below <- function(s) S(s) %in% c("below", "failed")
built <- function(s) !S(s) %in% "not built"
fl <- Reduce(`|`, lapply(sys, function(s) {
  v <- w[[paste0("nflat.", s)]]
  !is.na(v) & v > 0
}))
w$flat <- fl
utils::write.table(w, "dev/dcond-out/per-fit.tsv", sep = "\t", quote = FALSE,
                   row.names = FALSE)

cat("BEGIN classes\n")
cs <- do.call(rbind, lapply(split(w, w$class), function(x) {
  b <- function(s) {
    v <- x[[paste0("status.", s)]]
    sprintf("%d/%d", sum(v %in% c("below", "failed")),
            sum(!v %in% "not built"))
  }
  data.frame(class = x$class[1L], fits = nrow(x), flat = sum(x$flat),
             conv_warned = sum(x$warned),
             natural = b("natural"), units = b("units"),
             optimizer = b("optimizer"), design = b("design"),
             jacobi_opt = b("jacobi_opt"), jacobi_start = b("jacobi_start"),
             white_start = b("white_start"), package = b("package"))
}))
print(cs[order(-cs$fits), ], row.names = FALSE)
cat("cells: fits with a direction below (or a matrix not finite) / fits",
    "where the system was built; flat: fits with a direction of no",
    "measurable curvature in some system\n")
cat("END classes\n\n")

cat("BEGIN resolve\n")
cur <- below("units") | below("optimizer")
cat(sprintf("fits measured: %d; with a flat direction: %d\n", nrow(w),
            sum(w$flat)))
cat(sprintf(paste("below in the optimizer's own systems (units or",
                  "optimizer): %d (of which with a flat direction too:",
                  "%d)\n"), sum(cur), sum(cur & w$flat)))
resd <- function(s) S(s) %in% "resolved"
for (cand in c("jacobi_start", "white_start", "jacobi_opt", "design",
               "package")) {
  cat(sprintf(paste("  %-12s not built %3d; built: resolved %3d, below",
                    "%3d, incomplete %3d\n"), cand, sum(cur & !built(cand)),
              sum(cur & resd(cand)), sum(cur & below(cand)),
              sum(cur & S(cand) %in% "incomplete")))
}
eith <- cur & (resd("jacobi_start") | resd("white_start"))
cat(sprintf("  resolved by either start candidate: %d\n", sum(eith)))
every <- Reduce(`&`, lapply(setdiff(sys, "package"), function(s) {
  below(s) | !built(s)
})) & Reduce(`|`, lapply(setdiff(sys, "package"), built))
cat(sprintf(paste("below (or not built) in every system but the package's:",
                  "%d, of which with a flat direction %d, convergence",
                  "warned %d\n"), sum(every), sum(every & w$flat),
            sum(every & w$warned)))
res_cur <- resd("units") & resd("optimizer")
cat(sprintf("systems incomplete (a direction cut by the time guard): %s\n",
            paste(sapply(sys, function(s) sum(S(s) %in% "incomplete")),
                  collapse = " ")))
for (cand in c("jacobi_start", "white_start")) {
  hm <- res_cur & built(cand) & below(cand)
  cat(sprintf(paste("harm: resolved in units and optimizer, below in %s:",
                    "%d%s\n"), cand, sum(hm),
              if (sum(hm)) paste0(" (", paste(w$id[hm], collapse = ", "), ")")
              else ""))
}
cat("END resolve\n\n")

cat("BEGIN thresholds\n")
for (s in c("natural", "units", "optimizer", "package", "jacobi_start",
            "white_start")) {
  k <- w[[paste0("kappa.", s)]]
  b <- below(s)
  bl <- built(s) & S(s) != "failed"
  capd <- bl & !is.finite(k)
  for (th in c(1e4, 1e8)) {
    hi <- bl & is.finite(k) & k > th
    lo <- bl & is.finite(k) & k <= th
    cat(sprintf(paste("%-12s kappa > %.0e: %3d fits, below %3d; <= %.0e:",
                      "%3d, below %3d; capped (not resolvable): %3d, below",
                      "%3d\n"), s, th, sum(hi), sum(hi & b), th, sum(lo),
                sum(lo & b), sum(capd), sum(capd & b)))
  }
}
cat("END thresholds\n")
