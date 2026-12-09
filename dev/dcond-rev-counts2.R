# Reviewer re-check 1 (d089 dcond): regenerate the version 2 counts from
# dev/dcond-out/harvest2/*.rds without dev/dcond-summarize.R. Status per
# system read straight from the rows: not built / failed (matrix not
# finite) / below (nbelow > 0) / incomplete / resolved.
fs <- sort(Sys.glob("dev/dcond-out/harvest2/*.rds"))
R <- list()
for (f in fs) {
  h <- readRDS(f)
  for (id in names(h$rows)) {
    r <- h$rows[[id]]
    if (!"system" %in% names(r) || all(is.na(r$system))) next
    R[[id]] <- data.frame(id = id, system = r$system, built = r$built,
                          finite = r$finite, nbelow = r$nbelow,
                          nunmeas = r$nunmeas)
  }
}
x <- do.call(rbind, R)
ids <- unique(x$id)
cat("fits with system rows:", length(ids), "\n")
stat <- with(x, ifelse(!(built %in% TRUE), "nb", ifelse(!(finite %in% TRUE), "fail",
             ifelse(nbelow > 0, "below", ifelse(nunmeas > 0, "inc", "ok")))))
S <- tapply(stat, list(x$id, x$system), function(v) v[1])
S <- S[ids, ]
bel <- function(s) S[, s] %in% c("below", "fail")
ok <- function(s) S[, s] %in% "ok"
nb <- function(s) S[, s] %in% "nb"
cur <- bel("units") | bel("optimizer")
cat("below in units|optimizer:", sum(cur), "\n")
cat("  resolved in jacobi_start:", sum(cur & ok("jacobi_start")),
    " white_start:", sum(cur & ok("white_start")),
    " either:", sum(cur & (ok("jacobi_start") | ok("white_start"))), "\n")
sy <- c("natural", "units", "optimizer", "design", "jacobi_opt", "jacobi_start", "white_start")
every <- Reduce(`&`, lapply(sy, function(s) bel(s) | nb(s))) &
  Reduce(`|`, lapply(sy, function(s) !nb(s)))
cat("below or not built in every system but package:", sum(every), "\n")
cat("  of these, jacobi_start or white_start not built:",
    sum(every & (nb("jacobi_start") | nb("white_start"))), "\n")
rc <- ok("units") & ok("optimizer")
for (cand in c("jacobi_start", "white_start")) {
  cat("harm", cand, ":", sum(rc & !nb(cand) & bel(cand)), "\n")
}
cat("DONE\n")
