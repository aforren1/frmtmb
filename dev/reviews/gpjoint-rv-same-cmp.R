# Reviewer of lane gpjoint: compare gpjoint-rv-same.R's two arms.
#   Rscript gpjoint-rv-same-cmp.R <base.rds> <lane.rds>
args <- commandArgs(TRUE)
a <- readRDS(args[1]); b <- readRDS(args[2])
rel <- function(x, y) {
  if (length(x) != length(y)) return(Inf)
  if (!length(x)) return(0)
  m <- abs(x - y) / pmax(1, abs(x))
  if (all(is.na(m))) return(0)
  max(m, na.rm = TRUE)
}
for (k in union(names(a), names(b))) {
  x <- a[[k]]; y <- b[[k]]
  if (is.null(x) || is.null(y)) { cat("CMP", k, "MISSING\n"); next }
  if (!is.null(x$error) || !is.null(y$error)) {
    cat("CMP", k, "ERROR base:", x$error %||% "-", "| lane:", y$error %||% "-", "\n")
    next
  }
  bit <- identical(x$obj, y$obj) && identical(x$par, y$par)
  cat(sprintf("CMP %-28s | bitwise %s | obj rel %.3e | par rel %.3e | se rel %.3e | code %d/%d | warn same %s | t %.2f/%.2f\n",
              k, bit, rel(x$obj, y$obj), rel(x$par, y$par),
              rel(unname(x$se), unname(y$se)), x$code, y$code,
              identical(x$warn, y$warn), x$el, y$el))
  if (!identical(x$warn, y$warn)) {
    cat("   base:", substr(paste(x$warn, collapse = " || "), 1, 300), "\n")
    cat("   lane:", substr(paste(y$warn, collapse = " || "), 1, 300), "\n")
  }
}
