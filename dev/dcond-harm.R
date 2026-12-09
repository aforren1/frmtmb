# Lane dcond (design round d089), punch round 1: does each harm claim
# come from the candidate's coordinates or from the step rule?
#
# Input: the harm lists of dev/dcond-out/summary.txt (fits resolved in
# `units` and `optimizer` and below in a candidate) and the checks of
# dev/dcond-verify.R (dev/dcond-out/verify-*.tsv, one row per direction
# of each system: the eigenvalue lambda of the package-rule matrix, the
# curvature c the instrument measured along the direction, the truth
# from the AD Hessian or from second differences of the objective,
# c_pkg = the curvature along the same direction at the package rule's
# own step (1e-3 in the system's coordinates, 4 jitters), pkg_move =
# the natural move of that step, 1e-3 |T v|, and natural_move = that of
# the step c was measured at).
#
# Per harm fit and candidate, over the candidate's directions that are
# not resolved AND whose eigenvalue the truth calls wrong ("confirmed"):
#   baseline wrong  the truth also calls an eigenvalue of `units` or
#                   `optimizer` wrong on this fit, so "resolved there,
#                   below in the candidate" is not a comparison the truth
#                   supports; not a harm
#   step            on every confirmed direction the curvature at the
#                   package rule's own step, c_pkg, is off the truth by
#                   more than 25 percent: the fixed step of 1e-3 in the
#                   candidate's coordinates moves too far or too little
#                   in natural units, and a step chosen in natural units
#                   measures the direction (c agrees with the truth)
#   coordinates     on some confirmed direction c_pkg is within 25
#                   percent of the truth and the matrix's eigenvalue is
#                   still wrong: the step is right along the direction,
#                   and the candidate's matrix (rounding, or mixing with
#                   the other columns) is what fails
#   step (spread)   called "coordinates" by c_pkg, but the matrix rebuilt
#                   at natural-unit column steps (dev/dcond-rebuild.R)
#                   is right on every direction: badly stepped columns
#                   spread their error into every eigenvalue (punch
#                   round 2)
#   not confirmed   no direction is both below and wrong by the truth in
#                   this rerun
#   unchecked       not from a test file (a help page), or not returned
# A candidate stored as a copy of an earlier system (same_as in
# dev/design-d089/dcond-scale.tsv; jacobi_start is jacobi_opt on a fit
# started at its optimum) is read under that system's name.
# Run: Rscript dev/dcond-harm.R > dev/dcond-out/harm.txt
options(width = 200)
s <- readLines("dev/dcond-out/summary.txt")
harm <- list()
for (cand in c("jacobi_start", "white_start")) {
  l <- grep(paste0("^harm: .* below in ", cand, ":"), s, value = TRUE)
  ids <- if (grepl("\\(", l)) {
    trimws(strsplit(sub(".*\\((.*)\\).*", "\\1", l), ",")[[1L]])
  } else character(0)
  if (length(ids)) harm[[cand]] <- data.frame(id = ids, candidate = cand)
}
harm <- do.call(rbind, harm)
vf <- Sys.glob("dev/dcond-out/verify-*.tsv")
V <- do.call(rbind, lapply(vf, function(f) {
  utils::read.delim(f, stringsAsFactors = FALSE)
}))
sc <- utils::read.delim("dev/design-d089/dcond-scale.tsv",
                        stringsAsFactors = FALSE, quote = "")
rows <- lapply(seq_len(nrow(harm)), function(i) {
  id <- harm$id[i]
  cand <- harm$candidate[i]
  d <- V[V$id == id & V$system == cand, ]
  if (!nrow(d)) {
    sa <- sc$same_as[sc$id == id & sc$system == cand]
    if (length(sa) && !is.na(sa) && nzchar(sa)) {
      d <- V[V$id == id & V$system == sa, ]
    }
  }
  base <- data.frame(id = id, candidate = cand, dirs = nrow(d),
                     below = NA, confirmed = NA, pkg_right = NA,
                     step_ratio = NA, units_opt_wrong = NA,
                     class = NA_character_)
  if (!nrow(d)) {
    base$class <- "unchecked"
    return(base)
  }
  u <- V[V$id == id & V$system %in% c("units", "optimizer"), ]
  base$units_opt_wrong <- sum(u$truth_verdict == "lambda wrong")
  bad <- d$verdict != "resolved" & d$truth_verdict == "lambda wrong"
  base$below <- sum(d$verdict != "resolved")
  base$confirmed <- sum(bad)
  if (!any(bad)) {
    base$class <- "not confirmed"
    return(base)
  }
  pr <- abs(d$c_pkg[bad] - d$truth[bad]) <= 0.25 * abs(d$truth[bad])
  base$pkg_right <- sum(pr %in% TRUE)
  base$step_ratio <- paste(signif(d$pkg_move[bad] / d$natural_move[bad], 2),
                           collapse = ";")
  base$class <- if (base$units_opt_wrong > 0) "baseline wrong" else
    if (any(pr %in% TRUE)) "coordinates" else "step"
  base
})
H <- do.call(rbind, rows)
# punch round 2: a "coordinates" fit is checked again with the
# candidate's matrix rebuilt at natural-unit column steps
# (dev/dcond-rebuild.R): a column stepped badly spreads its error into
# every eigenvalue, so c_pkg right along one direction does not clear the
# step. The fit stays "coordinates" only if the natural-step matrix is
# still wrong on a direction whose truth is known; else it is
# "step (spread)". `pkg_matrix` and `nat_matrix` are the package-rule and
# natural-step matrices' eigenvalues right / with a known truth;
# `below_R` counts the natural-step matrix's wrong directions whose truth
# is below its rounding resolution R.
H$pkg_matrix <- NA_character_
H$nat_matrix <- NA_character_
H$below_R <- NA_integer_
rb <- Sys.glob("dev/dcond-out/rebuild-*.tsv")
RB <- if (length(rb)) do.call(rbind, lapply(rb, function(f) {
  utils::read.delim(f, stringsAsFactors = FALSE)
}))
for (i in which(H$class == "coordinates")) {
  x <- if (!is.null(RB)) RB[RB$id == H$id[i] & RB$candidate %in% H$candidate[i], ]
  if (is.null(x) || !nrow(x)) {
    H$class[i] <- "coordinates (no rebuild)"
    next
  }
  p <- x[x$matrix == "package" & !is.na(x$right), ]
  n <- x[x$matrix == "natural" & !is.na(x$right), ]
  H$pkg_matrix[i] <- paste0(sum(p$right), "/", nrow(p))
  H$nat_matrix[i] <- paste0(sum(n$right), "/", nrow(n))
  H$below_R[i] <- sum(!n$right & abs(n$truth) < n$R)
  if (nrow(n) && all(n$right)) H$class[i] <- "step (spread)"
}
H <- H[, c(setdiff(names(H), "class"), "class")]
utils::write.table(H, "dev/dcond-out/harm.tsv", sep = "\t", quote = FALSE,
                   row.names = FALSE)
cat("BEGIN harm\n")
print(H[, setdiff(names(H), "step_ratio")], row.names = FALSE)
for (cand in unique(H$candidate)) {
  x <- H[H$candidate == cand, ]
  cat(sprintf(paste("%s: harm fits %d; step %d, step (spread) %d,",
                    "coordinates %d, baseline wrong %d, not confirmed %d,",
                    "unchecked %d\n"),
              cand, nrow(x), sum(x$class == "step"),
              sum(x$class == "step (spread)"),
              sum(grepl("^coordinates", x$class)),
              sum(x$class == "baseline wrong"),
              sum(x$class == "not confirmed"), sum(x$class == "unchecked")))
}
cat("END harm\n")
