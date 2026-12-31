# Compare the installed top-level constants with the tree's. The files of
# R/ run in collation order in an empty frame whose parent is the installed
# namespace, because a constant can be filled by later statements
# (covstruct_core). An environment (a registry or a cache) is filled when a
# package loads, so it is named and not compared. dev/rel091-installed.R
# compares functions only.
.libPaths(c("C:/Users/adf44/source/r/rellib-r33",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
frame <- NULL
strip <- function(e, depth = 0L) {
  if (is.environment(e)) return(sort(ls(e, all.names = TRUE)))
  if (is.function(e)) {
    env <- environment(e)
    inner <- if (depth < 3L && !is.null(env) && !isNamespace(env) &&
                   !identical(env, frame) && !identical(env, globalenv())) {
      lapply(as.list(env, all.names = TRUE, sorted = TRUE), strip, depth + 1L)
    }
    return(list(deparse(args(e)), deparse(body(e)), inner))
  }
  if (is.list(e)) return(lapply(e, strip, depth))
  e
}
exts <- c("coupling", "eam", "latent", "learn", "ode", "sample", "spatial",
          "survival")
dirs <- c(".", paste0("extensions/frmtmb.", exts))
names(dirs) <- c("frmtmb", paste0("frmtmb.", exts))
for (p in names(dirs)) {
  ns <- asNamespace(p)
  frame <- new.env(parent = ns)
  files <- list.files(file.path(dirs[[p]], "R"), "[.]R$", full.names = TRUE)
  col <- read.dcf(file.path(dirs[[p]], "DESCRIPTION"))
  if ("Collate" %in% colnames(col)) {
    files <- file.path(dirs[[p]], "R",
                       scan(text = gsub("'", "", col[1, "Collate"]),
                            what = "", quiet = TRUE))
  }
  for (f in files) sys.source(f, envir = frame, keep.source = FALSE)
  nms <- ls(frame, all.names = TRUE)
  nms <- nms[!vapply(nms, function(n) is.function(frame[[n]]), NA)]
  envs <- nms[vapply(nms, function(n) is.environment(frame[[n]]), NA)]
  cmp <- setdiff(nms, envs)
  bad <- cmp[!vapply(cmp, function(n) {
    exists(n, ns, inherits = FALSE) &&
      identical(strip(frame[[n]]), strip(get(n, ns, inherits = FALSE)))
  }, NA)]
  cat(sprintf("%-16s constants %d  differ %d  environments %d\n", p,
              length(cmp), length(bad), length(envs)))
  if (length(bad)) cat("   differ:", bad, "\n")
}
