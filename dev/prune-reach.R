# Lines that go with each path: its functions and the helpers no other
# code reaches. A name used anywhere in a body counts as a use, so this
# can only understate what goes.
#   Rscript dev/prune-reach.R <path,path> [...]   (each argument: one set)
fs <- list.files("R", "[.]R$", full.names = TRUE)
defs <- list(); top <- character(0)
for (f in fs) {
  ex <- parse(f, keep.source = TRUE)
  sr <- attr(ex, "srcref")
  end <- 0L
  for (i in seq_along(ex)) {
    e <- ex[[i]]
    ln <- as.integer(sr[[i]])[c(1, 3)]
    nm <- if (is.call(e) && as.character(e[[1]])[1] %in% c("<-", "=") &&
                is.name(e[[2]])) as.character(e[[2]])
    use <- all.names(if (is.null(nm)) e else e[[3]])
    if (is.null(nm)) top <- c(top, use) else
      defs[[nm]] <- list(file = basename(f), use = unique(use),
                         code = ln[2] - ln[1] + 1L, all = ln[2] - end)
    end <- ln[2]
  }
}
ns <- readLines("NAMESPACE")
exported <- unique(unlist(regmatches(ns, gregexpr("[A-Za-z_.][A-Za-z0-9_.]*", ns))))
s3 <- grep("^S3method", ns, value = TRUE)
s3 <- sub("^S3method\\(\"?([^,\"]+)\"?,\"?([^)\"]+)\"?.*$", "\\1.\\2", s3)
ext <- unique(unlist(lapply(list.files("extensions", "[.]R$", recursive = TRUE,
  full.names = TRUE), function(f) if (grepl("/R/", f)) all.names(parse(f)))))
reach <- function(drop) {
  seen <- setdiff(intersect(names(defs), c(top, exported, s3, ext)), drop)
  todo <- seen
  while (length(todo)) {
    nx <- unique(unlist(lapply(defs[todo], `[[`, "use")))
    todo <- setdiff(intersect(nx, names(defs)), c(seen, drop))
    seen <- c(seen, todo)
  }
  seen
}
base <- reach(character(0))
for (s in commandArgs(TRUE)) {
  d <- strsplit(s, ",", fixed = TRUE)[[1]]
  gone <- setdiff(base, reach(d))
  cat(sprintf("%-60s functions %3d, code lines %5d, with comments %5d\n",
              substr(s, 1, 60), length(gone),
              sum(vapply(defs[gone], `[[`, 0L, "code")),
              sum(vapply(defs[gone], `[[`, 0L, "all"))))
  if (length(gone) > 1) cat("    ", paste(setdiff(gone, d), collapse = " "), "\n")
}
