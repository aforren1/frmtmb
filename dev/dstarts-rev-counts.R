# Reviewer: regenerate lane counts. Function-count difference between the
# lane's parse (3876) and a top-level `name <- function` parse; group line
# sums from the triage; test-file grep for the 11 "named by no test" paths.
root <- "C:/Users/adf44/source/r/frmtmb-wt-dstarts"
F <- read.delim(file.path(root, "dev/dstarts-out/functions.tsv"), stringsAsFactors = FALSE)
cat("lane functions.tsv rows:", nrow(F), "\n")
S <- read.delim(file.path(root, "dev/dstarts-rev-S.tsv"), stringsAsFactors = FALSE)
files <- c(list.files(file.path(root, "R"), "\\.R$", full.names = TRUE),
           list.files(file.path(root, "extensions"), "\\.R$", recursive = TRUE, full.names = TRUE))
files <- files[grepl("/R/[^/]+\\.R$", files)]
mine <- character()
for (f in files) {
  ex <- parse(f, keep.source = FALSE)
  pkg <- if (grepl("extensions/", f)) sub(".*extensions/([^/]+)/R/.*", "\\1", f) else "frmtmb"
  for (e in ex) if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
                    is.name(e[[2]]) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function")))
    mine <- c(mine, paste0(pkg, "::", as.character(e[[2]])))
}
cat("reviewer top-level defs:", length(mine), "\n")
extra <- setdiff(F$key, mine)
cat("in lane, not reviewer's:", length(extra), "\n"); print(head(F[F$key %in% extra, c("key", "file", "line1", "nlines")], 30))
cat("in reviewer's, not lane:", length(setdiff(mine, F$key)), "\n")
T <- read.delim(file.path(root, "dev/design-d089/dstarts-triage.tsv"), stringsAsFactors = FALSE)
cat("\ntriage roles:\n"); print(table(T$role))
cat("paths by group:\n"); print(table(T$group[T$role == "path"]))
cat("helpers by group:\n"); print(table(T$group[T$role == "helper"]))
g <- T[T$role %in% c("path", "helper"), ]
L <- tapply(g$nlines, g$group, sum)
cat("lines by group (paths + helpers):\n"); print(L); cat("total:", sum(L), " G7 share:", round(L[["G7"]] / sum(L), 4), "\n")
cat("hook lines:", sum(T$nlines[T$role == "hook"]), "\n")
# tests naming the 11 paths, a helper of theirs, or a class string
tf <- c(list.files(file.path(root, "tests/testthat"), "\\.R$", full.names = TRUE),
        list.files(file.path(root, "extensions"), "\\.R$", recursive = TRUE, full.names = TRUE))
tf <- tf[grepl("tests/testthat/", tf)]
tx <- vapply(tf, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), "")
eleven <- c("hmm_warn_symmetric_start", "nl_domain_start", "prior_start_inside",
            "unit_theta_start", "quad_sd_up_escape", "elf_sawtooth_mark",
            "gp_second_descent", "nl_pole_escape_on", "conv_headroom", "gev_xi_slope",
            "mixture_ord_degenerate_check")
for (p in eleven) {
  hs <- T$name[T$parent %in% p]
  pat <- c(p, hs)
  hit <- vapply(tx, function(s) any(vapply(pat, function(q) grepl(q, s, fixed = TRUE), NA)), NA)
  cat(sprintf("%-30s test files naming it or a helper: %d %s\n", p, sum(hit),
              paste(basename(names(tx)[hit]), collapse = ",")))
}
# field names a test can read for these paths
for (fld in c("gp_second", "elf_scan", "sd_escape", "headroom", "sawtooth", "degenerate")) {
  hit <- vapply(tx, function(s) grepl(fld, s, fixed = TRUE), NA)
  cat(sprintf("tests mentioning '%s': %d\n", fld, sum(hit)))
}
