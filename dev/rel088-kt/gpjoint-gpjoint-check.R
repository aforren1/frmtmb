# Lane gpjoint: per row of dev/gpjoint-fgrid.R logs, (1) the off arm against
# the base build's own logLik (dev/gpjoint-grid.R base logs), (2) rows that
# did not move up: the largest relative difference of lane against off, and
# every warning or code change.
#   Rscript dev/gpjoint-check.R <base logs comma> <fgrid logs comma>
a <- commandArgs(TRUE)
rd <- function(fs) unlist(lapply(strsplit(fs, ",")[[1]], readLines))
B <- grep("^GRID .* [|] ll ", rd(a[1]), value = TRUE)
base <- list()
for (l in B) {
  p <- strsplit(l, " [|] ")[[1]]
  base[[sub("^GRID ", "", p[1])]] <- list(
    ll = as.numeric(sub("ll (\\S+) .*", "\\1", p[2])),
    w = sub(".*(c\\d+ \\[.*\\]).*", "\\1", p[2]))
}
Fl <- grep("^TRY ", rd(a[2]), value = TRUE)
nb <- 0; eq <- 0; worst <- 0; nn <- 0; wd <- 0
pa <- function(s) {
  q <- regmatches(s, regexec("^(\\S+) (\\S+) (c\\d+ \\[.*\\]) (\\S+)$", s))[[1]]
  list(ll = as.numeric(q[3]), w = q[4])
}
for (l in Fl) {
  p <- strsplit(l, " [|] ")[[1]]
  key <- sub("^TRY ", "", p[1])
  off <- pa(p[2])
  ln <- pa(p[3])
  if (!is.null(base[[key]])) {
    nb <- nb + 1
    if (abs(off$ll - base[[key]]$ll) <= 1e-6 + 1e-8 * abs(off$ll) &&
        off$w == base[[key]]$w) {
      eq <- eq + 1
    } else {
      cat("BASEDIFF", key, "| off", off$ll, off$w, "| base", base[[key]]$ll,
          base[[key]]$w, "\n")
    }
  }
  if (ln$ll <= off$ll + 1e-3) {
    nn <- nn + 1
    r <- abs(ln$ll - off$ll) / max(1, abs(off$ll))
    worst <- max(worst, r)
    if (r > 1e-8) {
      cat("NOTUP-MOVED", key, "| off", off$ll, "lane", ln$ll,
          sprintf("rel %.3e", r), "\n")
    }
    if (ln$w != off$w) {
      wd <- wd + 1
      cat("NOTUP-WARN", key, "| off", off$w, "| lane", ln$w, "\n")
    }
  }
}
cat(sprintf("BASECHECK off equals the base build's own log on %d of %d rows\n",
            eq, nb))
cat(sprintf(paste("NOTUP rows %d | largest relative difference %.3e |",
                  "warning or code changed %d\n"), nn, worst, wd))
