# Lane startchk: the start check's levers, exactly, from a [JOIN] whose
# per-start record holds each end's value (join-m6). No fit.
#
# Each lever runs a prefix of the 16 starts, in their order: k = 4, 8, 12
# run the first 4, 8, 12; "reach m" stops after the m-th start whose end
# reaches the fit (an admitted end at or below the fit's value plus 1e-3,
# in the check's own coordinates); "first m" stops after m starts when
# all m reach, else runs all 16. A draw keeps its outcome when the prefix
# leaves the check's result as it was: not moved, or moved to the same
# best end with the same agreement. Every other draw is replayed by
# dev/startchk-corpus/run.R with FC_PREFIX (the first L starts only).
#
#   plan:  bash dev/fitcorpus/rscript.sh dev/startchk-levers2.R plan <join> <plan.tsv>
#   score: bash dev/fitcorpus/rscript.sh dev/startchk-levers2.R score <join> <plan.tsv> <replay-root> <ref-join> [cost2 .checks files...]
a <- commandArgs(TRUE)
mode <- a[1]
jd_ <- a[2]
plan_f <- a[3]
source("dev/startchk-corpus/lib.R")
tol <- 1e-3
N <- fc_read_tsv(file.path(jd_, "results.tsv"))
num <- function(x) suppressWarnings(as.numeric(x))

parse_runs <- function(s) {
  if (is.na(s) || !nzchar(s) || s == "NA") return(NULL)
  p <- strsplit(strsplit(s, "|", fixed = TRUE)[[1]], ":", fixed = TRUE)
  f <- function(i) vapply(p, function(x) if (length(x) >= i) x[i] else NA_character_, "")
  data.frame(evals = num(f(1)), sec = num(f(4)),
             value = num(ifelse(f(5) == "-", NA, f(5))),
             admitted = num(ifelse(f(6) == "-", NA, f(6))))
}

# the check's result on the first L starts, as cert_start_check() reads it
check_on <- function(r, vfit, L) {
  v <- r$value[seq_len(L)]
  ok <- is.finite(v) & r$admitted[seq_len(L)] %in% 1
  v <- v[ok]
  idx <- seq_len(L)[ok]
  v_all <- c(vfit, v)
  if (!any(is.finite(v_all))) return(list(moved = FALSE, best = NA, agree = FALSE))
  best <- min(v_all, na.rm = TRUE)
  reach <- sum(is.finite(v_all) & v_all <= best + tol)
  moved <- FALSE
  jb <- NA
  if (length(v) && any(is.finite(v))) {
    j <- which.min(v)
    if (!is.finite(vfit) || v[j] < vfit - tol) {
      moved <- TRUE
      jb <- idx[j]
    }
  }
  list(moved = moved, best = jb, agree = reach >= 2L)
}

levers <- list(
  "k = 4" = function(r, vfit) 4L, "k = 8" = function(r, vfit) 8L,
  "k = 12" = function(r, vfit) 12L)
reaches <- function(r, vfit) {
  is.finite(r$value) & r$admitted %in% 1 & r$value <= vfit + tol
}
for (m in 2:4) local({
  m_ <- m
  levers[[sprintf("stop after %d reach", m_)]] <<- function(r, vfit) {
    h <- which(reaches(r, vfit))
    if (length(h) >= m_) h[m_] else nrow(r)
  }
})
for (m in c(2L, 4L)) local({
  m_ <- m
  levers[[sprintf("first %d all reach", m_)]] <<- function(r, vfit) {
    if (nrow(r) > m_ && all(reaches(r, vfit)[seq_len(m_)])) m_ else nrow(r)
  }
})

runs <- lapply(N$starts_runs, parse_runs)
vfit <- num(N$starts_vfit)
has <- !vapply(runs, is.null, NA) & is.finite(vfit)
cat("run:", jd_, "; draws with a check and end values:", sum(has), "\n")

plan <- list()
saved <- list()
for (nm in names(levers)) {
  sv <- 0
  for (i in which(has)) {
    r <- runs[[i]]
    n <- nrow(r)
    L <- min(levers[[nm]](r, vfit[i]), n)
    sv <- sv + sum(r$sec[seq_len(n) > L])
    if (L >= n) next
    full <- check_on(r, vfit[i], n)
    part <- check_on(r, vfit[i], L)
    same <- (!full$moved && !part$moved) ||
      (full$moved && part$moved && identical(full$best, part$best) &&
         identical(full$agree, part$agree))
    if (!same) {
      plan[[length(plan) + 1L]] <- data.frame(lever = nm, id = N$id[i],
                                              k = N$k[i], L = L)
    }
  }
  saved[[nm]] <- sv
}
plan <- if (length(plan)) do.call(rbind, plan) else
  data.frame(lever = character(0), id = character(0), k = character(0),
             L = integer(0))
cat(sprintf("%-22s starts saved %7.1f s of %.1f | draws to replay %d\n", names(saved),
            unlist(saved), sum(vapply(runs[has], function(r) sum(r$sec), 0)),
            vapply(names(saved), function(nm) sum(plan$lever == nm), 0L)), sep = "")

if (identical(mode, "plan")) {
  fc_write_tsv(plan, plan_f)
  cat("PLAN DONE\n")
  quit(save = "no")
}

# score: the replayed rows replace the draws they replay
rr <- a[4]
R5 <- fc_read_tsv(file.path(a[5], "results.tsv"))
key <- function(x) paste(x$id, x$k)
R5 <- R5[match(key(N), key(R5)), ]
kind <- N$kind
kk <- num(N$k)
jd <- kind == "DEFECT" & kk <= 4
jc <- kind == "CONTROL" & kk == 0
jn <- kind == "NOREPRO" & kk == 0
right <- function(x) x %in% c("CORRECT-QUIET", "CORRECT-WARNED")
atmax <- function(x) right(x) | x %in% c("SE-WRONG-WARNED", "SE-WRONG-SILENT")
sil <- function(x) x %in% c("SHORT-SILENT", "SE-WRONG-SILENT")
worse <- function(b, n) {
  (right(b) & !right(n)) | (atmax(b) & !atmax(n)) | (!sil(b) & sil(n)) |
    (b == "CORRECT-QUIET" & n != "CORRECT-QUIET") |
    (!b %in% c("REF-BEATEN", "ERROR") & n %in% c("REF-BEATEN", "ERROR"))
}
tally <- function(o) {
  sprintf("right %d | at max %d | silent %d | controls quiet %d of %d",
          sum(right(o[jd])), sum(atmax(o[jd])), sum(sil(o[jd])),
          sum(o[jc] == "CORRECT-QUIET"), sum(jc))
}
cat("\njoin-m5:", tally(R5$outcome), "\n")
cat("as run (16 starts):", tally(N$outcome), "\n")
cat("as run against join-m5: outcomes differ on",
    sum(N$outcome != R5$outcome & (jd | jc | jn)), "draws\n\n")
# vignettes: the starts' seconds each lever skips
vig <- if (length(a) > 5) a[-(1:5)] else character(0)
vig_saved <- function(nm) {
  vapply(vig, function(f) {
    sv <- 0
    ch <- 0
    for (line in readLines(f)) {
      g <- function(re) {
        m <- regmatches(line, regexpr(re, line))
        if (length(m)) sub("^[^ ]+ ", "", sub("^[|] ", "", m)) else ""
      }
      sec <- num(strsplit(g("[|] sec [^|]*"), ",")[[1]])
      val <- strsplit(g("[|] values [^|]*"), ",")[[1]]
      adm <- strsplit(g("[|] admitted [^|]*"), ",")[[1]]
      vf <- num(sub("^[|] vfit ", "", regmatches(line, regexpr("[|] vfit [^ ]+", line))))
      if (!length(sec) || !length(val) || !is.finite(vf)) next
      r <- data.frame(sec = sec, value = num(ifelse(val == "-", NA, val)),
                      admitted = num(ifelse(adm == "-", NA, adm)))
      L <- min(levers[[nm]](r, vf), nrow(r))
      sv <- sv + sum(r$sec[seq_len(nrow(r)) > L])
      # a check whose result the prefix changes (moved, best end, agree)
      if (!identical(check_on(r, vf, nrow(r)), check_on(r, vf, L))) ch <- ch + 1
    }
    c(sv, ch)
  }, c(0, 0))
}
for (nm in names(levers)) {
  o <- N$outcome
  p <- plan[plan$lever == nm, , drop = FALSE]
  if (nrow(p)) {
    d <- file.path(rr, gsub("[^a-z0-9]+", "-", nm), "results.tsv")
    X <- if (file.exists(d)) fc_read_tsv(d) else NULL
    for (j in seq_len(nrow(p))) {
      i <- which(N$id == p$id[j] & N$k == p$k[j])
      x <- if (!is.null(X)) X[X$id == p$id[j] & X$k == p$k[j], , drop = FALSE]
      o[i] <- if (!is.null(x) && nrow(x) == 1L) x$outcome else "MISSING"
    }
  }
  w <- worse(R5$outcome, o) & (jd | jc | jn)
  vs <- if (length(vig)) vig_saved(nm) else matrix(0, 2, 0)
  cat(sprintf("%-22s %s | worse than join-m5 %d | missing %d | [JOIN] starts saved %.1f s | vignettes saved %s\n",
              nm, tally(o), sum(w), sum(o == "MISSING"), saved[[nm]],
              paste(sprintf("%s %.1f s (checks changed %d)",
                            sub("[.]checks$", "", basename(colnames(vs))),
                            vs[1, ], as.integer(vs[2, ])), collapse = ", ")))
  for (i in which(w)) cat(sprintf("    worse: %s k%s %s -> %s\n", N$id[i], N$k[i],
                                  R5$outcome[i], o[i]))
}
cat("LEVERS2 DONE\n")
