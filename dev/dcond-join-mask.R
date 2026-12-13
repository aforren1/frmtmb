# Lane dcond (design round d089), phase 1b punch round 1: are the arms'
# SE-WRONG controls the rule, or the arms' lack of the package's
# boundary verdict? (dev/reviews/2026-12-09-dcond.md, "Phase 1b review",
# MAJOR.)
#
# From dev/dcond-out/join/*.rds (draw 0 of every case, dev/dcond-join.R)
# and the corpus baseline's draw-0 SEs (lane dcorpus's
# data/baseline-088.tsv, se_pkg; read-only), every arm is scored twice
# by the corpus's rule (fc_classify(), as a silent fit):
#   own       the arm's own SEs (natural-step Hessian, fc_pinv()), as
#             dev/dcond-join.R scores them
#   verdict   the same with 0.88.0's lost set kept: a key the package
#             reports with no finite SE at draw 0 is lost in the arm too
#             (the rule's Hessian under the package's boundary and edge
#             verdicts)
# Each control an arm gets wrong under `own` is attributed:
#   boundary verdict  correct under `verdict`
#   arms' SE route    wrong under `verdict`, and `bare` is wrong under
#                     `verdict` too (no rule involved)
#   rule              wrong under `verdict` where `bare` is right
#   not comparable    the cox simplex's sign symmetry (c-ext-surv-cox-*):
#                     the corpus compares SEs at the symmetric point
#                     nearest the fit, and an arm may end at another
# Run: Rscript dev/dcond-join-mask.R > dev/dcond-out/join-mask.txt
corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus"
source(file.path(corpus, "lib.R"))
options(width = 220)
B <- utils::read.delim(file.path(corpus, "data", "baseline-088.tsv"),
                       stringsAsFactors = FALSE, quote = "")
B0 <- B[B$k == 0, ]
arms <- c("bare", "rule_A", "rule_B", "pkg_B", "pkg_SE")
cls <- function(x) sub("-(QUIET|WARNED|SILENT)$", "", x)
rows <- list()
for (f in Sys.glob("dev/dcond-out/join/*.rds")) {
  x <- readRDS(f)
  jr <- x$row
  id <- jr$id
  tf <- file.path(corpus, "data", "refs", paste0(id, ".tsv"))
  mf <- file.path(corpus, "data", "refs", paste0(id, ".meta.tsv"))
  if (!file.exists(tf)) next
  meta <- fc_read_tsv(mf)
  tab <- fc_read_tsv(tf)
  sc <- if (!is.null(tab$se_use)) tab$se_use else tab$se_ref
  sr <- stats::setNames(suppressWarnings(as.numeric(sc)), tab$key)
  b <- B0[B0$id == id, ]
  sp <- if (nrow(b) && !is.na(b$se_pkg) && nzchar(b$se_pkg)) {
    kv <- strsplit(strsplit(b$se_pkg, ";")[[1L]], "=")
    stats::setNames(as.numeric(vapply(kv, `[`, "", 2L)),
                    vapply(kv, `[`, "", 1L))
  }
  score <- function(se, gap) {
    r <- list(status = "fit", warned = FALSE, no_max = isTRUE(meta$no_max),
              value_settled = isTRUE(meta$value_settled),
              se_settled = isTRUE(meta$se_settled),
              se_scored = !isFALSE(meta$se_scored),
              short_floor = as.numeric(meta$short_floor %||% 0), gap = gap)
    kk <- intersect(names(se), names(sr)[!is.na(sr)])
    if (length(kk)) {
      s <- se[kk]
      f2 <- sr[kk]
      lost <- !is.finite(s)
      both <- is.finite(s) & is.finite(f2) & f2 > 0
      r$se_rel <- if (any(both)) max(abs(s[both] / f2[both] - 1)) else NA
      r$se_lost_wrong <- paste(kk[lost & is.finite(f2)], collapse = ";")
      r$se_finite_wrong <- paste(kk[!lost & is.infinite(f2)], collapse = ";")
    } else if (isTRUE(r$se_scored)) {
      r$se_settled <- FALSE
    }
    list(out = fc_classify(r), rel = r$se_rel %||% NA,
         fw = r$se_finite_wrong %||% "", lw = r$se_lost_wrong %||% "")
  }
  for (arm in arms) {
    a <- x[[arm]]
    if (is.null(a) || !is.null(a$error) || is.null(a$se)) next
    gap <- as.numeric(jr[[paste0(arm, "_gap")]])
    s1 <- score(a$se, gap)
    se2 <- a$se
    if (!is.null(sp)) {
      kl <- intersect(names(se2), names(sp)[!is.finite(sp)])
      se2[kl] <- Inf
    }
    s2 <- score(se2, gap)
    rows[[length(rows) + 1L]] <- data.frame(
      id = id, kind = jr$kind, arm = arm,
      join = jr[[paste0(arm, "_outcome")]], own = s1$out,
      own_rel = signif(s1$rel, 3), finite_wrong = s1$fw, lost_wrong = s1$lw,
      verdict = s2$out, verdict_rel = signif(s2$rel, 3),
      stringsAsFactors = FALSE)
  }
}
R <- do.call(rbind, rows)
utils::write.table(R, "dev/dcond-out/join-mask.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE)
cat("BEGIN mask\n")
cat(sprintf(paste("arm rows %d; the rescoring equals dev/dcond-join.R's",
                  "outcome on %d\n"), nrow(R), sum(R$own == R$join)))
for (kd in c("CONTROL", "DEFECT")) {
  cat(sprintf("%s: outcome counts per arm, own SEs | with 0.88.0's lost set kept\n", kd))
  for (arm in arms) {
    x <- R[R$kind == kd & R$arm == arm, ]
    f <- function(v) paste(names(table(cls(v))), table(cls(v)), sep = "=",
                           collapse = " ")
    cat(sprintf("  %-7s own: %s | verdict: %s\n", arm, f(x$own), f(x$verdict)))
  }
}
cat("CONTROL arm rows wrong under the arm's own SEs, attributed:\n")
C <- R[R$kind == "CONTROL" & !grepl("^CORRECT", R$own), ]
bare_v <- R[R$arm == "bare", c("id", "verdict")]
C$bare_verdict <- bare_v$verdict[match(C$id, bare_v$id)]
C$cause <- ifelse(grepl("^c-ext-surv-cox", C$id), "not comparable",
  ifelse(grepl("^CORRECT", C$verdict), "boundary verdict",
    ifelse(!grepl("^CORRECT", C$bare_verdict), "arms' SE route", "rule")))
print(C[, c("id", "arm", "own", "own_rel", "finite_wrong", "verdict",
            "verdict_rel", "bare_verdict", "cause")], row.names = FALSE)
cat("controls wrong per arm with 0.88.0's lost set kept, by cause:\n")
print(table(arm = C$arm[!grepl("^CORRECT", C$verdict)],
            cause = C$cause[!grepl("^CORRECT", C$verdict)]))
cat("DEFECT arm rows whose outcome changes when the lost set is kept:\n")
D <- R[R$kind == "DEFECT" & cls(R$own) != cls(R$verdict), ]
print(D[, c("id", "arm", "own", "verdict", "own_rel", "verdict_rel")],
      row.names = FALSE)
cat("END mask\n")
