# Reviewer, lane dcond phase 1b, check 3: is a control's SE-WRONG under an
# arm the rule's Hessian, or the arm's lack of the package's boundary
# verdict? From the lane's join outputs (dev/dcond-out/join/<id>.rds) and
# the 0.88.0 baseline's draw-0 SEs: each arm's SEs rescored (a) as the
# lane scores them and (b) with 0.88.0's lost set imposed (a key the
# package reports with no finite SE at draw 0 is lost in the arm too: the
# rule's Hessian with the package's boundary and edge verdicts kept).
corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus"
source(file.path(corpus, "lib.R"))
options(width = 220)
B <- read.delim(file.path(corpus, "data", "baseline-088.tsv"), stringsAsFactors = FALSE)
B0 <- B[B$k == 0, ]
fs <- Sys.glob("dev/dcond-out/join/*.rds")
arms <- c("bare", "rule_A", "rule_B", "pkg_B", "pkg_SE")
rows <- list()
for (f in fs) {
  x <- readRDS(f); jr <- x$row; id <- jr$id
  if (is.null(x$pkg_SE)) next
  mf <- file.path(corpus, "data", "refs", paste0(id, ".meta.tsv"))
  tf <- file.path(corpus, "data", "refs", paste0(id, ".tsv"))
  if (!file.exists(tf)) next
  meta <- fc_read_tsv(mf); tab <- fc_read_tsv(tf)
  se_col <- if (!is.null(tab$se_use)) tab$se_use else tab$se_ref
  sr <- stats::setNames(suppressWarnings(as.numeric(se_col)), tab$key)
  b <- B0[B0$id == id, ]
  sp <- if (nrow(b) && !is.na(b$se_pkg) && nzchar(b$se_pkg)) {
    kv <- strsplit(strsplit(b$se_pkg, ";")[[1]], "=")
    stats::setNames(as.numeric(vapply(kv, `[`, "", 2)), vapply(kv, `[`, "", 1))
  }
  for (arm in arms) {
    a <- x[[arm]]
    if (is.null(a) || !is.null(a$error) || is.null(a$se)) next
    score <- function(se) {
      kk <- intersect(names(se), names(sr)[!is.na(sr)])
      r <- list(status = "fit", warned = FALSE, no_max = isTRUE(meta$no_max),
                value_settled = isTRUE(meta$value_settled), se_settled = isTRUE(meta$se_settled),
                se_scored = !isFALSE(meta$se_scored), short_floor = as.numeric(meta$short_floor %||% 0),
                gap = jr[[paste0(arm, "_gap")]])
      if (length(kk)) {
        s <- se[kk]; f2 <- sr[kk]; lost <- !is.finite(s)
        both <- is.finite(s) & is.finite(f2) & f2 > 0
        r$se_rel <- if (any(both)) max(abs(s[both] / f2[both] - 1)) else NA
        r$se_lost_wrong <- paste(kk[lost & is.finite(f2)], collapse = ";")
        r$se_finite_wrong <- paste(kk[!lost & is.infinite(f2)], collapse = ";")
      } else if (isTRUE(r$se_scored)) r$se_settled <- FALSE
      c(fc_classify(r), r$se_finite_wrong %||% "", r$se_lost_wrong %||% "", signif(r$se_rel %||% NA, 3))
    }
    s1 <- score(a$se)
    se2 <- a$se
    if (!is.null(sp)) { kl <- intersect(names(se2), names(sp)[!is.finite(sp)]); se2[kl] <- Inf }
    s2 <- score(se2)
    rows[[length(rows) + 1]] <- data.frame(id = id, kind = jr$kind, arm = arm,
      lane = jr[[paste0(arm, "_outcome")]], rescored = s1[1], finite_wrong = s1[2], lost_wrong = s1[3],
      se_rel = s1[4], with_pkg_verdict = s2[1], se_rel_masked = s2[4], stringsAsFactors = FALSE)
  }
}
R <- do.call(rbind, rows)
cat("rescored equals the lane's outcome on", sum(R$rescored == R$lane), "of", nrow(R), "arm rows\n")
cat("\nCONTROL arm rows not CORRECT as the lane scores them:\n")
print(R[R$kind == "CONTROL" & !grepl("^CORRECT", R$lane), ], row.names = FALSE)
cls <- function(x) sub("-(QUIET|WARNED|SILENT)$", "", x)
for (kd in c("CONTROL", "DEFECT")) {
  cat("\n", kd, ": outcome counts per arm, lane scoring vs with the package's lost set kept\n")
  for (arm in arms) {
    x <- R[R$kind == kd & R$arm == arm, ]
    cat(sprintf("  %-7s lane: %s | with verdict: %s\n", arm,
                paste(names(table(cls(x$lane))), table(cls(x$lane)), sep = "=", collapse = " "),
                paste(names(table(cls(x$with_pkg_verdict))), table(cls(x$with_pkg_verdict)), sep = "=", collapse = " ")))
  }
}
cat("\nDEFECT rows whose outcome changes when the package's lost set is kept:\n")
print(R[R$kind == "DEFECT" & cls(R$lane) != cls(R$with_pkg_verdict), ], row.names = FALSE)
