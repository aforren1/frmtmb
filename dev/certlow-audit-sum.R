# Lane certlow, review B1: sum up the audit TSVs that dev/certlow-audit-run.R
# writes (one row per parameter that a fit's standard-error check loses
# as "flat", with the class se_lost_undetermined() gives it).
#   Rscript dev/certlow-audit-sum.R [dir]
# Columns: test, par, class, est, code, at_max, grad, where, level,
# reasons, event. An event is one se_lost_undetermined() call, the unit of
# the SELOST_FLAT count (505 on the review's runs).
a <- commandArgs(TRUE)
dir <- if (length(a)) a[1] else "dev/certlow-audit"
fs <- list.files(dir, pattern = "[.]tsv$", full.names = TRUE)
rd <- function(f) {
  # a deferred check whose fit_cert() gave no level wrote 10 fields: the
  # level is missing, not the event
  sp <- strsplit(readLines(f, warn = FALSE), "\t", fixed = TRUE)
  sp <- lapply(sp, function(r) {
    if (length(r) == 10L) c(r[1:8], NA, r[9:10]) else r
  })
  if (!length(sp)) return(NULL)
  x <- as.data.frame(do.call(rbind, sp), stringsAsFactors = FALSE)
  names(x) <- c("test", "par", "class", "est", "code", "at_max", "grad",
                "where", "level", "reasons", "event")[seq_len(ncol(x))]
  x$file <- sub("[.]tsv$", "", basename(f))
  # a TSV from before the event column: one event per row
  if (is.null(x$event)) x$event <- paste0(x$file, "#row", seq_len(nrow(x)))
  x
}
x <- do.call(rbind, lapply(fs[file.size(fs) > 0], rd))
cat("files with a flat loss:", length(unique(x$file)), "of", length(fs),
    "audited\n")
cat("parameter rows:", nrow(x), " events:", length(unique(x$event)), "\n")
grp <- function(cl) {
  ifelse(grepl("LOSTFLAT", cl), "undetermined (alias/ridge)",
         ifelse(grepl("edge", cl), "edge (keeps se)",
                ifelse(cl == "held", "held by another verdict",
                       "other (keeps se)")))
}
# a class is "class:tier-3 source" since driver 6
x$kind <- sub(":.*", "", x$class)
x$src0 <- ifelse(grepl(":", x$class), sub(".*:", "", x$class), NA)
x$group <- grp(x$kind)
cat("\n== parameter rows by class\n")
print(table(x$class))
cat("\n== parameter rows by class and tier-3 source\n")
print(table(x$kind, x$src0, useNA = "ifany"))
# an event's class is its worst row's: lost_flat if any row is, then edge,
# held, other
ord <- c("undetermined (alias/ridge)", "edge (keeps se)",
         "held by another verdict", "other (keeps se)")
ev <- tapply(match(x$group, ord), x$event, min)
ev <- stats::setNames(ord[ev], names(ev))
cat("\n== events by class (an event's worst row)\n")
print(table(factor(ev, levels = ord)))
cat("\n== events by file and class\n")
ef <- x$file[match(names(ev), x$event)]
print(table(ef, factor(ev, levels = ord)))
cat("\n== level of the fit by event class\n")
el <- x$level[match(names(ev), x$event)]
ew <- x$where[match(names(ev), x$event)]
print(table(factor(ev, levels = ord), el, useNA = "ifany"))
# a deferred check's row is written before se_report() raises its
# verdict, so its level is the one before; only "fit" rows read the
# level frm() returned
cat("\n== the same, at the fit only (frm() returned this level)\n")
print(table(factor(ev, levels = ord)[ew == "fit"], el[ew == "fit"],
            useNA = "ifany"))
cat("\n== events by where the check ran\n")
print(table(factor(ev, levels = ord), ew))
cat("\n== every undetermined (lost_flat) event: file, test, parameters\n")
lf <- names(ev)[ev == ord[1]]
for (e in lf) {
  r <- x[x$event == e & grepl("LOSTFLAT", x$class), ]
  cat(sprintf("%s | %s | %s | code %s at_max %s | %s | %s\n", r$file[1],
              substr(r$test[1], 1, 70), paste(r$par, collapse = ","),
              r$code[1], r$at_max[1], r$level[1], r$reasons[1]))
}
cat("\n== distinct (file, test) of the undetermined events, with counts\n")
k <- paste(x$file, "|", substr(x$test, 1, 80))[match(lf, x$event)]
print(sort(table(k), decreasing = TRUE))
cat("\n== events whose fit reads undetermined with no lost_flat row\n")
nl <- names(ev)[ev != ord[1] & el %in% "undetermined"]
for (e in nl) {
  r <- x[x$event == e, ]
  cat(sprintf("%s | %s | %s | %s | %s\n", r$file[1], substr(r$test[1], 1, 70),
              paste(r$par, "=", r$class, collapse = ","), r$level[1],
              r$reasons[1]))
}
cat("\n== recount: events of class other, events with an edge-neg row, and\n")
cat("   events with a row an exact null re-tagged; file | test | row kinds\n")
cat("   (kind:tier-3 source) | level, with counts\n")
rk <- tapply(paste0(x$kind, ":", x$src0), x$event, function(v) {
  paste(sort(unique(v)), collapse = ",")
})
hasneg <- tapply(x$kind == "edge-neg", x$event, any)
retag <- tapply(x$kind %in% c("alias-LOSTFLAT", "design-LOSTFLAT") &
                  !x$src0 %in% c("design", NA), x$event, any)
sel <- names(ev)[ev == "other (keeps se)" | hasneg[names(ev)] |
                   retag[names(ev)]]
key <- paste(x$file[match(sel, x$event)], "|",
             substr(x$test[match(sel, x$event)], 1, 60), "|", rk[sel], "|",
             x$level[match(sel, x$event)])
tb <- sort(table(key), decreasing = TRUE)
for (k in names(tb)) cat(sprintf("%3d  %s\n", tb[[k]], k))
cat("AUDIT SUM DONE\n")
