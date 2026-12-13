# Lane dcorpus, hand-back 2: which references changed between the state
# the review read (pass 2, dev/dcorpus-oldrefs2-out) and the punch-round
# references (dev/fitcorpus/data/refs): the value (more than 1e-6), the
# route B value, the settled status, and every parameter's SE used
# (more than 1e-6 relative, or finite against not).
#   Rscript dev/dcorpus-cmprefs.R
source("dev/fitcorpus/lib.R")
a0 <- commandArgs(TRUE)
old_dir <- if (length(a0)) a0[1] else "dev/dcorpus-oldrefs2-out"
new_dir <- "dev/fitcorpus/data/refs"
ids <- sub("[.]meta[.]tsv$", "", list.files(new_dir, "[.]meta[.]tsv$"))
num <- function(x) suppressWarnings(as.numeric(x))
num1 <- function(x) { x <- num(x); if (length(x)) x[1] else NA_real_ }
rows <- list()
for (id in ids) {
  nm <- fc_read_tsv(file.path(new_dir, paste0(id, ".meta.tsv")))
  of <- file.path(old_dir, paste0(id, ".meta.tsv"))
  if (!file.exists(of)) {
    rows[[id]] <- data.frame(id = id, change = "new case or new id",
                             detail = "")
    next
  }
  om <- fc_read_tsv(of)
  ch <- character(0)
  fo <- num1(om$fn_ref); fnw <- num1(nm$fn_ref)
  if (!identical(is.na(fo), is.na(fnw)) ||
      (is.finite(fo) && is.finite(fnw) && abs(fo - fnw) > 1e-6)) {
    ch <- c(ch, sprintf("value %.10g -> %.10g", fo, fnw))
  }
  ro <- num1(om$route_value); rn <- num1(nm$route_value)
  if (!identical(is.na(ro), is.na(rn)) ||
      (is.finite(ro) && is.finite(rn) && abs(ro - rn) > 1e-6)) {
    ch <- c(ch, sprintf("route B %.10g -> %.10g (%s)", ro, rn,
                        nm$route_how))
  }
  for (k in c("value_settled", "se_settled", "settled")) {
    a <- as.character(om[[k]] %||% NA); b <- as.character(nm[[k]] %||% NA)
    if (!identical(a, b)) ch <- c(ch, sprintf("%s %s -> %s", k, a, b))
  }
  ot <- file.path(old_dir, paste0(id, ".tsv"))
  nt <- file.path(new_dir, paste0(id, ".tsv"))
  if (file.exists(ot) && file.exists(nt)) {
    a <- fc_read_tsv(ot); b <- fc_read_tsv(nt)
    sa <- stats::setNames(num(if (!is.null(a$se_use)) a$se_use else if
      (is.null(a$se_ref)) rep(NA, nrow(a)) else
      a$se_ref), a$key)
    sb <- stats::setNames(if (is.null(b$se_use)) rep(NA_real_, nrow(b)) else
      num(b$se_use), b$key)
    kk <- intersect(names(sa), names(sb))
    d <- kk[!(is.na(sa[kk]) & is.na(sb[kk])) & (
      xor(is.finite(sa[kk]), is.finite(sb[kk])) |
        (is.finite(sa[kk]) & is.finite(sb[kk]) &
           abs(sb[kk] / sa[kk] - 1) > 1e-6))]
    if (length(d)) {
      ch <- c(ch, paste0("SE used: ", paste(sprintf("%s %.4g -> %.4g", d,
                                                     sa[d], sb[d]),
                                             collapse = ", ")))
    }
  }
  if (length(ch)) rows[[id]] <- data.frame(id = id, change = "changed",
                                           detail = paste(ch, collapse = "; "))
}
out <- do.call(rbind, rows)
if (is.null(out)) out <- data.frame(id = character(0), change = character(0),
                                    detail = character(0))
fc_write_tsv(out, if (length(a0) >= 2) a0[2] else "dev/dcorpus-cmprefs.tsv")
cat(sprintf("CMPREFS: %d references; %d changed or new\n", length(ids),
            nrow(out)))
for (i in seq_len(nrow(out))) {
  cat(sprintf("%-32s %s %s\n", out$id[i], out$change[i],
              substr(out$detail[i], 1, 400)))
}
