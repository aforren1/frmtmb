# Lane dcond (design round d089), phase 1a, item 1: the candidate list.
#
# Every top-level definition in core R/ and in extensions/*/R/ is read
# with the parser (not a regex over lines), and each one whose NAME or
# BODY matches the coordinate vocabulary below becomes a candidate.
# dev/design-d089/dcond-classify.tsv must map every candidate to an
# inventory row or to an exclusion with its reason; this script fails
# when one is unmapped, or when the classification names a definition
# that no longer exists. That join is the completeness check: a piece of
# coordinate machinery escapes it only if neither its name nor its body
# uses any word of the vocabulary.
#
# Run: Rscript dev/dcond-scan.R  (from the worktree root)
# Output: dev/dcond-out/candidates.tsv, dev/dcond-out/scan.txt

root <- normalizePath(".", winslash = "/")
out_dir <- file.path(root, "dev", "dcond-out")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

files <- c(Sys.glob(file.path(root, "R", "*.R")),
           Sys.glob(file.path(root, "extensions", "*", "R", "*.R")))

# Words that name a change of coordinates or scale, for the optimizer,
# the inner problem, the Hessian or the standard errors.
name_re <- paste0(
  "autoscale|scale|center|centre|basis|whiten|reparam|units|coords|",
  "kappa|jacobian|orthon|standardi|rescal|unscal|route_b|tape_noise|",
  "outer_re|remeasure|richardson|fn_scale|natural_finish|polish|",
  "smooth_sd|sd_up|inner_control|root_lossy|cancellation|",
  "re_basis|block_maps|theta_root|root_theta|prefit|step_size|",
  "fd_step|hess_step|axis|ord_shift|thresh|chol|cor_par|corr_par|",
  "(^|_)raw(_|$)|unconstrain|logit_|link_inv|tanh|",
  "hessian|(^|_)fd_|_steps$|_curv($|_|ed|ature)|sdreport|linkfun|",
  "log_sd|theta_index|",
  "obj_settle|natural")
# Fields and calls whose presence in a body means the body reads or sets
# coordinates: the optimizer's basis and units, the whitened beta, the
# centered tapes, the inner problem's control, and the QR / SVD / eigen
# decompositions used to build a basis.
body_re <- paste0(
  "par_units|[.]frmtmb_opt_basis|[.]frmtmb_fn_scale|beta_whiten|",
  "centered_tape|autoscale_map|autoscale_units|reparam_basis|",
  "design_whitener|reparam_hessian|inner[.]control|opt_coords|",
  "outer_re_coords|se_axis|predictor_units|smooth_fx_units|",
  "nl_par_units|fn_scale|parscale|ndeps")

defs <- list()
for (f in files) {
  ex <- tryCatch(parse(f, keep.source = TRUE), error = function(e) NULL)
  if (is.null(ex)) {
    cat("PARSE FAILED:", f, "\n")
    next
  }
  sr <- attr(ex, "srcref")
  lines <- readLines(f, warn = FALSE)
  for (i in seq_along(ex)) {
    e <- ex[[i]]
    if (!is.call(e)) next
    op <- as.character(e[[1L]])
    if (!op %in% c("<-", "=")) next
    lhs <- e[[2L]]
    if (!is.name(lhs) && !is.character(lhs)) next
    nm <- as.character(lhs)
    rhs <- e[[3L]]
    kind <- if (is.call(rhs) && identical(rhs[[1L]], as.name("function"))) {
      "function"
    } else "value"
    l1 <- sr[[i]][1L]
    l2 <- sr[[i]][3L]
    body <- paste(lines[l1:l2], collapse = "\n")
    # the roxygen title: the first paragraph of the #' block above
    j <- l1 - 1L
    rox <- character(0)
    while (j >= 1L && grepl("^#'", lines[j])) {
      rox <- c(lines[j], rox)
      j <- j - 1L
    }
    rox <- sub("^#' ?", "", rox)
    brk <- which(!nzchar(trimws(rox)) | grepl("^@", rox))
    para <- if (length(brk)) rox[seq_len(brk[1L] - 1L)] else rox
    title <- substr(paste(para, collapse = " "), 1L, 160L)
    nm_hit <- grepl(name_re, nm, ignore.case = TRUE)
    body_m <- regmatches(body, gregexpr(body_re, body))[[1L]]
    defs[[length(defs) + 1L]] <- data.frame(
      name = nm, kind = kind,
      file = sub(paste0(root, "/"), "", f, fixed = TRUE),
      line = l1, nlines = l2 - l1 + 1L,
      name_hit = nm_hit,
      body_hits = paste(sort(unique(body_m)), collapse = ","),
      title = gsub("\t", " ", title),
      stringsAsFactors = FALSE)
  }
}
all_defs <- do.call(rbind, defs)
all_defs$candidate <- all_defs$name_hit | nzchar(all_defs$body_hits)
cand <- all_defs[all_defs$candidate, ]
cand$pkg <- ifelse(grepl("^extensions/", cand$file),
                   sub("^extensions/([^/]+)/.*", "\\1", cand$file), "frmtmb")
cand$id <- paste(cand$pkg, cand$name, sep = "::")
all_defs$pkg <- ifelse(grepl("^extensions/", all_defs$file),
                       sub("^extensions/([^/]+)/.*", "\\1", all_defs$file),
                       "frmtmb")
all_defs$id <- paste(all_defs$pkg, all_defs$name, sep = "::")
utils::write.table(all_defs[, c("id", "kind", "file", "line", "nlines",
                                "candidate")],
                   file.path(out_dir, "defs.tsv"), sep = "\t",
                   quote = FALSE, row.names = FALSE)

utils::write.table(cand[, c("id", "kind", "file", "line", "nlines",
                            "name_hit", "body_hits", "title")],
                   file.path(out_dir, "candidates.tsv"), sep = "\t",
                   quote = FALSE, row.names = FALSE)

sink(file.path(out_dir, "scan.txt"), split = TRUE)
cat("dcond-scan.R  root:", root, "\n")
cat("files parsed:", length(files), "\n")
cat("top-level definitions:", nrow(all_defs),
    " functions:", sum(all_defs$kind == "function"), "\n")
cat("candidates:", nrow(cand), " by name:", sum(cand$name_hit),
    " by body only:", sum(!cand$name_hit), "\n")
print(table(cand$pkg))

cls_path <- file.path(root, "dev", "design-d089", "dcond-classify.tsv")
if (file.exists(cls_path)) {
  cls <- utils::read.delim(cls_path, stringsAsFactors = FALSE,
                           quote = "", comment.char = "")
  ok <- cls$id[!is.na(cls$class) & nzchar(cls$class) &
                 cls$class != "UNCLASSIFIED"]
  unmapped <- setdiff(cand$id, ok)
  stale <- setdiff(cls$id, all_defs$id)
  cat("classified rows:", nrow(cls), "\n")
  print(table(ifelse(grepl("^out:", cls$class), "out", cls$class)))
  cat("unmapped candidates:", length(unmapped), "\n")
  if (length(unmapped)) writeLines(paste("  UNMAPPED", unmapped))
  cat("classified ids that are not definitions:", length(stale), "\n")
  if (length(stale)) writeLines(paste("  STALE", stale))
  cat("RESULT", if (!length(unmapped) && !length(stale)) "complete" else
    "INCOMPLETE", "\n")
} else {
  cat("no classification file yet\n")
}
sink()
