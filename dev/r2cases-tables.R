# The data tables of lane r2cases (round R2) from a scoring run: the rows
# of the new cases in baseline-088.tsv's columns into
# data/baseline-089-new.tsv, the new CONTROL cases into
# data/controls-ext.tsv, and (part 1) every R2 item into
# data/considered.tsv. Rows of the same ids are replaced; every other line
# of a tracked table is kept byte for byte (new lines are appended with
# its CRLF ending). No R package is loaded.
#   bash dev/fitcorpus/rscript.sh dev/r2cases-tables.R <results.tsv> <ids-file> [considered]
# Run from the worktree root. <ids-file>: one line, ids separated by
# commas. "considered" also writes part 1's R2 items. The last line
# printed is "TABLES DONE ...".
a <- commandArgs(TRUE)
res_path <- a[1]
ids <- strsplit(trimws(readLines(a[2], warn = FALSE)[1]), ",", fixed = TRUE)[[1]]
do_considered <- length(a) >= 3 && identical(a[3], "considered")
source("dev/fitcorpus/lib.R")
dd <- file.path(fc_root(), "data")

res <- fc_read_tsv(res_path)
res[] <- lapply(res, as.character)
res <- res[res$id %in% ids, ]
miss <- setdiff(ids, res$id)
if (length(miss)) stop("no rows for: ", paste(miss, collapse = ", "))

# ---- baseline-089-new.tsv: baseline-088.tsv's columns, every draw
b88 <- readLines(file.path(dd, "baseline-088.tsv"), n = 1L)
cols <- strsplit(sub("\r$", "", b88), "\t", fixed = TRUE)[[1]]
if (!all(cols %in% names(res))) {
  stop("columns missing: ", paste(setdiff(cols, names(res)), collapse = ", "))
}
bn <- file.path(dd, "baseline-089-new.tsv")
new <- res[cols]
if (file.exists(bn)) {
  old <- fc_read_tsv(bn)
  old[] <- lapply(old, as.character)
  new <- rbind(old[!old$id %in% ids, cols], new)
}
new <- new[order(new$id, as.integer(new$k)), ]
fc_write_tsv(new, bn)

# ---- per case: outcomes over every draw, seconds per draw, reference
refs <- fc_read_tsv(file.path(dd, "references.tsv"))
ref_word <- function(id) {
  r <- refs[refs$id == id, ]
  if (!nrow(r)) return("NONE")
  if (isTRUE(as.logical(r$no_max))) return("SETTLED (no_max)")
  if (isTRUE(as.logical(r$settled))) return("SETTLED")
  if (isTRUE(as.logical(r$value_settled))) {
    return(paste0("VALUE SETTLED (SEs: ", r$why, ")"))
  }
  paste0("UNSETTLED (", r$why, ")")
}
outc <- function(id) {
  t <- table(res$outcome[res$id == id])
  paste(names(t), t, sep = "=", collapse = " ")
}
spd <- function(id) {
  format(mean(as.numeric(res$fit_sec[res$id == id])), digits = 3)
}
cases <- fc_load_cases(paste(ids, collapse = ","))
names(cases) <- vapply(cases, `[[`, "", "id")

# append `rows` (a data frame in the table's columns) to a tracked TSV,
# dropping its lines whose first field is one of `drop`; other lines are
# kept as they are
append_rows <- function(path, rows, drop) {
  ln <- readLines(path, warn = FALSE)
  crlf <- any(grepl("\r$", ln)) ||
    grepl("\r\n", readChar(path, file.size(path), useBytes = TRUE), fixed = TRUE)
  first <- sub("\t.*$", "", ln)
  keep <- c(TRUE, !first[-1L] %in% drop)
  tmp <- tempfile(fileext = ".tsv")
  fc_write_tsv(rows, tmp)
  add <- readLines(tmp)[-1L]
  out <- c(sub("\r$", "", ln[keep]), add)
  con <- file(path, open = "wb")
  writeLines(out, con, sep = if (crlf) "\r\n" else "\n")
  close(con)
  length(add)
}

# ---- controls-ext.tsv: the new CONTROL cases
ce <- file.path(dd, "controls-ext.tsv")
ce_cols <- strsplit(sub("\r$", "", readLines(ce, n = 1L)), "\t",
                    fixed = TRUE)[[1]]
ctl <- Filter(function(cs) identical(cs$kind, "CONTROL"), cases)
crow <- do.call(rbind, lapply(ctl, function(cs) {
  data.frame(id = cs$id, extension = cs$extension,
             family_group = cs$family_group, re = cs$re, method = cs$method,
             source = cs$source, ref = ref_word(cs$id),
             check_outcome = outc(cs$id), seconds_per_draw = spd(cs$id),
             note = paste("round R2 (lane r2cases); outcomes over every ulp",
                          "draw on rellib-r31 (frmtmb 0.89.1)"),
             stringsAsFactors = FALSE)[ce_cols]
}))
n_ce <- if (is.null(crow)) 0L else append_rows(ce, crow, crow$id)

# ---- considered.tsv: every R2 item, with its case or why none
n_co <- 0L
if (do_considered) {
  co <- file.path(dd, "considered.tsv")
  co_cols <- strsplit(sub("\r$", "", readLines(co, n = 1L)), "\t",
                      fixed = TRUE)[[1]]
  sec <- "0.89.1 (R2)"
  by <- "lane r2cases (round R2)"
  it <- function(item, status, case_id, reason) {
    data.frame(section = sec, item = item, status = status,
               case_id = case_id, reason = reason, stringsAsFactors = FALSE)
  }
  items <- rbind(
    it("autoscale_starts() keeps a default fit 2.27 below another", "case",
       "d-slope-grbyz", "existing case"),
    it("The Hill body on step data, NaN tape at the maximum", "case",
       "d-nl-hill-step", "existing case"),
    it("The cumulative a * xp^b fit of seed 22 has no maximum", "case",
       "d-nl-cumpow-s22", "existing case"),
    it("A skew-normal fit stops quietly at an interior point", "case",
       "d-sn-nest-limit",
       paste("new: nested quadrature, data seed 20261212; no maximum, the",
             "supremum is the half-normal limit (154.6475739075)")),
    it("A ridge fit stops 267 below its maximum, no 'short'", "case",
       "d-nl-ridge-band",
       paste("new: a / (sinh(b) - x), nl_starts = FALSE, seed 1; route B",
             "an exact profile over every gap between the poles")),
    it("The weak-prior ridge construction at data seeds 78 and 79", "case",
       "d-nl-ridge-weakprior-s78;d-nl-ridge-weakprior-s79",
       "new: copies of d-nl-ridge-weakprior at seeds 78 and 79"),
    it("A short gp() fit reads as a field at its white limit", "case",
       "d-gp-hbypois;d-gp-hsgp-sigz", "existing cases"),
    it("A 'Boundary fit' message certifies short gp() fits", "case",
       "d-gp-by-step;d-gp-byiso-step;d-gp-zby-step", "existing cases"),
    it("The exact variance alias of two group sds", "case (NOREPRO)",
       "n-alias-ri-ml8",
       paste("new: warned at the first SE use on seeds 1 to 8 on 0.89.1",
             "(both log sds NaN), so not a defect")),
    it(paste("An identified nonlinear body whose design reading is too",
             "asymmetric reads undetermined, SEs NaN"), "case (NOREPRO)",
       "n-nl-body-asym",
       paste("new: the test's reparam_aexp_fit(2, 0.05); the reference loses",
             "b0 to b5 at unit diagonal, so the NaN SEs score as lost-right",
             "and the item does not show")),
    it("Start dependence of the alias fit (REML)", "case", "d-alias-ri-reml",
       "existing case"),
    it("cs slope at its correlation limit, draw 2", "case",
       "d-cs-slope-corlim", "existing case"),
    it("sar() on a complete graph warns where the fit is right", "case",
       "c-ext-spat-sar-complete",
       "new CONTROL; a false alarm of 0.89.1 (frmtmb_spatial_warning)"),
    it("smooth_sd_refit()'s design cases (RETIRE-IF in R2)", "case",
       paste("c-ssr-f11-s5;c-ssr-f11-s8;c-ssr-f11-s14;c-ssr-f11-s46;",
             "c-ssr-smre-s20", sep = ""),
       "new CONTROLs; dev/r2cases-smoothsd.R runs them with the path off"),
    it("Run-off cutpoints of ordbeta and thres fits (HIGH)", "no case",
       "", paste("no maximum exists: the corpus scores any returned fit",
                 "SHORT, whatever its SE display, so a case measures nothing")),
    it("OpenBLAS: vcov()'s ordinal-threshold block NaN on rows no verdict names",
       "no case", "", "platform only (OpenBLAS); the corpus runs R's BLAS"),
    it("Two Newton thresholds; frmtmb_discrete_loglik", "no case", "",
       "no construction given or found"),
    it(paste("cert short-verdict SE suspension; cert_prior_concave on a",
             "vector; the frm_warning API; cert_tier for cens/trunc;",
             "bootstrap; Stan BFMI; the ord_degenerate record"), "no case",
       "", "not a fit or SE item: the corpus scores a fit's value and SEs"),
    it("olre items (student, mo on sigma, nlev 1, RE on sigma, cell cost, docs)",
       "no case", "", "lane olre's items; no construction given")
  )
  first <- function(x) strsplit(x, ";", fixed = TRUE)[[1]][1]
  items$check_outcome_2draws_prebaseline <- vapply(items$case_id, function(x) {
    if (!nzchar(x)) return("")
    f <- first(x)
    if (f %in% res$id) {
      t <- table(res$outcome[res$id == f & as.integer(res$k) <= 1L])
      paste(names(t), t, sep = "=", collapse = " ")
    } else "existing case"
  }, "")
  items$ref_at_check <- vapply(items$case_id, function(x) {
    if (!nzchar(x)) "" else ref_word(first(x))
  }, "")
  items$seconds_per_draw <- vapply(items$case_id, function(x) {
    f <- if (nzchar(x)) first(x) else ""
    if (f %in% res$id) spd(f) else ""
  }, "")
  items$built_by <- by
  items <- items[co_cols]
  # replace this lane's earlier rows (same section and builder)
  ln <- readLines(co, warn = FALSE)
  mine <- startsWith(ln, paste0(sec, "\t")) &
    endsWith(sub("\r$", "", ln), paste0("\t", by))
  if (any(mine)) {
    crlf <- grepl("\r\n", readChar(co, file.size(co), useBytes = TRUE),
                  fixed = TRUE)
    con <- file(co, open = "wb")
    writeLines(sub("\r$", "", ln[!mine]), con, sep = if (crlf) "\r\n" else "\n")
    close(con)
  }
  n_co <- append_rows(co, items, character(0))
}

cat("baseline-089-new.tsv:", nrow(new), "rows,",
    length(unique(new$id)), "cases\n")
cat("controls-ext.tsv: appended", n_ce, "rows\n")
cat("considered.tsv: appended", n_co, "rows\n")
cat("per case: outcomes; ref\n")
for (id in ids) cat(sprintf("%-28s %-40s %s\n", id, outc(id), ref_word(id)))
cat("TABLES DONE", length(ids), "cases\n")
