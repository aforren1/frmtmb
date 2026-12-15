# Lane certlow, review B1 audit: every standard-error loss with reason
# "flat" that se_report() judges (se_lost_undetermined()), one TSV row
# per parameter, with the class the rule gives it, the fit's estimate
# of it, the stop's code and measured maximum, and the fit's level and
# reasons once frm() returns. Prints nothing; changes nothing.
local({
  dir <- "C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-audit"
  dir.create(dir, showWarnings = FALSE)
  out <- file.path(dir, paste0(p, "--", basename(f), ".tsv"))
  unlink(out)
  st <- new.env()
  st$buf <- list()
  st$file <- out
  st$test <- function() {
    d <- NA_character_
    for (cl in sys.calls()) {
      fn <- tryCatch(deparse(cl[[1L]])[1L], error = function(e) "")
      if (fn %in% c("test_that", "testthat::test_that")) {
        d <- tryCatch(as.character(cl[[2L]])[1L], error = function(e) NA)
      }
    }
    gsub("[\t\n]", " ", d)
  }
  st$in_frm <- function() {
    any(vapply(sys.calls(), function(cl) {
      fn <- tryCatch(deparse(cl[[1L]])[1L], error = function(e) "")
      fn %in% c("frm", "frmtmb::frm")
    }, NA))
  }
  st$write <- function(rows, level, reasons) {
    for (r in rows) {
      cat(paste(c(r, level, reasons), collapse = "\t"), "\n", sep = "",
          file = st$file, append = TRUE)
    }
  }
  options(certlow.audit = st)
  ns <- asNamespace("frmtmb")
  suppressMessages(trace("se_lost_undetermined", where = ns, print = FALSE,
    exit = quote({
      .st <- getOption("certlow.audit")
      if (!is.null(.st) && exists("src", inherits = FALSE)) {
        .fl <- which(lost == "flat")
        .cf <- if (exists("conf", inherits = FALSE)) conf else character(0)
        .eg <- if (exists("one", inherits = FALSE) &&
                     exists("edge", inherits = FALSE)) {
          names(lost)[one[edge]]
        } else character(0)
        .on <- tryCatch(outer_par_names(fit), error = function(e) NULL)
        .p <- fit$opt$par
        .rows <- lapply(.fl, function(i) {
          nm <- names(lost)[i]
          s <- unname(src[i])
          cls <- if (nm %in% named) "held" else
            if (is.na(s) || !nzchar(s)) "nosrc" else
              if (s %in% c("edge", "row", "neg", "joint")) paste0("edge-", s) else
                if (s == "design") "design-LOSTFLAT" else
                  if (!nm %in% .cf) "sub-unconfirmed" else
                    if (nm %in% .eg) "sub-edge" else "sub-confirmed-LOSTFLAT"
          est <- if (!is.null(.on)) .p[match(nm, .on)] else NA
          c(.st$test(), nm, cls, format(signif(est, 4)),
            format(fit$opt$convergence %||% NA),
            format(isTRUE(fit$cache$conv_at_max)),
            format(signif(as.numeric(fit$cache$grad_verdict$gmax %||%
                                       fit$cache$conv_grad %||% NA)[1L], 3)),
            if (.st$in_frm()) "fit" else "deferred")
        })
        if (.st$in_frm()) {
          .st$buf <- c(.st$buf, .rows)
        } else {
          .lv <- tryCatch(fit_cert(fit)$level, error = function(e) NA)
          .rs <- tryCatch(paste(names(fit_cert(fit)$reasons), collapse = ";"),
                          error = function(e) NA)
          .st$write(.rows, .lv, .rs)
        }
      }
    })))
  suppressMessages(trace("frm", where = ns, print = FALSE,
    exit = quote({
      .st <- getOption("certlow.audit")
      if (!is.null(.st) && length(.st$buf)) {
        .f <- returnValue(NULL)
        .lv <- tryCatch(.f$cert$level, error = function(e) NA)
        .rs <- tryCatch(paste(names(.f$cert$reasons), collapse = ";"),
                        error = function(e) NA)
        .st$write(.st$buf, .lv %||% NA, .rs %||% NA)
        .st$buf <- list()
      }
    })))
})
