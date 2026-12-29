# Switches fit paths off in the loaded frmtmb namespace, for the pruning
# round (design-certification.md, "Round R3"): a path is deleted only where
# no draw and no test is worse without it. Nothing in the package changes.
# Sourced by prune-run.R (the corpus) and prune-tests.R (the test suite).
pr_paths <- c("gp_start_scan", "gp_second_descent", "autoscale_starts",
              "elf_scan_late", "fit_recovery_starts", "gev_xi_slope",
              "natural_finish", "nl_fit_off_saddle", "nonfinite_not_converged",
              "open_end_rescue", "optimizer_from_best")
# The off bodies of the last eight are the ones r2cases-pathoff.R measured
# on 0.89.1, read from that file so the two runs compare like with like.
pr_off <- local({
  ex <- parse("dev/r2cases-pathoff.R", keep.source = FALSE)
  hit <- Filter(function(e) is.call(e) && identical(e[[1]], quote(`<-`)) &&
                  identical(e[[2]], quote(po_tab)), as.list(ex))
  tab <- eval(hit[[1]][[3]])
  c(lapply(tab, `[[`, "off"),
    list(
      # the cold start: no marginal, working response, body or grid start
      gp_start_scan = quote(obj),
      # the first descent's optimum
      gp_second_descent = quote(opt),
      # the default's own route, its conditions said as they come
      autoscale_starts = quote(run(control, NULL, own = TRUE))))
})[pr_paths]
# by name: an off body may itself be NULL
stopifnot(identical(names(pr_off), pr_paths))

# Parts of the gp() start code prune-gp.R did not settle alone, by the same
# names in prune-tests.R; not among "all", which is the eleven paths.
pr_parts <- list(gp_profile_applies = quote(FALSE),
                 gp_mean_relin_applies = quote(FALSE),
                 gp_hsgp_relin = quote(NULL))
pr_off <- c(pr_off, pr_parts)

pr_calls <- new.env()
pr_hit <- function(nm) {
  pr_calls[[nm]] <- (pr_calls[[nm]] %||% 0L) + 1L
  invisible()
}
# Every path gets a call counter; those in `off` get their off body too.
pr_install <- function(off = character(0)) {
  bad <- setdiff(off, names(pr_off))
  if (length(bad)) stop("no such path: ", paste(bad, collapse = ", "))
  ns <- asNamespace("frmtmb")
  # a build without a retired path runs the rest
  for (p in intersect(union(pr_paths, off), ls(ns, all.names = TRUE))) {
    f <- get(p, envir = ns, inherits = FALSE)
    b <- if (p %in% off) pr_off[[p]] else body(f)
    body(f) <- bquote({
      .(pr_hit)(.(p))
      .(b)
    })
    unlockBinding(p, ns)
    assign(p, f, envir = ns)
    lockBinding(p, ns)
  }
  cat("PRUNE off:", if (length(off)) paste(off, collapse = ",") else "none", "\n")
  invisible()
}
pr_arg <- function(x) switch(x, none = character(0), all = pr_paths,
                             strsplit(x, ",", fixed = TRUE)[[1]])

# Records when a path changes a fit, not only when it is called. The
# saddle restart acts where a restart round keeps a fit.
pr_acts <- new.env()
pr_act_of <- list(
  natural_finish = function(rv) !is.null(rv$natural_finish),
  nonfinite_not_converged = function(rv)
    isTRUE(grepl("at the reported optimum, not finite", rv$message)),
  fit_recovery_starts = function(rv) length(rv) > 0L,
  optimizer_from_best = function(rv) is.list(rv) && !is.null(rv$par),
  nl_restart_round = function(rv) !is.null(rv$best),
  elf_scan_late = function(rv) !is.null(rv$opt$elf_scan),
  gev_xi_slope = function(rv) !is.null(rv))
pr_watch <- function() {
  ns <- asNamespace("frmtmb")
  for (p in names(pr_act_of)) {
    f <- get(p, envir = ns, inherits = FALSE)
    see <- local({
      p <- p
      function(rv) if (isTRUE(tryCatch(pr_act_of[[p]](rv),
                                       error = function(e) FALSE)))
        pr_acts[[p]] <- (pr_acts[[p]] %||% 0L) + 1L
    })
    # `on.exit(add = TRUE)` calls of the function itself stay
    body(f) <- bquote({
      on.exit(.(see)(returnValue(NULL)), add = TRUE)
      .(body(f))
    })
    unlockBinding(p, ns)
    assign(p, f, envir = ns)
    lockBinding(p, ns)
  }
}
pr_acted <- function() {
  v <- unlist(mget(ls(pr_acts), envir = pr_acts))
  v[v > 0]
}
