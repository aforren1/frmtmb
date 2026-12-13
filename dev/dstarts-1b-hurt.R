# Lane dstarts, phase 1b: why does switching a path off give a better fit
# on d-slope-grbyz (sd_up_escape) and d-nl-pole-ownside
# (nl_basis_descent)? Draw 0 of each, the path traced: the objective it
# was handed (opt$objective), the tape's value at that point, and the same
# for the point it returned; then the final fit's objective.
#   Rscript dev/dstarts-1b-hurt.R   (log dev/dstarts-1b-hurt.log)
source("dev/dstarts-1b-lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
ns <- asNamespace("frmtmb")
show <- function(tag, o, obj) {
  v <- tryCatch(as.numeric(obj$fn(o$par)), error = function(e) NA)
  cat(sprintf("  %-28s opt$objective %.10f  obj$fn(par) %.10f  code %s\n",
              tag, as.numeric(o$objective), v, format(o$convergence)))
}
probe <- function(id, fname, getin) {
  cs <- fc_load_cases(id)[[1]]
  d <- fc_draw_data(cs, 0)
  E <- new.env()
  f0 <- get(fname, envir = ns)
  g <- function(...) {
    a <- list(...)
    inp <- getin(a)
    show(paste(fname, "in"), inp$opt, inp$obj)
    r <- f0(...)
    if (!is.null(r)) show(paste(fname, "out"), r, inp$obj) else
      cat("  ", fname, "returned NULL\n")
    r
  }
  utils::assignInNamespace(fname, g, ns = "frmtmb")
  cat(id, "\n")
  fit <- suppressWarnings(suppressMessages(cs$fit(d)))
  utils::assignInNamespace(fname, f0, ns = "frmtmb")
  show("final fit", fit$opt, fit$obj)
  cat("  route (b) point on the fit:", !is.null(fit$opt$prefit_point), "\n")
}
probe("d-slope-grbyz", "sd_up_escape",
      function(a) list(opt = a[[1]]$opt, obj = a[[1]]$obj))
probe("d-nl-pole-ownside", "nl_basis_descent",
      function(a) list(opt = a[[2]], obj = a[[1]]))
probe("d-gp-hbypois", "gp_second_descent",
      function(a) list(opt = a[[2]], obj = a[[1]]))
