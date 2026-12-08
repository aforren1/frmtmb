# Lane nlpole2 (copied from lane nlpole's dev/nlpole-survey.R, removed at
# 259949fc): run one of lane nlstop2's survey scripts (fresh rows, scan
# rows, limit battery; copies in dev/nlpole2-hist/) on this lane's arms,
# and count what the pole restart costs. The script's own setup line is
# replaced by dev/nlpole2-common.R. Prints, besides the script's ROW lines,
# one ESC line per call of nl_pole_escape() (the hole, past and far starts
# it ran) and a COST line at the end: the objective and gradient
# evaluations of every optimize_obj() run, in all and inside
# nl_pole_escape(), the calls of nl_pole_walls() and their time, and the
# denominators nl_mono_walls() read (after arm).
# NLPOLE2_ARM=before|after Rscript dev/nlpole2-survey.R <script> [args]
argv <- commandArgs(trailingOnly = TRUE)
script <- argv[1]
rest <- argv[-1]
source("dev/rel088-kt/nlpole2-nlpole2-common.R")
llp <- function(r) {
  if (iserr(r) || is.null(r$opt)) return(NA_real_)
  v <- suppressWarnings(as.numeric(logLik_penalized(r)))
  if (is.finite(v)) v else NA_real_
}
fresh_defs <- function(env = parent.frame()) {
  src <- parse("dev/nlpole2-hist/nlstop-fresh.R")
  keep <- vapply(src, function(e) {
    is.call(e) && identical(e[[1L]], as.name("<-")) &&
      as.character(e[[2L]])[1] %in% c("F", "pos", "B", "gen", "form")
  }, NA)
  for (e in src[keep]) eval(e, env)
  invisible(NULL)
}
cost <- new.env()
cost$ev <- 0
cost$ev_esc <- 0
cost$in_esc <- FALSE
cost$n_esc <- 0L
cost$holes <- 0L
cost$past <- 0L
cost$far <- 0L
cost$walls <- 0L
cost$walls_t <- 0
cost$mono <- 0L
cost$mono_read <- 0L
suppressMessages(trace("optimize_obj", exit = quote({
  .nlb <- get("cost", envir = globalenv())
  .nlv <- returnValue()$evals
  if (is.numeric(.nlv)) {
    .nlb$ev <- .nlb$ev + sum(.nlv)
    if (.nlb$in_esc) .nlb$ev_esc <- .nlb$ev_esc + sum(.nlv)
  }
}), print = FALSE, where = ns))
suppressMessages(trace("nl_pole_escape", tracer = quote({
  .nlb <- get("cost", envir = globalenv()); .nlb$in_esc <- TRUE
}), exit = quote({
  .nlb <- get("cost", envir = globalenv())
  .nlb$in_esc <- FALSE
  .nlb$n_esc <- .nlb$n_esc + 1L
  if (exists("checks", inherits = FALSE)) {
    .nlk <- vapply(checks, function(ck) ck$kind %||% "past", "")
    .nlb$holes <- .nlb$holes + sum(.nlk == "hole")
    .nlb$past <- .nlb$past + sum(.nlk == "past")
    .nlb$far <- .nlb$far + sum(.nlk == "far")
    cat("ESC holes", sum(.nlk == "hole"), "past", sum(.nlk == "past"),
        "far", sum(.nlk == "far"), "\n")
  }
}), print = FALSE, where = ns))
suppressMessages(trace("nl_pole_walls", tracer = quote({
  .nlw_t0 <- proc.time()[["elapsed"]]
}), exit = quote({
  .nlb <- get("cost", envir = globalenv())
  .nlb$walls <- .nlb$walls + 1L
  .nlb$walls_t <- .nlb$walls_t + proc.time()[["elapsed"]] - .nlw_t0
}), print = FALSE, where = ns))
if (exists("nl_mono_walls", envir = ns)) {
  suppressMessages(trace("nl_mono_walls", exit = quote({
    .nlb <- get("cost", envir = globalenv())
    .nlb$mono <- .nlb$mono + 1L
    if (!is.null(returnValue())) .nlb$mono_read <- .nlb$mono_read + 1L
  }), print = FALSE, where = ns))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
lines <- readLines(script)
lines <- sub('^source[(]"dev/nlstop2-common.R"[)]', "invisible(NULL)", lines)
commandArgs <- function(trailingOnly = FALSE) rest
.nlb_t0 <- proc.time()[["elapsed"]]
eval(parse(text = lines), envir = globalenv())
cat(sprintf(paste0("COST script %s args %s arm %s | escapes %d holes %d ",
                   "past %d far %d | evals %d in escape %d | walls %d ",
                   "%.2f s mono %d read %d | secs %.1f\n"),
            script, paste(rest, collapse = " "), arm, cost$n_esc,
            cost$holes, cost$past, cost$far, as.integer(cost$ev),
            as.integer(cost$ev_esc), cost$walls, cost$walls_t, cost$mono,
            cost$mono_read, proc.time()[["elapsed"]] - .nlb_t0))
