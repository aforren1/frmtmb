# A test file whose subject is what a fit reaches by its own route (a
# start, a stop, a verdict, a likelihood) masks frm() with this. On a
# model of tier T3 the start check fits the model from 16 more starts,
# which costs several times the fit and can replace the point the test
# reads; test-cert-starts.R tests the check itself. A fit whose control
# names `starts` keeps it, and frmtmb::frm() is the unmasked function.
#
# The call is rebuilt and evaluated, not forwarded through `...`, so that
# frm() sees the caller's own expressions: the call it records (which
# update() evaluates again) and the argument names it reads.
frm_no_starts <- function(...) {
  cl <- match.call()
  cl[[1L]] <- quote(frmtmb::frm)
  ctl <- cl$control
  is_ctl <- function(f) {
    identical(f, quote(frmtmb_control)) ||
      identical(f, quote(frmtmb::frmtmb_control))
  }
  if (is.null(ctl)) {
    cl$control <- quote(frmtmb_control(starts = 0))
  } else if (is.call(ctl) && is_ctl(ctl[[1L]]) &&
             !"starts" %in% names(ctl)) {
    ctl$starts <- 0
    cl$control <- ctl
  }
  eval(cl, parent.frame())
}
