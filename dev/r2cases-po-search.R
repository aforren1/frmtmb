# Lane r2cases part 2: the search for data on which the triggers that the
# probe did not see fire do fire (open_end_rescue, nonfinite_not_converged,
# fit_recovery_starts, optimizer_from_best). Each candidate fit runs with
# counters on the functions that show the trigger:
# - open_end_rescue past its early return: open_end_coords() calls;
#   open_end_failed(): a failed box run handed to the rescue
# - nonfinite_not_converged: calls where it changed the code
# - fit_recovery_starts, optimizer_from_best: calls (they run only after
#   the optimizer failed)
#   bash dev/fitcorpus/rscript.sh dev/r2cases-po-search.R <lib>
# Run from the worktree root. Last line: "PO SEARCH DONE ...".
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
ns <- asNamespace("frmtmb")
cnt <- new.env()
bump <- function(k) assign(k, (get0(k, envir = cnt) %||% 0L) + 1L, envir = cnt)
for (nm in c("open_end_coords", "open_end_failed", "open_end_rescue",
             "fit_recovery_starts", "optimizer_from_best")) {
  suppressMessages(trace(nm, where = ns, print = FALSE,
                         tracer = bquote(bump(.(nm)))))
}
nf_code <- new.env()
suppressMessages(trace("nonfinite_not_converged", where = ns, print = FALSE,
  tracer = quote(assign("in_code", res$convergence, envir = nf_code)),
  exit = quote(if (!identical(as.integer(returnValue(NULL)$convergence),
                              as.integer(nf_code$in_code)))
    bump("nonfinite_acted"))))

try_fit <- function(label, expr) {
  rm(list = ls(cnt), envir = cnt)
  t0 <- proc.time()[[3]]
  r <- tryCatch(withCallingHandlers(expr,
    warning = function(w) {
      bump(paste0("W:", class(w)[1]))
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage")),
    error = function(e) e)
  sec <- proc.time()[[3]] - t0
  ks <- sort(ls(cnt))
  cs <- paste(ks, vapply(ks, function(k) get(k, envir = cnt), 0L), sep = "=",
              collapse = " ")
  if (inherits(r, "error")) {
    cat(sprintf("SEARCH %-44s %5.1fs ERROR %s | %s\n", label, sec,
                substr(conditionMessage(r), 1, 70), cs))
  } else {
    cat(sprintf("SEARCH %-44s %5.1fs conv %s obj %.8g | %s\n", label, sec,
                format(r$opt$convergence), r$opt$objective, cs))
  }
}

pbe <- function(seed, n = 120, shift = 0.8) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n),
                  g = factor(rep(seq_len(n / 12), each = 12)))
  d$y <- 1 + d$z * 0.3 + stats::rnorm(n / 12)[d$g] * 0.3 +
    stats::rnorm(n, sd = 0.3)
  d$yneg <- d$y - shift * d$z
  d
}
box_nlminb <- function(par, fn, gr, lower, upper, control) {
  stats::nlminb(par, fn, gr, lower = lower, upper = upper, control = control)
}

# open_end_rescue: a slope the data put below a zero- or infinite-density
# end, several priors and seeds
for (pr in c("gamma(0.5, 1)", "beta(2, 2)", "lognormal(0, 1)", "gamma(2, 2)")) {
  ub <- if (startsWith(pr, "beta")) 1 else NA
  for (s in 1:4) for (sh in c(0.8, 2)) {
    d <- pbe(s, shift = sh)
    try_fit(sprintf("open %s seed %d shift %g", pr, s, sh),
            frm(yneg ~ z, data = d,
                prior = set_prior(pr, class = "b", coef = "z", lb = 0,
                                  ub = ub)))
  }
}
# a poisson("identity") slope, the 0.82.0 failure
for (s in c(11, 1:5)) {
  set.seed(s)
  dp <- data.frame(x = stats::runif(80, 0.5, 2))
  dp$y <- stats::rpois(80, 1.5 * dp$x)
  dp$y2 <- stats::rpois(80, 0.6 * dp$x)
  try_fit(sprintf("open pois gamma(0.5,1) seed %d", s),
          frm(y ~ 0 + x, data = dp, family = stats::poisson("identity"),
              prior = set_prior("gamma(0.5, 1)", class = "b", coef = "x",
                                lb = 0)))
  try_fit(sprintf("open pois beta(0.5,2) seed %d", s),
          frm(y2 ~ 0 + x, data = dp, family = stats::poisson("identity"),
              prior = set_prior("beta(0.5, 2)", class = "b", coef = "x",
                                lb = 0, ub = 1)))
}

# nonfinite_not_converged: a caller's box optimizer that can stop on a
# zero-density end
for (pr in c("beta(2, 2)", "lognormal(0, 1)", "gamma(2, 2)")) {
  ub <- if (startsWith(pr, "beta")) 1 else NA
  for (s in 1:4) for (sh in c(0.8, 2)) {
    d <- pbe(s, shift = sh)
    try_fit(sprintf("nonfin user %s seed %d shift %g", pr, s, sh),
            frm(yneg ~ z, data = d,
                prior = set_prior(pr, class = "b", coef = "z", lb = 0,
                                  ub = ub),
                control = frmtmb_control(optimizer = box_nlminb)))
  }
}

# fit_recovery_starts / optimizer_from_best: the Gamma shape under
# profile = TRUE, and d-nl-pole-reslope's draws
for (shape in c(1e12, 1e14, 1e15, 1e16)) for (s in 1:2) {
  set.seed(9302 + s)
  n <- 200
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:20, length.out = n)))
  mu <- exp(0.5 + 0.3 * d$x + stats::rnorm(20, 0, 0.4)[d$g])
  d$y <- stats::rgamma(n, shape = shape, rate = shape / mu)
  try_fit(sprintf("recov gamma profile shape %g seed %d", shape, s),
          frm(y ~ x + (1 | g), family = Gamma(link = "log"), data = d,
              control = frmtmb_control(profile = TRUE)))
  try_fit(sprintf("recov gamma glm profile shape %g seed %d", shape, s),
          frm(y ~ x, family = Gamma(link = "log"), data = d,
              control = frmtmb_control(profile = TRUE)))
}
cs <- fc_load_cases("d-nl-pole-reslope")[[1]]
for (k in 0:19) {
  d <- fc_draw_data(cs, k)
  try_fit(sprintf("recov d-nl-pole-reslope draw %d", k), cs$fit(d))
}
cat("PO SEARCH DONE\n")
