# Add the lane's CLOSED lines under their items and its filed items in
# the round's section of dev/test-backlog.md. Items are found by the
# text of their first line (their line numbers at 259949fc are checked).
f <- "dev/test-backlog.md"
raw <- readBin(f, "raw", file.size(f))
crlf <- any(raw == as.raw(13))
x <- sub("\r$", "", readLines(f, warn = FALSE))
tag <- "  CLOSED in the round of 2026-12-05 (lane parity4): "
closes <- list(
  list(at = 5200, key = "`xbeta()` and `zero_one_inflated_beta()` still have no CDF",
       txt = paste0("both have a cdf_log slot (brms's pxbeta(), pzero_one_inflated_beta()); ",
                    "an xbeta() mixture component takes cens(); cens()/trunc() on the families ",
                    "alone stay refused, as brms 2.24.0 refuses them.")),
  list(at = 5264, key = "brms 2.24.0 fixed brms#1828",
       txt = paste0("brms 2.24.0's program for mo(x) * f (three levels) is frmtmb's model ",
                    "(Csp_1 = fb, Csp_2 = fc); doc and test-mo-factor-re.R now compare with it.")),
  list(at = 7701, key = "`conditional_effects()` leaves a factor-smooth's own grouping",
       txt = paste0("user decision 2026-12-05, match brms: the default displays are x, g, x:g, ",
                    "and each level reads its own curve, as brms 2.24.0's do.")),
  list(at = 5177, key = "`conditional_effects(conditions = NULL)` is refused",
       txt = paste0("conditions = NULL and int_conditions = NULL are the defaults, on the fit and ",
                    "on draws.")),
  list(at = 5057, key = "Character `newdata` for the grouping factor of an `re` or `fs`",
       txt = "a character grouping column becomes a factor with the fitted levels first."),
  list(at = 7404, key = "summary() of a mixture gives its weights no standard error",
       txt = paste0("the weights' rows carry the delta-method SE and the logit-scale interval, ",
                    "fitted(dpar = \"theta1\")'s to 1e-6.")),
  list(at = 7684, key = "`update(fit, bf(y ~ x2))` with a complete `bf()` replaces",
       txt = paste0("already pooled on rellib-r27: update(fit, bf(y ~ x2)) keeps sigma_zz ",
                    "(dev/parity4-upd2.R); the triage read coef()'s list names mu, sigma.")),
  list(at = 7687, key = "`bf(y ~ x, sigma ~ z, sigma ~ w)` and `bf(f, sigma ~ w)` on an",
       txt = paste0("a repeated parameter replaces the earlier one with brms 2.24.0's message ",
                    "(\"Replacing initial definitions of parameters\").")),
  list(at = 5153, key = "`gp(x, by = g, scale = FALSE)` stops with \"incorrect number of",
       txt = paste0("gp_corr() keeps a one-position block's 1 x 1 shape; the fit now runs and ",
                    "stops at false convergence (filed in this round).")),
  list(at = 9136, key = "- nlfix: `simulate()` on `beta_binomial()` stops",
       txt = paste0("the Beta() and inflated Beta part only: their beta part is log_dbeta_ad(); ",
                    "dirichlet() is filed again in this round."))
)
starts <- vapply(closes, function(cl) {
  i <- which(startsWith(x, "- ") & grepl(cl$key, x, fixed = TRUE))
  if (length(i) > 1L) i <- i[i == cl$at]
  if (length(i) != 1L) stop("item not found once: ", cl$key, " (", length(i), ")")
  if (i != cl$at) message("item '", cl$key, "' at ", i, ", not ", cl$at)
  i
}, 0)
ends <- vapply(starts, function(s) {
  nx <- which(seq_along(x) > s & grepl("^(- |#)", x))[1L]
  e <- nx - 1L
  while (!nzchar(x[e])) e <- e - 1L
  e
}, 0)
filed <- c(
  "## Filed in the round of 2026-12-05",
  "",
  "### From lane parity4",
  "",
  paste0("- MEDIUM. **The beta families' densities lost digits with `phi` on the tape.** ",
         "`Beta()`, `zero_inflated_beta()`, `zero_one_inflated_beta()` and `ordbeta()` read ",
         "`RTMB::dbeta()`, TMB's written-out lgamma() form: 1e-11 at phi 1e4 and 3.4e-8 at 1e8 ",
         "against 256 bits (dev/parity4-betadigits.R). 0.87.1 follow-up."),
  paste0(tag, "all five beta families read log_dbeta_ad(), the deviance form with R's bd0() ",
         "series, at most 1.8e-14 from phi 1e-8 to 1e8; the cost needs the user (findings)."),
  paste0("- LOW. **frmtmb.sample `rhat()` and `neff_ratio()` ignored an argument they do not ",
         "have** (`variable = \"x\"`), where brms errors. 0.87.1 follow-up."),
  paste0(tag, "both call frm_check_dots(..., .allow = \"inc_warmup\")."),
  paste0("- LOW. **frmtmb.sample `test-pp-output.R` fitted `xbeta()` to a Beta(2, 3) with 0s ",
         "and 1s put in**, not xbeta data. 0.87.1 follow-up."),
  paste0(tag, "the fixture is drawn from xbeta (phi 6, kappa 0.15) and fits with no warning ",
         "allowance; 21 ulp perturbations of y: 0 warnings, logLik range 2.5e-13."),
  paste0("- MEDIUM. **`dirichlet()` loses digits with `phi`, on the tape and off it.** Its ",
         "written-out lgamma() form (K = 3, p = 0.2, 0.3, 0.5) is 2.2e-12 off at phi 1e4, ",
         "4.7e-10 at 1e6 and 1.7e-8 at 1e8 against 256 bits (dev/parity4-dirdigits.R). The ",
         "deviance form with a term phi (sum(y) - 1) for rows that sum to 1 within 1.5e-8 ",
         "would hold it, at the cost the beta families now pay. Not done in the round of ",
         "2026-12-05 pending the user's decision on that cost."),
  paste0("- LOW. **`lbeta_ad()` returns NaN where one shape is below 1e-308 of the other.** ",
         "The ordering its weight sets to 0 reads lgamma_shift_diff(a, b) with b / a ",
         "overflowing, and 0 * Inf is NaN: lbeta_ad(2^-1074, 1) is NaN ",
         "(dev/parity4-nanprobe.R on rellib-r27). xbeta()'s ends read it through ",
         "ibeta_shape(), and the quantile families read it; not measured on a fit. Holding each ",
         "ordering's base at 0.8 times the other shape keeps it bit for bit where its weight ",
         "is above 0."),
  paste0("- LOW. **`gp(x, by = g, scale = FALSE)` with a one-value level stops at false ",
         "convergence.** On the backlog's reproducer (seed 1) the fit now runs, and ends at ",
         "nlminb's code 8 with a gradient of 10.7 at theta_2 and logLik 11.6243 ",
         "(dev/parity4-gpby.R); the one-position level's length scale reads no data. ",
         "brms samples it from its prior. Owner: gp."),
  ""
)
ins_at <- which(x == "## Filed at the 0.87.0 release (2026-12-05)")
stopifnot(length(ins_at) == 1L)
ord <- order(ends, decreasing = TRUE)
for (k in ord) {
  e <- ends[k]
  x <- append(x, paste0(tag, closes[[k]]$txt), after = e)
}
ins_at <- which(x == "## Filed at the 0.87.0 release (2026-12-05)")
x <- append(x, filed, after = ins_at - 1L)
con <- file(f, "wb")
writeLines(x, con, sep = if (crlf) "\r\n" else "\n")
close(con)
cat("closed", length(closes), "items; filed section at", ins_at, "; crlf", crlf, "\n")
