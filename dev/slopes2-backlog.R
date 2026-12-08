# Lane slopes2: the backlog lines of the round (CLOSED lines under the
# items closed, and the lane's subsection of new items). Run once.
p <- "dev/test-backlog.md"
s <- readLines(p)
at <- function(pat) {
  i <- grep(pat, s, fixed = TRUE)
  stopifnot(length(i) == 1L)
  i
}
ins <- list(
  list(at("smaller probe measured first."),
       "  CLOSED in the round of 2026-12-05 (lane slopes2): the readers solve the centered precision sparse and the probe does not run; first read 44.6 s to 4.0 s at 6006 joint parameters."),
  list(at("  fix round 4)."),
       "  CLOSED in the round of 2026-12-05 (lane slopes2): read by sparse solves of `Qc`, `V = K Qc^-1 K'`; fitted() SEs above the limit 3.7e-2 to 3.3e-10, quiet."),
  list(at("  seed 506, 0.389 short) now warns \"stopped short\"."),
       "  CLOSED in the round of 2026-12-05 (lane slopes2): for the default, which engages on the bulk ratio too; 14 of 80 short (9 silent) to 0 of 80. `autoscale = FALSE` filed below."),
  list(at("`root` and form blocks on demand, or say so in `?vcov.frmtmb_fit`."),
       "  CLOSED in the round of 2026-12-05 (lane slopes2): the memo is gone where a whole factor exists; 186 MB to 50 MB after vcov() at 3508; the factor itself filed below.")
)
ord <- order(vapply(ins, `[[`, 0L, 1L), decreasing = TRUE)
for (k in ord) s <- append(s, ins[[k]][[2]], after = ins[[k]][[1]])
new <- c(
  "## Filed in the round of 2026-12-05",
  "",
  "### From lane slopes2",
  "",
  "- **MEDIUM. Under `autoscale = FALSE` a random slope far from 0 stops at",
  "  a lower maximum with no warning** (the `autoscale = FALSE` part of item",
  "  5785). On ten out-of-sample designs (seeds 1 to 10), F is short on 95",
  "  of 100, by up to 127 units; `grby3` (`gr(g, by = h)`, three levels) is",
  "  short on 10 of 10 with no warning and no message, by up to 62.9. A",
  "  polish of each short fit on the centered tape from its own point gains",
  "  nothing on 70 of the 95: they are other maxima (a slope sd or a",
  "  correlation at its limit), not stalls, so no check of the stop can",
  "  prove them short; only the centered fit does, which `autoscale = FALSE`",
  "  declines. `?frmtmb_control` now says so. Options: a second start from",
  "  the centered pre-fit where a slope's variance stops at its boundary,",
  "  or a message naming the default.",
  "- **MEDIUM. Route (b) does not take a pre-fit at a boundary, and the",
  "  convergence checks read the gradient in the user's coordinates** (items",
  "  5778 and 5732). On the proportional-slope design (`dev/slopes2-bnd2.R`",
  "  seeds 1, 3, 4, 5) the pre-fit stops at code 1 with its centered",
  "  correlation parameter at 507 to 1256 and one Hessian eigenvalue of",
  "  -4.7e-5 to -1.3e-3, so autoscale_fit_sound() refuses it. With that gate",
  "  opened in the session the fit is reported at the pre-fit's point,",
  "  within 3.9e-6 of the twin's log-likelihood (8.7e-5 to 9.1e-4 above it",
  "  before), and still warns \"false convergence\" and \"Large maximum",
  "  absolute gradient\": the gradient is taken to the user's coordinates",
  "  (fit_outer_gr()), where the correlation parameter runs off. A fix needs",
  "  a soundness test that holds a boundary direction and a convergence",
  "  verdict in the centered coordinates.",
  "- **LOW. A fit whose sdreport keeps a dense joint factor carries it in",
  "  every saveRDS() after its first joint read.** A whitened REML fit with",
  "  3508 joint parameters saves to 50 MB after vcov(), against 3.1 MB",
  "  fresh (`dev/slopes2-memo.R`): `joint_root` (sdr_unwhiten(), and",
  "  sdr_centered_joint() for a centered fit) is dense up to",
  "  joint_root_limit(), 98 MB in memory at that size.",
  "- **LOW (unmeasured). predict()'s draws of the group effects of a",
  "  centered fit read conditional blocks of the mapped joint precision in",
  "  the user's coordinates** (predict_b_drawer()), where a block of a",
  "  level near a year's intercept is near singular. Not measured.",
  "")
j <- at("## Filed at the 0.87.0 release (2026-12-05)")
s <- append(s, new, after = j - 1L)
writeLines(s, p)
cat("done\n")
