# Lane quadanchor, fix round 3: candidate forms of pnorm_log_tape(),
# sourced by dev/quadanchor-dens.R (cost) and dev/quadanchor-pnorm4.R
# (accuracy) into their `forms` list.
#
# slim: the upper side adds log1p(h) in place of 40 h / (1 + h) (one
#   node: 0 with a finite derivative at h = 0, and at least 43 where
#   w - h cancels, from w about 4.5e18); the lower side reads
#   r = 1 / min(w, -cap) once, -log(w / -cap) as log(-cap * r) and
#   1 / w^2 as r * r.
# slimnofix: slim without the 1 / w^2 term, to price it.
forms$slim <- function(w, cap = 1000) {
  t <- w + cap
  d <- 0.5 * (t - abs(t))
  s <- w - cap
  h <- 0.5 * (s + abs(s))
  e <- w - d - h + log1p(h)
  r <- 1 / (d - cap)
  ic <- 1 / cap
  RTMB::pnorm(e, log.p = TRUE) - 0.5 * (d * (d - 2 * cap)) +
    log(-cap * r) + (ic * ic - r * r)
}
forms$slimnofix <- function(w, cap = 1000) {
  t <- w + cap
  d <- 0.5 * (t - abs(t))
  s <- w - cap
  h <- 0.5 * (s + abs(s))
  e <- w - d - h + log1p(h)
  RTMB::pnorm(e, log.p = TRUE) - 0.5 * (d * (d - 2 * cap)) -
    log1p(-d / cap)
}
# lower: the lower clamp alone, with its 1 / w^2 term (the upper side
#   read by RTMB's pnorm at w itself), to price the upper clamp.
forms$lower <- function(w, cap = 1000) {
  t <- w + cap
  d <- 0.5 * (t - abs(t))
  e <- w - d
  q <- d * (d - 2 * cap)
  RTMB::pnorm(e, log.p = TRUE) - 0.5 * q - log1p(-d / cap) +
    (1 / cap^2 - 1 / (d - cap)^2)
}
# lean: slim's two clamps; the lower tail in m = min(w, -cap) as
#   (cap^2 - m^2) / 2 - log((m + 1 / m) / (-cap - 1 / cap)), which folds
#   -log(-m) - 1 / m^2 into one log to O(1 / m^4) (the series' next
#   term is 2.5 / m^4): exactly 0 at m = -cap, where m + 1 / m rounds as
#   the constant does.
forms$lean <- function(w, cap = 1000) {
  t <- w + cap
  d <- 0.5 * (t - abs(t))
  s <- w - cap
  h <- 0.5 * (s + abs(s))
  e <- w - d - h + log1p(h)
  m <- d - cap
  k <- -cap - 1 / cap
  RTMB::pnorm(e, log.p = TRUE) +
    (0.5 * (cap * cap - m * m) - log((m + 1 / m) / k))
}
# leanlow: lean without the upper clamp.
forms$leanlow <- function(w, cap = 1000) {
  t <- w + cap
  d <- 0.5 * (t - abs(t))
  e <- w - d
  m <- d - cap
  k <- -cap - 1 / cap
  RTMB::pnorm(e, log.p = TRUE) +
    (0.5 * (cap * cap - m * m) - log((m + 1 / m) / k))
}
# asisold: fix round 2's form, for comparisons after the change.
forms$asisold <- function(w, cap = 1000) {
  t <- w + cap
  d <- 0.5 * (t - abs(t))
  s <- w - cap
  h <- 0.5 * (s + abs(s))
  e <- w - d - h + 40 * h / (1 + h)
  q <- d * (d - 2 * cap)
  RTMB::pnorm(e, log.p = TRUE) - 0.5 * q - log1p(-d / cap) +
    (1 / cap^2 - 1 / (d - cap)^2)
}
