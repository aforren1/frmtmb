# The test-cert.R assertions of this lane on 20 ulp draws of their own
# fixtures: each response times 1 + 2e-15 k, k = 0..19. One line per
# draw, then ULPCOUNT (draws on which each group of assertions holds)
# and OLRECOUNT (draws with an olre verdict, and the levels, for each
# weighted and mo() case). Arm from OLRE_ARM.
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-hdr.R")
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-lib.R")
K <- as.integer(Sys.getenv("OLRE_K", "20"))
olre <- "gives every observation its own random effect"
nlev <- "has a single level"

# "a structure's verdict is given only where it confounds"
set.seed(11)
n0 <- 300
x0 <- rnorm(n0)
w0 <- runif(n0, 0.1, 4)
w0 <- 0.99 * w0 / mean(w0)
c0 <- data.frame(x = x0, w = w0, w_half = 0.5, obs = factor(seq_len(n0)),
                 g1 = factor("a"), f = factor(rep(c("a", "b"), length.out = n0)),
                 y = 1 + x0 + rnorm(n0, 0, 0.5) + rnorm(n0, 0, 0.6 / sqrt(w0)),
                 lsig = log(0.6))
# "an observation-level sd confounded through mo(), not a group"
set.seed(1)
n <- 400
d0 <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE),
                 obs = factor(seq_len(n)),
                 h = factor(sample(seq_len(30), n, TRUE)))
d0$y <- 1 + d0$x + rnorm(n, 0, 0.5) + rnorm(n, 0, c(0.3, 0.5, 0.6, 1.0)[d0$z])
d0$y2 <- 1 + d0$x + rnorm(n, 0, 0.5) +
  rnorm(n, 0, exp(log(c(0.3, 0.5, 0.6, 1.0))[d0$z] + 0.6 * d0$x))
u <- rnorm(30, 0, 0.4)
d0$y3 <- 1 + d0$x + rnorm(n, 0, 0.5) + rnorm(n, 0, 0.6 * exp(u[d0$h]))
d0$x2 <- rep(c(0, 1), length.out = n)
d0$w <- rep(c(0.5, 1.5), length.out = n)
d0$o <- 0.5 * log(d0$w)
d0$w2 <- rep(c(0.5, 1.2), length.out = n)
d0$o2 <- 0.5 * log(d0$w2)
d0$w3 <- 0.8
set.seed(7)
m <- 1000
m0 <- data.frame(x = rnorm(m), z = sample(1:4, m, TRUE), obs = factor(seq_len(m)))
m0$o <- c(0, 0.7, 0, 0.7)[m0$z]
m0$y <- 1 + m0$x + rnorm(m, 0, 0.5) + rnorm(m, 0, 0.5 * exp(m0$o))
# "a one-level term is lost where the formula adds another nlpar"
set.seed(4)
n2 <- 200
e0 <- data.frame(x = rnorm(n2), g1 = factor("a"),
                 f = factor(rep(c("p", "q"), length.out = n2)))
e0$y <- 1.7 + rnorm(n2, 0, 0.6)
e0$ye <- exp(0.5 + 0.1 * e0$x) + rnorm(n2, 0, 0.3)
e0$y_slope <- 1 + 0.7 * e0$x + rnorm(n2, 0, 0.6)

lev <- function(r) if (inherits(r$fit, "error")) "ERROR" else r$fit$cert$level
tally <- list()
note <- function(nm, r) {
  tally[[nm]] <<- rbind(tally[[nm]], data.frame(olre = olre_has(r, "olre"), level = lev(r)))
}
present <- function(nm, fo, d, level = "se") {
  r <- olre_run(frm(fo, data = d)); note(nm, r)
  olre_warned(r, olre) && olre_has(r, "olre") && identical(lev(r), level)
}
absent <- function(nm, fo, d, level = NULL) {
  r <- olre_run(frm(fo, data = d)); note(nm, r)
  !olre_warned(r, olre) && !olre_has(r, "olre") && (is.null(level) || identical(lev(r), level))
}
checks <- list(
  w_half = function(c, d, mm, e) absent("w_half", y | weights(w_half) ~ x + (1 | obs), c, "edge"),
  mo = function(c, d, mm, e) {
    r <- olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ mo(z)), data = d)); note("mo", r)
    olre_warned(r, olre) && identical(lev(r), "se") &&
      setequal(r$fit$cert$reasons$olre$pars,
               c("sd_obs__Intercept", "sigma_(Intercept)", "sigma_moz", "zeta1_1", "zeta1_2")) &&
      !"lost_se" %in% names(r$fit$cert$reasons)
  },
  mo_x = function(c, d, mm, e) absent("mo_x", bf(y2 ~ x + (1 | obs), sigma ~ mo(z) + x), d),
  resig_frame = function(c, d, mm, e) {
    r <- olre_run(frm(bf(y3 ~ x + (1 | obs), sigma ~ 1 + (1 | h)), data = d,
                      dry_run = "frame"))
    !olre_warned(r, olre) && is.null(attr(r$fit, "se_explained"))
  },
  x2 = function(c, d, mm, e) present("x2", bf(y ~ x + (1 | obs), sigma ~ x2), d),
  w_pair = function(c, d, mm, e) present("w_pair", bf(y | weights(w) ~ x + (1 | obs),
                                                         sigma ~ 1 + offset(o)), d),
  w_off = function(c, d, mm, e) absent("w_off", bf(y | weights(w2) ~ x + (1 | obs),
                                                     sigma ~ 1 + offset(o2)), d, "edge"),
  w_08 = function(c, d, mm, e) absent("w_08", bf(y | weights(w3) ~ x + (1 | obs)), d, "edge"),
  mo_off = function(c, d, mm, e) absent("mo_off", bf(y ~ x + (1 | obs), sigma ~ mo(z) + offset(o)), mm),
  nl_present = function(c, d, mm, e) {
    all(vapply(list(bf(y ~ a + b, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE),
                    bf(y ~ a + b, a ~ 0 + f, b ~ 0 + (1 | g1), nl = TRUE),
                    bf(ye ~ exp(a + b), a ~ 1 + x, b ~ 0 + (1 | g1), nl = TRUE)),
               function(fo) {
                 r <- olre_run(frm(fo, data = e))
                 olre_warned(r, nlev) && olre_warned(r, "nlpar 'a'") &&
                   identical(r$fit$cert$reasons$nlev_1$pars, "sd_g1__b_Intercept")
               }, NA))
  },
  nl_absent = function(c, d, mm, e) {
    all(vapply(list(bf(y_slope ~ a + b * x, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE),
                    bf(y ~ a + b, a ~ 0 + x, b ~ 0 + (1 | g1), nl = TRUE)),
               function(fo) {
                 r <- olre_run(frm(fo, data = e))
                 !olre_warned(r, nlev) && !olre_has(r, "nlev_1")
               }, NA))
  })
sel <- Sys.getenv("OLRE_ULP_ONLY", "")
if (nzchar(sel)) checks <- checks[strsplit(sel, ",")[[1]]]
ycols <- c("y", "y2", "y3", "ye", "y_slope")
pert <- function(x, k) {
  for (v in intersect(ycols, names(x))) x[[v]] <- x[[v]] * (1 + 2e-15 * k)
  x
}
tot <- setNames(integer(length(checks)), names(checks))
for (k in seq_len(K) - 1L) {
  args <- list(pert(c0, k), pert(d0, k), pert(m0, k), pert(e0, k))
  ok <- vapply(names(checks), function(nm) isTRUE(do.call(checks[[nm]], args)), NA)
  tot <- tot + ok
  cat(sprintf("k=%d %s\n", k, paste(names(ok), ok, sep = "=", collapse = " ")))
}
cat(sprintf("ULPCOUNT arm=%s %s (of %d)\n", olre_arm,
            paste(names(tot), tot, sep = "=", collapse = " "), K))
for (nm in names(tally)) {
  t <- tally[[nm]]
  cat(sprintf("OLRECOUNT arm=%s %s: olre in %d of %d; levels %s\n", olre_arm, nm,
              sum(t$olre), nrow(t),
              paste(names(table(t$level)), table(t$level), sep = ":", collapse = " ")))
}
