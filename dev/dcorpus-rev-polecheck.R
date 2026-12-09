# Reviewer (d089 dcorpus): the beat run found d-nl-pole-reslope's centered
# tape at -6736.76 against the reference 9.81. The random effects enter
# the numerator linearly, so the marginal is exactly gaussian:
# y ~ N(a / (x + b), Z G Z' + s^2 I), Z_i = (1, t_i) / (x_i + b) in its
# group. Evaluates it at the reference and at the beaten point (mapped to
# the user's coordinates), beside both tapes.
#   Rscript dev/dcorpus-rev-polecheck.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_case("dev/fitcorpus/cases/d-nl-pole-reslope.R")
d <- cs$data(cs$seed)
f <- suppressWarnings(suppressMessages(cs$fit(d)))
cen <- fc_centered(f)
tab <- fc_read_tsv("dev/fitcorpus/data/refs/d-nl-pole-reslope.tsv")
pc_ref <- as.numeric(tab$p_ref_t[tab$outer])
pu_ref <- as.numeric(tab$p_ref[tab$outer])
pc_bad <- c(0.971000778062541, -2.00116661961918, -1.54065139688637,
            -1.19171435172723, -2.58493706009085, 0.539358549667623)
# the beaten point: read it from the beat table
bt <- fc_read_tsv("dev/dcorpus-rev-beat.tsv")
bp <- bt$best_par[bt$id == "d-nl-pole-reslope"]
pc_bad <- as.numeric(strsplit(bp, ",")[[1]])
pu_bad <- cen$to_u(pc_bad)
exact <- function(p, rho_of) {
  a0 <- p[1]; b <- p[2]; s <- exp(p[3]); sd0 <- exp(p[4]); sd1 <- exp(p[5])
  rho <- rho_of(p[6])
  G <- matrix(c(sd0^2, rho * sd0 * sd1, rho * sd0 * sd1, sd1^2), 2)
  den <- d$x + b
  mu <- a0 / den
  V <- diag(s^2, nrow(d))
  gi <- as.integer(d$g)
  for (gg in unique(gi)) {
    i <- which(gi == gg)
    Zg <- cbind(1, d$t[i]) / den[i]
    V[i, i] <- V[i, i] + Zg %*% G %*% t(Zg)
  }
  L <- tryCatch(chol(V), error = function(e) NULL)
  if (is.null(L)) return(NA_real_)
  z <- backsolve(L, d$y - mu, transpose = TRUE)
  as.numeric(sum(log(diag(L))) + 0.5 * sum(z^2) + nrow(d) / 2 * log(2 * pi))
}
th <- function(x) tanh(x)
sq <- function(x) x / sqrt(1 + x^2)
cat("beaten point (centered):", paste(signif(pc_bad, 6), collapse = " "), "\n")
cat("beaten point (user):    ", paste(signif(pu_bad, 6), collapse = " "), "\n")
cat("rows with |x + b| < 1e-3 at the beaten b:", sum(abs(d$x + pu_bad[2]) < 1e-3),
    " min |x + b|", min(abs(d$x + pu_bad[2])), "\n")
for (nm in c("ref", "beaten")) {
  pc <- if (nm == "ref") pc_ref else pc_bad
  pu <- if (nm == "ref") pu_ref else pu_bad
  cat(sprintf("%-6s centered tape %.6f | user tape %.6f | exact (tanh) %.6f | exact (x/sqrt(1+x^2)) %.6f\n",
              nm, as.numeric(cen$obj$fn(pc)), as.numeric(f$obj$fn(pu)),
              exact(pu, th), exact(pu, sq)))
}
cat("POLECHECK DONE\n")
