# Boundary cases of the four beta families' log densities, on doubles
# and on the tape, with a 256-bit reference for the beta part where it
# is finite. Run once per library and compare:
#   Rscript dev/parity4-betaedge.R base|<lib>
args <- commandArgs(TRUE)
lib <- if (length(args) && args[1] != "base") args[1] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(Rmpfr); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
prec <- 256
ref_beta <- function(y, eta, phi) {
  # the beta part at a logit eta, every input exact
  E <- mpfr(eta, prec); PHI <- mpfr(phi, prec); Y <- mpfr(y, prec)
  P <- 1 / (1 + exp(-E)); Q <- 1 / (1 + exp(E))
  A <- P * PHI; B <- Q * PHI
  as.numeric(lgamma(A + B) - lgamma(A) - lgamma(B) + (A - 1) * log(Y) +
               (B - 1) * log1p(-Y))
}
fams <- list(beta = Beta(), zib = zero_inflated_beta(),
             zoib = zero_one_inflated_beta(), ordbeta = ordbeta())
extra <- list(beta = list(), zib = list(zi = 0.2), zoib = list(zoi = 0.2, coi = 0.5),
              ordbeta = list(xi = -1, kappa = 2))
# the gate parts, exact enough in doubles for these values
gate <- function(nm, eta) {
  switch(nm, beta = 0, zib = log1p(-0.2), zoib = log1p(-0.2),
         ordbeta = {
           m <- eta
           a <- -1 - m; b <- a + 2
           stats::plogis(b, log.p = TRUE) + stats::plogis(a, lower.tail = FALSE,
                                                          log.p = TRUE) +
             log(-expm1(-2))
         })
}
cases <- expand.grid(y = c(1e-320, 1e-20, 0.3, 1 - 2^-53),
                     eta = c(-800, -740, -720, -700, -40, 0, 40, 700, 720,
                             740, 800),
                     phi = c(1e-8, 1, 1e4, 1e8), stringsAsFactors = FALSE)
out <- list()
for (nm in names(fams)) {
  fam <- fams[[nm]]
  for (i in seq_len(nrow(cases))) {
    y <- cases$y[i]; eta <- cases$eta[i]; phi <- cases$phi[i]
    mu <- stats::plogis(eta)
    dp <- c(list(mu = mu, phi = phi), extra[[nm]])
    dbl_nomu <- tryCatch(fam$lpdf(y, dp, list()), error = function(e) NA_real_)
    dbl_eta <- tryCatch(fam$lpdf(y, c(dp, list(.eta_mu = eta)), list()),
                        error = function(e) NA_real_)
    tp <- tryCatch({
      F <- RTMB::MakeTape(function(th) {
        d <- dp
        d$mu <- 1 / (1 + exp(-th[1]))
        d$.eta_mu <- th[1]
        d$phi <- exp(th[2])
        sum(fam$lpdf(y, d, list()))
      }, c(eta, log(phi)))
      g <- F$jacfun()(c(eta, log(phi)))
      c(F(c(eta, log(phi))), all(is.finite(g)))
    }, error = function(e) c(NA_real_, NA_real_))
    ref <- ref_beta(y, eta, phi) + gate(nm, eta)
    out[[length(out) + 1L]] <- data.frame(
      fam = nm, y = y, eta = eta, phi = phi, ref = ref, dbl_mu = dbl_nomu,
      dbl_eta = dbl_eta, tape = tp[1], grad_finite = as.logical(tp[2]))
  }
}
res <- do.call(rbind, out)
res$err_tape <- abs(res$tape - res$ref) / pmax(1, abs(res$ref))
res$err_dbl_eta <- abs(res$dbl_eta - res$ref) / pmax(1, abs(res$ref))
res$err_dbl_mu <- abs(res$dbl_mu - res$ref) / pmax(1, abs(res$ref))
saveRDS(res, sub("\\.R$", paste0("-", if (is.null(lib)) "base" else "new",
                                  ".rds"), "dev/parity4-out/betaedge.R"))
options(width = 200)
print(format(res, digits = 3), row.names = FALSE)
cat("not finite tape:", sum(!is.finite(res$tape)), " grad not finite:",
    sum(!res$grad_finite %in% TRUE), "\n")
cat("DONE\n")
