# Lane compois: the pieces of compois_cdf_log() at q = 5, mu 2, shape 30,
# where its log F came back exactly 0 (probe7).
#   Rscript dev/compois-probe8.R > dev/compois-out/probe8.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
ns <- asNamespace("frmtmb")
for (nm in c("discrete_sum_cdf_log", "ad_min", "ad_smooth01",
             "log1m_exp_ad", "cdf_edges", "cdf_rows")) {
  assign(nm, get(nm, ns))
}
q <- 5; mu <- 2; nu <- 30; K <- 100L
n <- 1
qc <- pmax(q, 0)
lp0 <- RTMB::dcompois(numeric(n), mu, nu, log = TRUE)
llam <- nu * log(mu)
lpmf <- function(j) lp0 + j * llam - nu * lgamma(j + 1)
lp <- discrete_sum_cdf_log(qc, lpmf, top = NULL)
up <- lpmf(qc + 1)
for (k in seq.int(2L, K)) up <- RTMB::logspace_add(up, lpmf(qc + k))
lr <- ad_min(llam - nu * log(qc + K + 1), -0.01)
lrem <- lpmf(qc + K) + lr - log1m_exp_ad(lr)
ldir <- RTMB::logspace_add(up, lrem)
w <- ad_smooth01((log(1e-3) - lp[["lS"]]) / 2)
lF <- w * log1m_exp_ad(ldir) + (1 - w) * lp[["lF"]]
tot <- RTMB::logspace_add(lp[["lF"]], ldir)
v <- ad_smooth01((log(1e-14) - (lrem - tot)) / 2)
cat(sprintf("lp$lF %.6e lp$lS %.6e up %.6f lrem %.6f ldir %.6f\n",
            lp$lF, lp$lS, up, lrem, ldir))
cat(sprintf("w %.6f lF_old %.6e tot %.6e v %.6f lF_self %.6e\n",
            w, lF, tot, v, lp$lF - tot))
cat(sprintf("log1m_exp_ad(ldir) %.6e\n", log1m_exp_ad(ldir)))
