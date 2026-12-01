# Short review of aldglobal fix round 1, item 5: heavyE seed 3. The
# search reports a point 0.291 above the fit (p 0.506, g 0.276); the
# exact LP at that (p, g) is 0.387 BELOW the fit. Which is right? The
# lane's own inner search and LP at that (p, g), against quantreg's.
#   Rscript dev/reviews/aldglobal-short-heavy3.R
lib_arg <- "lane"
source("dev/reviews/aldglobal-review-common.R")
ns <- asNamespace("frmtmb")
src <- readLines("dev/reviews/aldglobal-review-scale.R")
i0 <- grep("^mk <- function", src); i1 <- grep("^res <- NULL", src) - 1
eval(parse(text = src[i0:i1]))
m <- mk("heavyE", 3)
f <- suppressWarnings(frm(m$fo, family = asym_laplace(), data = m$d))
s <- f$opt$ald_cert$search
str(s)
X <- cbind(1, m$d$x); y <- m$d$y; z <- m$d$z
zc <- z - mean(z)
n <- length(y); W <- n
cat(sprintf("z range %.2f to %.2f; g * range of z %.1f\n", min(z), max(z),
            s$g * diff(range(z))))
blk <- list(X = X, y = y, w = rep(1, n), rows = seq_len(n), n = n)
ss <- ns$ald_scale_search(blk, zc, s$p, s$g, c(1, 0.5), 2e-5 / 4)
cat(sprintf("lane inner search at p: logS %.8f at g %.6f proved %s evals %d\n",
            ss$logS, ss$g, ss$proved, ss$evals))
val <- function(logS, p) W * (log(p) + log1p(-p) - logS + log(W) - 1)
cat(sprintf("  its profile value %.8f\n", val(ss$logS, s$p)))
lw <- -ss$g * zc
om <- exp(lw - max(lw))
r <- y - drop(X %*% ss$b)
S_all <- sum(om * r * (s$p - (r < 0)))
cat(sprintf("  at the lane's b on every row: logS %.8f, value %.8f\n",
            log(S_all) + max(lw), val(log(S_all) + max(lw), s$p)))
lq <- ref_logT(X, y, lw, s$p)
cat(sprintf("  quantreg at that (p, g): logS %.8f, value %.8f\n", lq,
            val(lq, s$p)))
cat(sprintf("  rows with weight 0 in double precision: %d; smallest weight %.3e\n",
            sum(om == 0), min(om[om > 0])))
cat(sprintf("fit: logLik %.8f\n", as.numeric(logLik(f))))
for (b0 in list(c(1, 0.5), ss$b)) {
  v <- ns$ald_vertex_try(X, y, om, rep(s$p, n), b0)
  rr <- y - drop(X %*% v$b)
  cat(sprintf(paste0("ald_vertex_try: ties %s margin %.3e | S from v$r %.10g, ",
                     "S at v$b %.10g, max |v$r - (y - Xb)| %.3e, basis %s\n"),
              isTRUE(v$ties), v$margin, sum(om * v$r * (s$p - (v$r < 0))),
              sum(om * rr * (s$p - (rr < 0))), max(abs(v$r - rr)),
              paste(v$h, collapse = " ")))
  cat("   b:", format(v$b, digits = 10), "\n")
}
bq <- suppressWarnings(quantreg::rq.wfit(X, y, tau = s$p, weights = om,
                                         method = "br"))$coefficients
rq_r <- y - drop(X %*% bq)
cat(sprintf("quantreg S %.10g at b %s\n", sum(om * rq_r * (s$p - (rq_r < 0))),
            paste(format(bq, digits = 10), collapse = " ")))
cat("DONE\n")
