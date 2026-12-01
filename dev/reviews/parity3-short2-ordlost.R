# Second short check of lane parity3 (fix round 2), item 3: on ordinal
# fits WITH modes that lost a standard error, are the threshold and cs()
# columns of coef() that read the lost parameter still NaN? For each
# column: NaN count in coef(), and fixef()'s Est.Error of the
# coefficient it starts from. Separation pushes a coefficient off: the
# top category only above a cut of x (cumulative), and one category step
# only above a cut (acat with cs(x)). Seeds 21 to 26.
#   Rscript dev/reviews/parity3-short2-ordlost.R > \
#     dev/reviews/parity3-short2-ordlost.txt 2>&1
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cap <- function(e) {
  ws <- character()
  v <- withCallingHandlers(tryCatch(e, error = function(c) c),
    warning = function(w) {
      ws <<- c(ws, class(w)[1])
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, ws = unique(ws))
}
show <- function(label, fit) {
  if (inherits(fit, "error")) {
    cat(label, "FIT ERROR", conditionMessage(fit), "\n")
    return(invisible())
  }
  sdr <- get("sdr_of", ns)(fit)
  route <- get("re_cov_ctx", ns)(fit)$route
  cf <- cap(coef(fit))
  fx <- fixef(fit)
  a <- cf$v$g
  cat(sprintf("%s  route %s  se_lost: %s\n", label, route,
              paste(names(sdr$se_lost), collapse = ",")))
  for (k in dimnames(a)[[3]]) {
    se <- a[, "Est.Error", k]
    cat(sprintf("   %-13s coef NaN %2d/%d NA %2d  fixef SE %s\n", k,
                sum(is.nan(se)), length(se), sum(is.na(se) & !is.nan(se)),
                if (k %in% rownames(fx)) format(fx[k, "Est.Error"],
                                                digits = 4) else "-"))
  }
  cat("   coef warnings:", cf$ws, "\n")
}
for (seed in 21:23) {
  set.seed(seed)
  n <- 200
  g <- factor(rep(1:20, each = 10))
  x <- rnorm(n)
  lat <- 0.8 * x + rnorm(20, 0, 0.6)[g] + rlogis(n)
  o <- cut(lat, c(-Inf, -1, 0.5, Inf), labels = FALSE)
  o[x > 1.2] <- 4L                      # top category only above the cut
  o[x <= 1.2 & o == 4L] <- 3L
  d <- data.frame(g, x, ord = factor(o, ordered = TRUE))
  show(sprintf("cumulative, seed %d", seed),
       cap(frm(bf(ord ~ x + (1 | g)), family = cumulative(), data = d))$v)
  show(sprintf("acat cs(x), seed %d", seed),
       cap(frm(bf(ord ~ cs(x) + (1 | g)), family = acat(), data = d))$v)
}
cat("done\n")
