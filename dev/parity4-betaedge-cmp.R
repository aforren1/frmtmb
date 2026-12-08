# Compare dev/parity4-betaedge.R's two runs case by case.
b <- readRDS("dev/parity4-out/betaedge-base.rds")
n <- readRDS("dev/parity4-out/betaedge-new.rds")
stopifnot(identical(b[, 1:5], n[, 1:5]))
options(width = 220)
cls <- function(v) ifelse(is.nan(v), "NaN", ifelse(is.na(v), "NA",
                   ifelse(is.infinite(v), ifelse(v > 0, "+Inf", "-Inf"), "fin")))
for (col in c("tape", "dbl_eta", "dbl_mu")) {
  e <- paste0("err_", sub("dbl_", "dbl_", col))
  e <- switch(col, tape = "err_tape", dbl_eta = "err_dbl_eta", dbl_mu = "err_dbl_mu")
  kb <- cls(b[[col]]); kn <- cls(n[[col]])
  cat("\n==", col, ": class changes (base -> new)\n")
  print(table(paste(kb, "->", kn)))
  ch <- kb != kn
  if (any(ch)) print(cbind(b[ch, 1:5], base = b[[col]][ch], new = n[[col]][ch]),
                     row.names = FALSE)
  both <- kb == "fin" & kn == "fin" & is.finite(b$ref)
  worse <- both & n[[e]] > 2 * b[[e]] & n[[e]] > 1e-14
  cat("finite both:", sum(both), " new worse (>2x and >1e-14):", sum(worse),
      " new better (<x/2, base >1e-14):",
      sum(both & n[[e]] < b[[e]] / 2 & b[[e]] > 1e-14),
      " max err base", signif(max(b[[e]][both]), 2), "new",
      signif(max(n[[e]][both]), 2), "\n")
  if (any(worse)) print(cbind(b[worse, 1:5], base = b[[e]][worse],
                              new = n[[e]][worse]), row.names = FALSE)
}
cat("\ngradient finite: base", sum(b$grad_finite %in% TRUE), "new",
    sum(n$grad_finite %in% TRUE), "of", nrow(b), "\n")
gl <- (b$grad_finite %in% TRUE) & !(n$grad_finite %in% TRUE)
cat("finite on base, not on new:", sum(gl), "\n")
if (any(gl)) print(b[gl, 1:5], row.names = FALSE)
gw <- !(b$grad_finite %in% TRUE) & (n$grad_finite %in% TRUE)
cat("finite on new, not on base:", sum(gw), "\n")
cat("DONE\n")
