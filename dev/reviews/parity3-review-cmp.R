# Review of lane parity3: brms 2.23.0 against frmtmb (lane build) on the
# ten review models: the order of the groups in the list, dims, dimnames
# (levels, statistics, coefficients, in order), and the values (frmtmb's
# conditional mode and Wald SD against brms's posterior mean and SD).
# Reads dev/reviews/parity3-review-brms.rds and parity3-review-frm.rds.
#   Rscript dev/reviews/parity3-review-cmp.R > \
#     dev/reviews/parity3-review-cmp.txt 2>&1
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev/reviews"
br <- readRDS(file.path(here, "parity3-review-brms.rds"))
fr <- readRDS(file.path(here, "parity3-review-frm.rds"))
for (nm in names(fr)) {
  cat("\n####", nm, "\n")
  b <- br[[nm]]
  f <- fr[[nm]]
  if (is.null(b) || !is.null(b$err)) {
    cat("  brms:", if (is.null(b)) "not run" else b$err, "\n")
    next
  }
  for (w in c("ranef", "coef")) {
    bx <- b[[w]]
    fx <- f[[w]]
    if (inherits(bx, "error") || inherits(fx, "error")) {
      cat(" ", w, "brms:", if (inherits(bx, "error"))
        conditionMessage(bx) else "ok", " frmtmb:",
        if (inherits(fx, "error")) conditionMessage(fx) else "ok", "\n")
      next
    }
    fx <- unclass(fx)
    same_names <- identical(names(bx), names(fx))
    cat(sprintf("  %-5s groups brms [%s] frmtmb [%s] %s\n", w,
                paste(names(bx), collapse = ", "),
                paste(names(fx), collapse = ", "),
                if (same_names) "SAME" else "DIFFER"))
    for (g in intersect(names(bx), names(fx))) {
      A <- bx[[g]]
      B <- fx[[g]]
      attributes(B)[setdiff(names(attributes(B)), c("dim", "dimnames"))] <-
        NULL
      dn_same <- identical(dimnames(A), dimnames(B))
      cat(sprintf("    $%-7s dim brms %s frmtmb %s  dimnames %s\n", g,
                  paste(dim(A), collapse = "x"), paste(dim(B), collapse = "x"),
                  if (dn_same) "IDENTICAL" else "DIFFER"))
      if (!dn_same) {
        for (k in 1:3) {
          if (!identical(dimnames(A)[[k]], dimnames(B)[[k]])) {
            cat("      [[", k, "]] brms:  ", paste(dimnames(A)[[k]],
                                                  collapse = " "), "\n",
                "      [[", k, "]] frmtmb:", paste(dimnames(B)[[k]],
                                                  collapse = " "), "\n")
          }
        }
      }
      # values, matched by name
      lv <- intersect(dimnames(A)[[1]], dimnames(B)[[1]])
      cf <- intersect(dimnames(A)[[3]], dimnames(B)[[3]])
      if (length(lv) && length(cf)) {
        ea <- A[lv, "Estimate", cf]
        eb <- B[lv, "Estimate", cf]
        sa <- A[lv, "Est.Error", cf]
        sb <- B[lv, "Est.Error", cf]
        cat(sprintf(paste0("      Estimate: max |frmtmb - brms| / brms SD",
                           " %.2f;  cor %.3f;  Est.Error frmtmb/brms",
                           " median %.2f (range %.2f to %.2f)\n"),
                    max(abs(eb - ea) / sa), cor(as.vector(ea),
                                                as.vector(eb)),
                    median(sb / sa), min(sb / sa), max(sb / sa)))
      }
    }
  }
}
cat("\ndone\n")
