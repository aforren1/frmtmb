# Lane slopes2: dev/slopes2-grid12.R, lib against base, at full precision.
a <- commandArgs(TRUE)
b <- utils::read.delim(a[1]); l <- utils::read.delim(a[2])
best <- pmax(b$ll_ref, b$ll_F, b$ll_T, b$ll_D, l$ll_ref, l$ll_F, l$ll_T, l$ll_D)
cat("cases", nrow(b), "; D below best by more than 1e-6: base", sum(best - b$ll_D > 1e-6),
    "lib", sum(best - l$ll_D > 1e-6), "; lib D - base D in [", format(min(l$ll_D - b$ll_D)),
    ",", format(max(l$ll_D - b$ll_D)), "] ; warnings D base", sum(b$w_D), "lib", sum(l$w_D),
    "; engaged base", sum(b$as_D), "lib", sum(l$as_D), "\n")
