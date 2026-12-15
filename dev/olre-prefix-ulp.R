# M2 and M3 "before" on the lane's own build: olre_confounded() with the
# two review fixes taken out (the mo() rule back to s constant inside
# each cell only, and no weights-sum rule), then the 20 ulp draws of the
# weighted and mo() fixtures. Arm "after" library; the swapped function
# is the only change.
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-hdr.R")
ns <- asNamespace("frmtmb")
f <- ns$olre_confounded
b <- as.list(body(f))
is_stmt <- function(e, txt) identical(paste(deparse(e), collapse = " "), txt)
i_mo <- which(vapply(b, is_stmt, NA, txt = "if (length(mo)) cell[live] <- 1L"))
i_tail <- which(vapply(b, is_stmt, NA, txt = "if (!all(rng <= 1e-12)) return(FALSE)"))
stopifnot(length(i_mo) == 1L, length(i_tail) == 1L, i_tail == length(b) - 3L)
b <- c(b[seq_len(i_mo - 1L)], b[(i_mo + 1L):(i_tail - 1L)], list(quote(all(rng <= 1e-12))))
body(f) <- as.call(b)
cat("pre-review olre_confounded tail:\n")
print(tail(as.list(body(f)), 3))
assignInNamespace("olre_confounded", f, "frmtmb")
cat("ARM-NOTE: after library with the pre-review olre_confounded\n")
Sys.setenv(OLRE_ULP_ONLY = "w_half,mo,w_pair,w_off,w_08,mo_off")
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-ulp-tests.R")
