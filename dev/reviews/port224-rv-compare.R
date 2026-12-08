# Compare lane and base dumps: whole-number bounds and continuous families
# must agree bitwise; report where fractional bounds moved.
d <- "C:/Users/adf44/source/r/frmtmb-wt-port224/dev/reviews/port224-rv-out"
rd <- function(f) read.delim(file.path(d, f), colClasses = "character")
a <- rd("trunc-lane.tsv"); b <- rd("trunc-base.tsv")
stopifnot(identical(a[1:4], b[1:4]))
lbn <- suppressWarnings(as.numeric(a$lb)); ubn <- suppressWarnings(as.numeric(a$ub))
whole <- (is.na(lbn) | lbn == round(lbn)) & (is.na(ubn) | ubn == round(ubn))
cat("whole-number rows:", sum(whole), " bitwise equal:", sum(a$frmtmb[whole] == b$frmtmb[whole]), "\n")
print(cbind(a[whole & a$frmtmb != b$frmtmb, 1:5], base = b$frmtmb[whole & a$frmtmb != b$frmtmb]))
cat("fractional rows:", sum(!whole), " changed:", sum(a$frmtmb[!whole] != b$frmtmb[!whole]), "\n")
# base at lb = 1.999999 poisson: the +689 case
print(b[b$family == "poisson" & b$lb %in% c("1.999999") , ])
ca <- rd("cont-lane.tsv"); cb <- rd("cont-base.tsv")
cat("continuous rows:", nrow(ca), " bitwise equal:", sum(ca$v == cb$v), "\n")
print(cbind(ca, base = cb$v)[ca$v != cb$v, ])
