# Lane ordinal, fix round 1: form D's taped derivative at large x,
# piece by piece.
.libPaths(c("C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
relu <- function(d) 0.5 * (d + abs(d))
pieces <- list(
  M = function(x) { a <- abs(x); a + relu(1 - a) },
  w = function(x) {
    sx <- sign(x); s0 <- sx + 1 - sx * sx
    a <- abs(x); M <- a + relu(1 - a)
    atan(1 / (s0 * M))
  },
  w_plain = function(x) atan(1 / x),
  U = function(x) {
    sx <- sign(x); s0 <- sx + 1 - sx * sx
    a <- abs(x); M <- a + relu(1 - a)
    t <- atan(x / M); w <- atan(1 / (s0 * M)); k <- s0 * (pi / 4)
    ((pi / 2 - t) - k) + w
  })
for (x in c(2, 1e5, 1e10, 1e20)) {
  for (nm in names(pieces)) {
    tp <- MakeTape(pieces[[nm]], x)
    cat(sprintf("x=%-6g %-8s value %.17g deriv %.17g\n", x, nm, tp(x),
                as.numeric(tp$jacobian(x))))
  }
}
