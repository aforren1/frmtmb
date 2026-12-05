# Lane ordinal, fix round 1: dev/ordinal-r87-fx-cauchy.R with an exact
# reference in both tails, and a fourth form D (two atan, two log, no
# sign of x in a derivative).
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/dev/ordinal-r87-fx-cauchy.R"
s <- paste(readLines(f), collapse = "\n")
r <- function(s, a, b) {
  stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1,
            gregexpr(a, s, fixed = TRUE)[[1]][1] > 0)
  sub(a, b, s, fixed = TRUE)
}
s <- r(s, "    log(L) - log(U)
  })
PI <- Const(\"pi\", 256)
ref <- function(x) {
  X <- mpfr(x, 256)
  F <- 0.5 + atan(X) / PI
  log(F) - log(1 - F)
}
dref <- function(x) {
  # q'(x) = f / (F (1 - F)), f = 1 / (pi (1 + x^2))
  X <- mpfr(x, 256)
  F <- 0.5 + atan(X) / PI
  1 / (PI * (1 + X^2)) / (F * (1 - F))
}", "    log(L) - log(U)
  },
  # D: L = pi F and U = pi (1 - F) from t = atan(c), c = x clamped to
  # [-1, 1], and w = atan(1 / z), z = x held at +-1 inside [-1, 1]; the
  # constants cancel exactly where L or U is small. max(|x|, 1) is
  # |x| + relu(1 - |x|), exact for |x| >= 1, so c is exactly +-1 there.
  # s0 is sign(x) with 1 at 0, a constant on the tape.
  D = function(x) {
    sx <- sign(x)
    s0 <- sx + 1 - sx * sx
    a <- abs(x)
    M <- a + relu(1 - a)
    t <- atan(x / M)
    w <- atan(1 / (s0 * M))
    k <- s0 * (pi / 4)
    L <- ((pi / 2 + t) + k) - w
    U <- ((pi / 2 - t) - k) + w
    log(L) - log(U)
  })
PI <- Const(\"pi\", 256)
# pi F and pi (1 - F), each formed from its own tail at 256 bits: the
# small one is atan(1 / |x|), the large one pi less it
tails <- function(x) {
  X <- mpfr(x, 256)
  sm <- atan(1 / abs(X))
  sm[x == 0] <- PI / 2
  L <- ifelse(x < 0, 1, 0) * sm + ifelse(x < 0, 0, 1) * (PI - sm)
  L[x == 0] <- PI / 2
  list(L = L, U = PI - L, X = X)
}
ref <- function(x) {
  tl <- tails(x)
  U <- tl$U
  U[x > 0] <- atan(1 / tl$X[x > 0])
  log(tl$L) - log(U)
}
dref <- function(x) {
  # q'(x) = f / (F (1 - F)) = pi / ((1 + x^2) L U)
  tl <- tails(x)
  U <- tl$U
  U[x > 0] <- atan(1 / tl$X[x > 0])
  PI / ((1 + tl$X^2) * tl$L * U)
}")
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT13 DONE\n")
