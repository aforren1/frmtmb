# Lane seremeas: the year design of the guards review (cumulative REML,
# K = 4, x..x^6, (1 + v | g), v = 2000 + 3 z, seed 1, draw k): the
# centered record fit_outer_hessian() kept, and what se_axis_coords() and
# the gate see in it.
#   Rscript dev/seremeas-dbg-yr.R <k>
k <- as.integer(commandArgs(trailingOnly = TRUE)[1])
.libPaths(c("C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
set.seed(1)
n <- 300L; ng <- 30L
d <- data.frame(x = stats::runif(n, 1, 2), g = factor(rep(seq_len(ng), length.out = n)))
z <- stats::rnorm(n)
u <- stats::rnorm(ng, 0, 0.5)[d$g]
s <- stats::rnorm(ng, 0, 0.4)[d$g]
d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u + s * z) + stats::rlogis(n),
                   c(-Inf, -0.5, 0.3, 1.1, Inf), labels = c("a", "b", "c", "d")),
               ordered = TRUE)
d$v <- 2000 + 3 * z
d$x <- d$x * (1 + 2e-15 * k)
for (j in 1:6) d[[paste0("x", j)]] <- d$x^j
fo <- stats::as.formula(paste("yc ~", paste(paste0("x", 1:6), collapse = " + "), "+ (1 + v | g)"))
fit <- suppressWarnings(suppressMessages(frm(fo, data = d, family = cumulative(), REML = TRUE)))
h <- fit$obj$env$.frmtmb_outer_h$h
cat("names", names(h), "\ncentered", format(h$centered), " J null", is.null(h$J), "\n")
cat("prefit_point", !is.null(fit$opt$prefit_point), "\n")
ct <- frmtmb:::centered_tape(fit)
cat("ct null", is.null(ct), " prior len", length(ct$prior), "\n")
cat("Hq diag", format(diag(h$Hq), digits = 4), "\nEq rowmax", format(apply(abs(h$Eq), 1, max), digits = 3), "\n")
cat("H diag", format(diag(h$H), digits = 4), "\n")
cat("hessian_fixed identical H", identical(fit$cache$hessian_fixed$H, h$H), "\n")
cr <- frmtmb:::se_axis_coords(fit, fit$cache$hessian_fixed$H)
cat("coords null", is.null(cr), "\n")
print(fit$cache$se_fit_an$lost)
i <- 4L; np <- 6L
e <- numeric(np); e[i] <- 1
c0 <- frmtmb:::se_obj_curv(fit, cr$q0, e, fn = cr$fn)
s <- attr(c0, "step")
cat("c0", format(c0, digits = 8), "step", format(s), "\n")
g <- function(x) as.numeric(cr$gr(x))
for (hh in c(1, 0.5, 0.25)) {
  w <- (g(cr$q0 + hh * s * e) - g(cr$q0 - hh * s * e)) / (2 * hh * s)
  cat("h", hh, "w", format(w, digits = 6), "\n")
}
f <- function(x) cr$fn(x)
c4 <- (f(cr$q0 + s / 4 * e) + f(cr$q0 - s / 4 * e) - 2 * f(cr$q0)) / (s / 4)^2
cat("c4", format(c4, digits = 8), "\n")
