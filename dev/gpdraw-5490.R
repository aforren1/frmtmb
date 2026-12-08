# Lane gpdraw, backlog item "Under REML = TRUE the group effects' deviation is
# drawn from the joint draw over beta and b, while beta is drawn on its own".
#
# 1. Which rows of the joint precision predict_b_drawer() conditions on under
#    each route (pos_d): beta is among them under REML and profile.
# 2. A mutant of predict_b_drawer() that draws b JOINTLY with beta (beta's
#    rows moved from d to r, its delta dropped), the law the item describes.
#    Its predict() sd and its draw's variance against the analytic
#    conditional variance of test-predict-re-uncertainty.R's first block
#    (same fixture, set.seed(1), N 8000), beside the real drawer's.
# 3. The same predict() comparison on y ~ gp(x) + (1 | g) (the item's
#    fixture), rows 5 and 15, ndraws 4000, set.seed(1).
# Args: arm (base|lane)
args <- commandArgs(TRUE)
arm <- args[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gpdraw-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "brms",
    as.character(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
real <- ns$predict_b_drawer
src <- paste(deparse(real, width.cutoff = 500L), collapse = "\n")
old_pd <- "pos_d <- unlist(lapply(unique(map$comp), function(cp) which(rn == cp)))"
new_pd <- paste0("keepd <- map$comp != \"beta\"\n",
                 "    map <- list(names = map$names[keepd], comp = map$comp[keepd])\n",
                 "    pos_d <- unlist(lapply(unique(map$comp), function(cp) which(rn == cp)))")
stopifnot(grepl(old_pd, src, fixed = TRUE))
src <- sub(old_pd, new_pd, src, fixed = TRUE)
old_dl <- "Qrd %*% delta(s)"
stopifnot(grepl(old_dl, src, fixed = TRUE))
src <- sub(old_dl, "Qrd %*% delta(s)[keepd]", src, fixed = TRUE)
old_br <- "b_r <- which(rn[pos_r] == \"b\")"
stopifnot(grepl(old_br, src, fixed = TRUE))
mutant <- eval(parse(text = src))
environment(mutant) <- ns
put <- function(f) {
  unlockBinding("predict_b_drawer", ns)
  assign("predict_b_drawer", f, envir = ns)
  lockBinding("predict_b_drawer", ns)
}
quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# test-predict-re-uncertainty.R's fixture
set.seed(4)
G <- 6
m <- 4
d <- data.frame(g = factor(rep(seq_len(G), each = m)), x = stats::rnorm(G * m))
d$y <- 1 + 0.5 * d$x + stats::rnorm(G, 0, 1)[d$g] + stats::rnorm(G * m, 0, 0.8)
nd <- data.frame(x = c(0, 1), g = factor(c(1, 2), levels = as.character(1:6)))
N <- 8000
for (mode in c("ML", "REML", "profile")) {
  fit <- switch(mode,
    ML = frm(bf(y ~ x + (1 | g)), data = d),
    REML = frm(bf(y ~ x + (1 | g)), data = d, REML = TRUE),
    profile = frm(bf(y ~ x + (1 | g)), data = d,
                  control = frmtmb_control(profile = TRUE)))
  Q <- ns$joint_precision(fit)
  map <- ns$fit_draw_space(fit)$map
  rn <- rownames(Q)
  pos_d <- unlist(lapply(unique(map$comp), function(cp) which(rn == cp)))
  cat(sprintf("POSD %s rows d: %s | rows r: %s\n", mode,
              paste(names(table(rn[pos_d])), table(rn[pos_d]), sep = "=",
                    collapse = " "),
              paste(names(table(rn[-pos_d])), table(rn[-pos_d]), sep = "=",
                    collapse = " ")))
  s2 <- sigma(fit)^2
  t2 <- exp(2 * fit$estimates[["theta"]][1])
  v <- s2 * t2 / (s2 + 4 * t2)
  for (arm2 in c("real", "mutant")) {
    put(if (arm2 == "real") real else mutant)
    set.seed(1)
    drawer <- ns$predict_b_drawer(fit, NULL, NULL, N, TRUE)
    B <- t(vapply(seq_len(N), function(s) drawer(fit, s)$estimates[["b"]],
                  numeric(G)))
    C <- stats::cov(B)
    set.seed(1)
    p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = 4000))
    cat(sprintf(paste0("RE %s %s | var b1 %.5f analytic %.5f stat %.2f | ",
                       "predict sd %s\n"), mode, arm2, C[1, 1], v,
                abs(C[1, 1] - v) / (C[1, 1] * sqrt(2 / N)),
                paste(sprintf("%.4f", apply(p, 2, stats::sd)),
                      collapse = " ")))
  }
  put(real)
}

# the item's gp() fixture
set.seed(9200)
n <- 30
d <- data.frame(x = sort(stats::runif(n, 0, 10)))
d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
d$g <- factor(rep(1:5, length.out = n))
u <- stats::rnorm(5, 0, 0.5)
d$y <- d$y + u[d$g]
nd <- d[c(5L, 15L), c("x", "g")]
for (mode in c("REML", "profile")) {
  a <- if (mode == "REML") list(REML = TRUE) else
    list(control = frmtmb_control(profile = TRUE))
  fit <- quiet(do.call(frm, c(list(bf(y ~ gp(x) + (1 | g)), data = d,
                                   family = gaussian()), a)))
  for (arm2 in c("real", "mutant")) {
    put(if (arm2 == "real") real else mutant)
    set.seed(1)
    p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = 4000))
    cat(sprintf("GP %s %s | predict sd %s\n", mode, arm2,
                paste(sprintf("%.4f", apply(p, 2, stats::sd)),
                      collapse = " ")))
  }
  put(real)
}
cat("DONE\n")
