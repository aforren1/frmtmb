# Lane parity3, item 7103: frmtmb's ranef() and coef() beside brms
# 2.23.0's on the same data (dev/parity3-brms-ranef.R saved brms's), shape
# and values. Also two checks of the new Est.Error:
#  - ranef(): against the condSD that ranef(condVar = TRUE) gave on the
#    base build (run with PARITY3_ARM=base for that arm's numbers), and
#  - coef(): against sqrt(g' V g) formed by hand from get_joint_cov(),
#    and against the two wrong forms (sum of the SDs, root of the sum of
#    the variances), to show the covariance term is there.
#   Rscript dev/parity3-ranef-cmp.R > dev/parity3-out/ranef-cmp.txt 2>&1
arm <- Sys.getenv("PARITY3_ARM", "lane")
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-parity3-lib"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb", format(packageVersion("frmtmb")), "from",
    dirname(system.file(package = "frmtmb")), "\n")
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev"
source(file.path(here, "parity3-data.R"))
dd <- parity3_data()
data("sleepstudy", package = "lme4", envir = environment())
br <- readRDS(file.path(here, "parity3-out", "brms-ranef.rds"))

models <- list(
  sleep = list(f = bf(Reaction ~ Days + (Days | Subject)),
               fam = gaussian(), data = sleepstudy),
  dist = list(f = bf(y ~ x + (1 | g), sigma ~ z + (1 | g)),
              fam = gaussian(), data = dd),
  ord = list(f = bf(ord ~ x + (1 | g)), fam = cumulative(), data = dd),
  inter = list(f = bf(y ~ x + (1 | g:h)), fam = gaussian(), data = dd),
  nore = list(f = bf(y ~ x), fam = gaussian(), data = dd)
)
shape <- function(x) {
  if (inherits(x, "error")) return(paste("ERROR:", conditionMessage(x)))
  if (!is.list(x)) return(paste("not a list:", class(x)[1]))
  paste(vapply(names(x), function(g) {
    a <- unclass(x)[[g]]
    paste0("$", g, " [", paste(dim(a), collapse = " x "), "] ",
           paste(dimnames(a)[[2]], collapse = ","), " | ",
           paste(dimnames(a)[[3]], collapse = ","))
  }, ""), collapse = "; ")
}
try_ <- function(e) tryCatch(e, error = function(c) c)
for (nm in names(models)) {
  m <- models[[nm]]
  fit <- suppressWarnings(frm(m$f, family = m$fam, data = m$data))
  cat("\n#### model", nm, " logLik", format(as.numeric(logLik(fit)),
                                            digits = 10), "\n")
  if (arm == "base") {
    re <- try_(ranef(fit, condVar = TRUE))
    if (!inherits(re, "error")) {
      cat("base ranef(condVar = TRUE) first 3 levels, column 1:\n")
      M <- unclass(re)[[1]]
      print(cbind(mode = M[1:3, 1], condsd = attr(M, "condSD")[1:3, 1]),
            digits = 10)
      cf <- coef(fit)
      cat("base coef()[[1]] first 3 levels:\n")
      print(head(unclass(cf)[[1]], 3), digits = 10)
    } else cat("base ranef:", conditionMessage(re), "\n")
    next
  }
  for (what in c("ranef", "coef")) {
    ours <- try_(if (what == "ranef") ranef(fit) else coef(fit))
    theirs <- br[[nm]][[what]]
    cat(what, "frmtmb:", shape(ours), "\n")
    cat(what, "brms:  ", if (inherits(theirs, "probeErr")) {
      paste("ERROR:", theirs$msg)
    } else shape(theirs), "\n")
    if (inherits(ours, "error") || inherits(theirs, "probeErr")) next
    a <- unclass(ours)[[1]]
    b <- theirs[[1]]
    same <- identical(dim(a), dim(b)) &&
      identical(unname(dimnames(a)), unname(dimnames(b)))
    cat(what, "dims and dimnames identical to brms:", same, "\n")
    k <- dimnames(a)[[3]][1]
    side <- cbind(frm = a[1:3, , k], brms = b[1:3, , k])
    cat(what, "levels 1-3 of", k, "(frmtmb columns, then brms's):\n")
    print(round(side, 4))
  }
  for (what in c("ranef_probs", "coef_probs", "ranef_pars")) {
    ours <- try_(switch(what,
      ranef_probs = ranef(fit, probs = c(0.1, 0.5, 0.9)),
      coef_probs = coef(fit, probs = 0.9),
      ranef_pars = ranef(fit, pars = "Intercept")))
    theirs <- br[[nm]][[what]]
    so <- shape(ours)
    st <- if (inherits(theirs, "probeErr")) paste("ERROR:", theirs$msg) else
      shape(theirs)
    cat(what, if (identical(sub("^ERROR: .*", "ERROR", so),
                            sub("^ERROR: .*", "ERROR", st))) "SAME" else
      "DIFFERENT", "| frmtmb:", so, "| brms:", st, "\n")
  }
  for (a in list(list(summary = FALSE), list(robust = TRUE))) {
    r <- try_(do.call(ranef, c(list(fit), a)))
    cat("ranef(", names(a), "=", a[[1]], "):",
        if (inherits(r, "error")) conditionMessage(r) else "returned", "\n")
  }
  if (nm %in% c("sleep", "dist", "ord")) {
    # coef()'s Est.Error by hand: g = e_fixed + s * e_b over the joint
    # vector, sqrt(g' V g)
    jc <- frmtmb:::get_joint_cov(fit)
    V <- jc$V
    bpos <- which(jc$names == "b")
    cf <- coef(fit)[[1]]
    re <- ranef(fit)[[1]]
    fx <- fixef(fit)
    # the first block of the frame is the mu block; its first coefficient
    bk <- fit$frame$re_blocks[[1]]
    bi <- bpos[bk$b_idx][seq(1, by = bk$dim, length.out = bk$n_levels)]
    if (nm != "ord") {
      gfix <- which(jc$names == "beta")[1]
      s <- 1
      cn <- "Intercept"
    } else {
      # cumulative: Intercept[1] - b, the threshold's own map is the
      # identity for the first threshold
      gfix <- which(jc$names == "tau_raw")[1]
      s <- -1
      cn <- "Intercept[1]"
      cat("ord joint names:", unique(jc$names), "\n")
    }
    hand <- vapply(seq_along(bi), function(l) {
      g <- numeric(nrow(V))
      g[gfix] <- 1
      g[bi[l]] <- s
      sqrt(sum(g * (V %*% g)))
    }, 0)
    sd_f <- sqrt(V[gfix, gfix])
    sd_b <- sqrt(diag(V)[bi])
    ours <- cf[, "Est.Error", cn]
    cat(nm, "coef", cn, "Est.Error against sqrt(g'Vg) by hand: max rel",
        format(max(abs(ours / hand - 1)), digits = 3), "\n")
    cat(nm, "  sum of SDs over it: range",
        format(range((sd_f + sd_b) / hand), digits = 4),
        "; root of summed variances over it: range",
        format(range(sqrt(sd_f^2 + sd_b^2) / hand), digits = 4), "\n")
    cat(nm, "  ranef Est.Error against sqrt(diag V) of b: max rel",
        format(max(abs(re[, "Est.Error", 1] / sd_b - 1)), digits = 3), "\n")
  }
}
