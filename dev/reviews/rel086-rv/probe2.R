# Release review of 0.86.0: the gp() fits beside a random slope that
# narrowed in probe.R part C (seeds 2, 16), and the seeds whose draw
# check left no verdict (4, 8, 19). One library per process.
#   Rscript dev/reviews/rel086-rv/probe2.R <lib>
args <- commandArgs(trailingOnly = TRUE)
lib <- args[[1]]
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")

said <- function(expr) {
  cls <- character(0)
  val <- withCallingHandlers(expr,
    message = function(m) {
      cls <<- c(cls, paste0("M:", class(m)[1L]))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      cls <<- c(cls, paste0("W:", class(w)[1L], " ",
                            substr(conditionMessage(w), 1, 90)))
      invokeRestart("muffleWarning")
    })
  list(value = val, said = cls)
}

slp_gp <- function(seed, gpeff = 15) {
  set.seed(seed)
  d <- expand.grid(Days = 0:9, Subject = factor(1:18))
  ss <- 2
  S <- matrix(c(24.74^2, 0.066 * 24.74 * ss, 0.066 * 24.74 * ss, ss^2), 2)
  U <- matrix(stats::rnorm(36), 18) %*% chol(S)
  mu <- 251.4 + 10.47 * d$Days + U[d$Subject, 1] + U[d$Subject, 2] * d$Days
  d$Reaction <- mu + stats::rnorm(nrow(d), 0, 25.59)
  set.seed(1000 + seed)
  d$w <- sample(seq(0, 1, length.out = 12), nrow(d), replace = TRUE)
  d$Reaction <- d$Reaction + gpeff * sin(2 * pi * d$w)
  d
}

for (seed in c(2L, 16L, 4L, 8L, 19L)) {
  d <- slp_gp(seed)
  fit <- said(frm(bf(Reaction ~ Days + gp(w) + (Days | Subject)),
                  data = d))$value
  ds <- ns$fit_draw_space(fit)
  th <- which(ds$map$comp == "theta")
  cat(sprintf("== seed %d | theta labels: %s | est %s\n", seed,
              paste(ds$map$names[th], collapse = ", "),
              paste(signif(fit$opt$par[names(fit$opt$par) == "theta"], 4),
                    collapse = " ")))
  cat("   se_lost:", paste(names(ns$sdr_of(fit)$se_lost), collapse = ","),
      "| jc", !is.null(ds$jc), "| boundary_only", isTRUE(ds$boundary_only),
      "\n")
  set.seed(1)
  p <- said(predict(fit, ndraws = 4000, summary = FALSE))
  chk <- fit$cache[["draw_check"]]
  dl <- fit$cache[["draw_dir_law"]]
  cat("   said:", paste(unique(p$said), collapse = " ; "), "\n")
  if (!is.null(chk)) {
    cat("   fire", chk$fire, "warn_only", chk$warn_only, "dir_par",
        chk$dir_par, "stat", format(chk$dir, digits = 4), "\n")
    if (!is.null(chk$ends)) {
      e <- chk$ends
      cat("   ends:", paste(sprintf("%s side %+d stat %.3g",
                                    ds$map$names[e$pos], e$side, e$stat),
                            collapse = " | "), "\n")
    }
  }
  if (is.list(dl)) {
    for (m in dl) {
      u <- m$u
      off <- length(u) - length(fit$opt$par)
      big <- order(-abs(u))[1:4]
      lab <- ds$map$names
      cat("   map u top loads:",
          paste(sprintf("%s %.3f", lab[big], u[big]), collapse = ", "),
          "| reach v", paste(signif(m$v, 3), collapse = " "), "\n")
    }
  }
  v <- p$value
  if (!is.null(v)) {
    q <- apply(v[, c(1, 10, 91, 180)], 2, stats::quantile,
               c(0.01, 0.05, 0.5, 0.95, 0.99))
    cat("   rows 1 10 91 180 q01 q05 q50 q95 q99:\n")
    print(signif(q, 5))
    cat("   finite", all(is.finite(v)), "\n")
  }
  set.seed(1)
  nd <- data.frame(Days = 9, w = 0.5, Subject = factor("new"))
  pn <- said(predict(fit, newdata = nd, allow_new_levels = TRUE,
                     ndraws = 4000, summary = FALSE))
  if (!is.null(pn$value)) {
    s <- pn$value[, 1]
    qq <- stats::quantile(s, c(0.01, 0.05, 0.95, 0.99))
    cat(sprintf("   new level w90 %.3f w98 %.3f | %s\n", qq[3] - qq[2],
                qq[4] - qq[1], paste(unique(pn$said), collapse = " ; ")))
  }
}
cat("PROBE2 END\n")
