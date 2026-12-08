# Lane gpjoint: variants of the unit sweep of gp_marginal_joint(), on the
# lane build, injected into its namespace. Arms:
#   lane   the build
#   pass2  the unit sweep run twice
#   each   every unit's best cell descended (not only the sweep's end)
#   from3  the unit sweep from each of the 3 best joint steps
#   all    pass2 + each + from3
#   Rscript dev/gpjoint-var.R <rows file> <arms>
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM var | frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "\n")
source("dev/gpjoint-data.R")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real <- ns$gp_marginal_joint
variant <- function(passes, each, nfrom) {
  f <- function(s, gpi, phis, prs, scales, lrs) {
    frame <- s$frame
    blocks <- frame[["re_blocks"]]
    d <- vapply(gpi, function(i) {
      sqrt(max(Reduce(`+`, blocks[[i]][["aux_D2"]])))
    }, 0)
    dd <- lapply(gpi, function(i) {
      bk <- blocks[[i]]
      if (length(bk[["theta_idx"]]) > 2L) {
        vapply(bk[["aux_D2"]], function(D) sqrt(max(D)), 0)
      } else sqrt(max(Reduce(`+`, bk[["aux_D2"]])))
    })
    ok <- is.finite(d) & d > 0 &
      vapply(dd, function(v) all(is.finite(v) & v > 0), NA)
    gpi <- gpi[ok]; d <- d[ok]; dd <- dd[ok]
    if (sum(lengths(dd)) < 2L) return(list())
    cell_at <- function(R) {
      rho <- stats::setNames(R, as.character(gpi))
      cell <- NULL
      for (ip in seq_along(phis)) {
        s$pr <- prs[[ip]]
        for (s0 in scales) {
          lsd <- if (is.null(s0)) 0 else log(s0)
          th <- gp_marginal_theta(frame, lsd, rho)
          for (lr in lrs) {
            cv <- gp_marginal_cell(s, th, lr, s0)
            if (!is.finite(cv$value)) next
            if (is.null(cell) || cv$value < cell$value) {
              cell <- list(value = cv$value, rho = rho, lr = lr,
                           beta = cv$beta, s = cv$s, phi = phis[[ip]])
            }
          }
        }
      }
      cell
    }
    best <- list()
    for (k in 0:10) {
      cell <- cell_at(Map(function(a, b) rep(a / 2^k, length(b)), d, dd))
      if (!is.null(cell)) best[[length(best) + 1L]] <- cell
    }
    if (!length(best)) return(list())
    v <- vapply(best, `[[`, 0, "value")
    steps <- if (length(gpi) > 1L) {
      best[order(v)][seq_len(min(gp_joint_steps, length(v)))]
    }
    terms <- vapply(gpi, function(i) {
      blocks[[i]][["gp_brms"]][["term"]] %||% as.character(i)
    }, "")
    units <- list()
    for (tm in unique(terms)) {
      bb <- which(terms == tm)
      for (j in seq_along(dd[[bb[1L]]])) units <- c(units, list(list(bb, j)))
    }
    for (tm in unique(terms)) {
      bb <- which(terms == tm)
      if (length(bb) < 2L) next
      for (b in bb) {
        for (j in seq_along(dd[[b]])) units <- c(units, list(list(b, j)))
      }
    }
    ucells <- list()
    for (st in best[order(v)][seq_len(min(nfrom, length(v)))]) {
      cur <- st
      R <- unname(cur$rho)
      for (pp in seq_len(passes)) for (u in units) {
        for (k in 0:10) {
          R2 <- R
          for (b in u[[1L]]) R2[[b]][u[[2L]]] <- dd[[b]][u[[2L]]] / 2^k
          cell <- cell_at(R2)
          if (!is.null(cell) && cell$value < cur$value) {
            cur <- cell
            R <- R2
          }
        }
        if (each) ucells <- c(ucells, list(cur))
      }
      ucells <- c(ucells, list(cur))
    }
    keys <- vapply(ucells, function(cc) paste(signif(unlist(cc$rho), 6),
                                              collapse = "_"), "")
    ucells <- ucells[!duplicated(keys)]
    skeys <- vapply(steps, function(cc) paste(signif(unlist(cc$rho), 6),
                                              collapse = "_"), "")
    ucells <- ucells[!vapply(ucells, function(cc) {
      paste(signif(unlist(cc$rho), 6), collapse = "_") %in% skeys
    }, NA)]
    Filter(length, list(steps = steps, units = ucells))
  }
  e <- new.env(parent = ns)
  e$passes <- passes
  e$each <- each
  e$nfrom <- nfrom
  environment(f) <- e
  f
}
arms_f <- list(lane = real, pass2 = variant(2L, FALSE, 1L),
               each = variant(1L, TRUE, 1L), from3 = variant(1L, FALSE, 3L),
               all = variant(2L, TRUE, 3L))
refs <- list()
for (f in Sys.glob("dev/gpjoint-out/grid-base-*.log")) {
  for (l in grep("^REF ", readLines(f), value = TRUE)) {
    p <- strsplit(l, " +")[[1]]
    refs[[paste(p[2:6], collapse = ":")]] <- as.numeric(p[9])
  }
}
fitq <- function(...) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w), el = proc.time()[[3]] - t0)
}
rows <- readLines(args[1])
arms <- strsplit(args[2], ",")[[1]]
for (key in rows) {
  r <- strsplit(key, ":")[[1]]
  m <- gpj_row(r[1], r[2], r[3], as.integer(r[4]), as.integer(r[5]))
  txt <- character(0)
  for (a in arms) {
    put("gp_marginal_joint", arms_f[[a]])
    res <- fitq(m$fo, data = m$d, family = m$fam)
    put("gp_marginal_joint", real)
    txt <- c(txt, if (inherits(res$fit, "error")) sprintf("%s ERROR", a) else
      sprintf("%s %.6f c%d [%s] %.2f", a, as.numeric(logLik(res$fit)),
              res$fit$opt$convergence, paste(res$warn, collapse = ","),
              res$el))
  }
  cat(sprintf("TRY %s | %s | ref %.6f\n", gsub(":", " ", key),
              paste(txt, collapse = " | "), refs[[key]] %||% NA_real_))
  flush.console()
}
cat("VAR DONE\n")
