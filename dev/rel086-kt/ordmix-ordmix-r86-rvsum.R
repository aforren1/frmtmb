# Lane ordmix fix round 1: the reviewer's summary
# (dev/reviews/ordmix-rv-w-sum.R), base from the reviewer's logs, the
# lane from the fix build.
#   Rscript dev/ordmix-r86-rvsum.R [lane dir]
ob <- "dev/rel086-log/kt/ordmix-out/rv"
ol <- commandArgs(TRUE)[1]
if (is.na(ol)) ol <- "dev/rel086-log/kt/ordmix-out/rv"
`%||%` <- function(a, b) if (is.null(a)) b else a
ub <- readRDS(file.path(ob, "w-base-U.rds"))
ul <- readRDS(file.path(ol, "w-lane-U.rds"))
cat("== Part U (no weights, and weights all 1):", length(ub), "fits\n")
n_id <- 0
for (k in names(ub)) {
  a <- ub[[k]]
  b <- ul[[k]]
  if (!is.null(a$err) || !is.null(b$err)) {
    cat(k, "ERROR base", a$err %||% "-", "lane", b$err %||% "-", "\n")
    next
  }
  same <- c(par = identical(a$par, b$par), ll = identical(a$ll, b$ll),
            obj = identical(a$obj, b$obj), vc = identical(a$vc, b$vc),
            se = identical(a$se, b$se), w = identical(a$w, b$w),
            code = identical(a$code, b$code))
  if (all(same)) {
    n_id <- n_id + 1
  } else {
    cat(k, "NOT identical:", names(same)[!same], "| max|dpar|",
        format(max(abs(a$par - b$par)), digits = 3), "| dll",
        format(b$ll - a$ll, digits = 3), "\n")
  }
}
cat("identical (par, ll, objective, vcov, se, warnings, code):", n_id, "of",
    length(ub), "\n")

wb <- readRDS(file.path(ob, "w-base-W.rds"))
wl <- readRDS(file.path(ol, "w-lane-W.rds"))
cls <- function(r) {
  if (!is.null(r$err)) return("ERROR")
  x <- c(sub("^\\[([^]]+)\\].*", "\\1", r$w))
  if (!length(x)) "-" else paste(x, collapse = ",")
}
cat("\n== Part W:", length(wb), "fits per arm\n")
rows <- list()
for (k in names(wb)) {
  a <- wb[[k]]
  b <- wl[[k]]
  p <- strsplit(k, " ")[[1]]
  rows[[k]] <- data.frame(case = p[2], kind = p[3], seed = p[4],
    scale = as.numeric(p[5]),
    ll_b = if (is.null(a$err)) a$ll else NA,
    ll_l = if (is.null(b$err)) b$ll else NA,
    code_b = if (is.null(a$err)) a$code else NA,
    code_l = if (is.null(b$err)) b$code else NA,
    w_b = cls(a), w_l = cls(b),
    rs_b = isTRUE(a$restart), rs_l = isTRUE(b$restart),
    pol_b = !is.null(a$polish), pol_l = !is.null(b$polish),
    g_b = a$grad %||% NA, g_l = b$grad %||% NA,
    ev_b = a$evals %||% NA, ev_l = b$evals %||% NA,
    stringsAsFactors = FALSE)
}
tab <- do.call(rbind, rows)
rownames(tab) <- NULL
tab$dabs <- tab$ll_l - tab$ll_b
nw_b <- tab$w_b != "-"
nw_l <- tab$w_l != "-"
cat("warned on base:", sum(nw_b), "; on lane:", sum(nw_l), "\n")
cat("lane warns, base silent:", sum(nw_l & !nw_b), "\n")
cat("base warns, lane silent:", sum(nw_b & !nw_l), "\n")
cat("by scale (lane warns & base silent):\n")
print(table(tab$scale[nw_l & !nw_b]))
cat("by scale (base warns & lane silent):\n")
print(table(tab$scale[nw_b & !nw_l]))
cat("absolute logLik lane - base: lane lower by > 1e-3 on",
    sum(tab$dabs < -1e-3, na.rm = TRUE), "; higher by > 1e-3 on",
    sum(tab$dabs > 1e-3, na.rm = TRUE), "\n")
cat("\nrows where the warnings differ or |dll| > 1e-3:\n")
sel <- (nw_b != nw_l) | abs(tab$dabs) > 1e-3
sel[is.na(sel)] <- FALSE
print(tab[sel, c("case", "kind", "seed", "scale", "dabs", "code_b",
                 "code_l", "w_b", "w_l", "rs_b", "rs_l", "pol_b", "pol_l",
                 "g_b", "g_l")], row.names = FALSE)
cat("\nthe lane's warning texts where base was silent:\n")
for (k in names(wb)[nw_l & !nw_b]) {
  cat(k, ":", wl[[k]]$w, "\n")
}
cat("\n== invariance across scales on the lane, models whose likelihood",
    "constant weights only scale (no random effects, no prior):\n")
inv <- tab[tab$case %in% c("gau", "poly6", "gamma", "negbin", "mixgau"), ]
for (cs in unique(paste(inv$case, inv$kind, inv$seed))) {
  s <- inv[paste(inv$case, inv$kind, inv$seed) == cs, ]
  r1b <- s$ll_b[s$scale == 1]
  r1l <- s$ll_l[s$scale == 1]
  db <- max(abs(s$ll_b / s$scale - r1b) / abs(r1b))
  dl <- max(abs(s$ll_l / s$scale - r1l) / abs(r1l))
  cat(sprintf("%-22s max rel |ll/s - ll(1)| base %.2e lane %.2e\n", cs, db,
              dl))
}
write.table(tab, file.path(ol, "w-table.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
cat("ORDMIX-RV w-sum done\n")
