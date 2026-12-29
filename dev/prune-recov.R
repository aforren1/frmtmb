# The failures fit_recovery_starts() and optimizer_from_best() were written
# for (dev/fuzz-findings.md R4, dev/fixes-findings.md m1), at their own
# seeds and at fresh ones, with both on and both off.
#   Rscript dev/prune-recov.R <lib> <shard> <shards>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb)); source("dev/prune-lib.R"); ns <- asNamespace("frmtmb")
fz <- new.env(parent = globalenv()); sys.source("tests/testthat/helper-fuzz.R", envir = fz)
P <- c("fit_recovery_starts", "optimizer_from_best"); o <- mget(P, envir = ns); hit <- character(0)
put <- function(p, f) { unlockBinding(p, ns); assign(p, f, ns); lockBinding(p, ns) }
arm <- function(z) for (p in P) { f <- o[[p]]
  body(f) <- bquote({ .(function(p) hit <<- c(hit, p))(.(p)); .(if (z == "off") pr_off[[p]] else body(f)) }); put(p, f) }
run <- function(call) lapply(c(on = "on", off = "off"), function(z) { arm(z); hit <<- character(0); w <- character(0)
  m <- withCallingHandlers(tryCatch(call(), error = function(e) e), warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(obj = if (inherits(m, "error")) NA else m$opt$objective, hit = paste(sort(unique(hit)), collapse = "+"),
    say = if (inherits(m, "error")) paste("ERR", substr(gsub("\n", " ", conditionMessage(m)), 1, 90)) else paste(m$opt$convergence, paste(unique(w), collapse = ";"))) })
g <- expand.grid(k = 1:3, dpar = c("none", "dpar_x"), s = 0:11, starts = c(0, 16), stringsAsFactors = FALSE)
sp <- data.frame(family = c("Gamma", "cumulative", "student"), aterm = c("weights", "none", "se"), re = c("ar1", "rs", "ar1"),
  special = c("mo_int", "smooth", "mo"), mode = c("profile", "autoscale", "profile"), seed = c(20299981L, 20530553L, 20501243L))
for (i in which(seq_len(nrow(g)) %% as.integer(a[3]) == as.integer(a[2]))) {
  r <- g[i, ]; s <- c(as.list(sp[r$k, ]), list(dpar = r$dpar, op = "vcov")); s$seed <- s$seed + r$s
  d <- tryCatch(fz$fuzz_data(s), error = function(e) NULL)
  if (is.null(d)) { cat("NODATA", unlist(r), "\n"); next }
  ma <- fz$fuzz_mode_args(s); ctl <- eval(parse(text = ma$control)); ctl$starts <- r$starts
  z <- run(function() frm(eval(parse(text = fz$fuzz_bf_text(s))), data = d, REML = ma$reml == "TRUE", quadrature = ma$quad == "TRUE", control = ctl))
  cat("REC", s$family, r$dpar, s$seed, "starts", r$starts, "| hit", z$on$hit, "| on", format(z$on$obj, digits = 9), z$on$say, "| off", format(z$off$obj, digits = 9), z$off$say,
    "|", if (isTRUE(abs(z$on$obj - z$off$obj) < 1e-3) || (is.na(z$on$obj) && is.na(z$off$obj))) "same" else "DIFFERENT", "\n")
}
