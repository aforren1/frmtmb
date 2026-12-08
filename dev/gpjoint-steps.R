# Lane gpjoint, item 3: the profile ladder's steps on rows of the 660-row
# grid (dev/gpjoint-data.R), with the build's gp_profile_drop and with it
# at Inf (0.87.1's ladder), as dev/gpjoint-cost2.R logs them.
#   Rscript dev/gpjoint-steps.R <set:cl:cn:n:seed,...> [drop values comma]
args <- commandArgs(TRUE)
drops <- if (length(args) > 1) as.numeric(strsplit(args[2], ",")[[1]]) else
  c(10, Inf)
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM steps | frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "\n")
source("dev/gpjoint-data.R")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real_prof <- ns$gp_profile_relin
real_drop <- ns$gp_profile_drop
steplog <- character(0)
src <- deparse(real_prof)
i <- grep("o <- tryCatch(suppressWarnings(stats::nlminb(p[-at], ", src,
          fixed = TRUE)
j <- grep("if (f0 - o$objective > tol) {", src, fixed = TRUE)
stopifnot(length(i) == 1L, length(j) == 1L)
src[i] <- paste("nev <- 0L; fn0 <- fn; fn <- function(q) {",
                "nev <<- nev + 1L; fn0(q) };", src[i])
src[j] <- paste("steplog <<- c(steplog, sprintf('%s%d:it%s/ev%d/d%.4f',",
                "if (dir > 0) 'u' else 'd', k, o$iterations, nev,",
                "f0 - o$objective));", src[j])
cp <- eval(parse(text = src))
environment(cp) <- ns
for (key in strsplit(args[1], ",")[[1]]) {
  r <- strsplit(key, ":")[[1]]
  m <- gpj_row(r[1], r[2], r[3], as.integer(r[4]), as.integer(r[5]))
  for (dr in drops) {
    put("gp_profile_relin", cp)
    put("gp_profile_drop", dr)
    steplog <- character(0)
    w <- character(0)
    fit <- withCallingHandlers(frm(m$fo, data = m$d, family = m$fam),
      warning = function(c) {
        w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
      }, message = function(c) invokeRestart("muffleMessage"))
    put("gp_profile_relin", real_prof)
    put("gp_profile_drop", real_drop)
    cat(sprintf("STEPS %s drop %g | ll %.6f c%d [%s] | steps %s\n",
                gsub(":", " ", key), dr, as.numeric(logLik(fit)),
                fit$opt$convergence, paste(unique(w), collapse = ","),
                paste(steplog, collapse = " ")))
  }
}
cat("STEPS DONE\n")
