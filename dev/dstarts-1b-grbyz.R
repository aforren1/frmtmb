# Lane dstarts, phase 1b punch round 1: why does d-slope-grbyz end 2.27
# short with sd_up_escape on and at the reference with it off? A copy of
# autoscale_starts() with one statement added right after its `ok <-`
# rule prints, for the default route and each candidate: the objective
# the rule compares, the warnings it counts, autoscale_fit_sound(), and
# `ok`. Draws 0 to 2, escape on and off (ds_disable()).
#   Rscript dev/dstarts-1b-grbyz.R   (log dev/dstarts-1b-grbyz.log)
source("dev/dstarts-1b-lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
ns <- asNamespace("frmtmb")
f <- get("autoscale_starts", envir = ns)
b <- body(f)
at <- which(vapply(as.list(b), function(e) is.call(e) &&
  identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("ok")), NA))
stopifnot(length(at) == 1)
probe <- quote({
  cls <- function(r) paste(vapply(r$warnings, function(w) class(w)[1], ""),
                           collapse = ",")
  cat(sprintf("    default: objective %.7f, warnings %d [%s], n_old %d\n",
              obj(old), length(old$warnings), cls(old), n_old))
  for (nm in names(cand)) {
    r <- cand[[nm]]
    snd <- tryCatch(autoscale_fit_sound(r$value), error = function(e) NA)
    cat(sprintf(paste0("    candidate %-6s objective %.7f (gain %.4f), ",
                       "warnings %d [%s], fit_sound %s, ok %s\n"),
                nm, obj(r), obj(old) - obj(r), length(r$warnings), cls(r),
                format(snd), format(ok[[nm]])))
  }
})
f2 <- f
body(f2) <- as.call(c(as.list(b)[seq_len(at)], probe,
                      as.list(b)[-seq_len(at)]))
utils::assignInNamespace("autoscale_starts", f2, ns = "frmtmb")
cs <- fc_load_cases("d-slope-grbyz")[[1]]
ref <- read_ref(cs$id)
for (k in 0:2) for (arm in c("on", "off")) {
  cat(sprintf("draw %d, sd_up_escape %s\n", k, arm))
  if (arm == "off") ds_disable("sd_up_escape")
  r <- ds_run(cs, k, ref)
  if (arm == "off") ds_restore()
  cat(sprintf("  outcome %s, gap %.6g\n", r$outcome, r$gap))
}
cat("done\n")
