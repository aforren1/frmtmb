# Summary of prune-sweep.R's outputs: Rscript dev/prune-sweepsum.R <prefix>
r <- do.call(rbind, lapply(Sys.glob(paste0(commandArgs(TRUE)[1], "-*-*.tsv")), function(f)
  read.delim(f, quote = "", colClasses = "character")))
num <- function(x) suppressWarnings(as.numeric(x))
# the objective, not logLik(): a fit under a prior maximizes the first
r$dv <- num(r$obj_off) - num(r$obj_on)
z <- function(x) !is.na(x) & nzchar(x)
r$cls <- ifelse(z(r$err_off) & !z(r$err_on), "OFF ERRORS",
  ifelse(!z(r$err_off) & z(r$err_on), "ON ERRORS", ifelse(z(r$err_on), "both error",
  ifelse(r$dv > 1e-3, ifelse(z(r$w_off), "off lower, warned", "off lower, SILENT"),
  ifelse(r$dv < -1e-3, "off higher", ifelse(r$code_on != r$code_off | paste(r$w_on) != paste(r$w_off),
  "same value, code or warning differs", "same"))))))
print(table(r$path, r$cls), zero.print = ".")
cat("fit time of those models, on", round(sum(num(r$sec_on))), "s, off", round(sum(num(r$sec_off))), "s\n")
x <- r[r$cls != "same", ]
x <- x[order(x$path, x$cls, -abs(x$dv)), ]
x <- x[ave(seq_len(nrow(x)), x$path, x$cls, FUN = seq_along) <= 12, ]
for (i in seq_len(nrow(x))) cat(sprintf("%-22s %-36s %9.4g  %s | code %s>%s | %s => %s %s\n", x$path[i], x$cls[i],
  x$dv[i], substr(x$tag[i], 1, 70), x$code_on[i], x$code_off[i], x$w_on[i], x$w_off[i], substr(x$err_off[i], 1, 60)))
