# Summary of prune-gp.R's outputs: Rscript dev/prune-gpsum.R <prefix>
r <- do.call(rbind, lapply(Sys.glob(paste0(commandArgs(TRUE)[1], "-*.tsv")), read.delim, quote = ""))
r[c("err_on", "err_off", "w_on", "w_off")] <- lapply(r[c("err_on", "err_off", "w_on", "w_off")], function(v) { v[is.na(v)] <- ""; v })
r$gain <- r$off - r$on
s <- split(r, r$part)
print(do.call(rbind, lapply(s, function(d) data.frame(acted = nrow(d), short = sum(d$gain > 1e-3, na.rm = TRUE),
  short_silent = sum(d$gain > 1e-3 & d$w_off == "", na.rm = TRUE), worst = round(max(d$gain, na.rm = TRUE), 3),
  higher = sum(d$gain < -1e-3, na.rm = TRUE), best = round(min(d$gain, na.rm = TRUE), 3), err_off = sum(d$err_off != "" & d$err_on == ""),
  sec_on = round(sum(d$sec_on)), sec_off = round(sum(d$sec_off))))))
x <- r[which(abs(r$gain) > 1e-3), ]
print(table(x$part, paste(x$form, ifelse(x$gain > 0, "short", "higher"))), zero.print = ".")
