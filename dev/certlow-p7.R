# Lane certlow item 7: the certificate's reasons by level (for the help
# of frm_warning()), and what frm_warning(cert =) does with an unknown
# reason and with call.
source("dev/certlow-head.R")
r <- ns$cert_reasons
lv <- vapply(r, `[[`, "", "level")
for (l in c("edge", "short", "undetermined", "se", "moved")) {
  cat(l, ":", paste0("`", names(r)[lv == l], "`", collapse = ", "), "\n\n")
}
e <- tryCatch(frm_warning("x", cert = "no_such_reason"), error = function(e) e)
cat("unknown reason: class", paste(class(e), collapse = ","), "\n  message:", conditionMessage(e), "\n")
f <- function() frm_warning("a verdict", cert = "lost_se", call. = TRUE)
w <- tryCatch(f(), warning = function(w) w, error = function(e) e)
cat("call. = TRUE under cert: class", paste(class(w), collapse = ","), " call:", deparse(conditionCall(w)), "\n")
cat("P7 DONE\n")
