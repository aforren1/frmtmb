# list frm_warning / se_explain / frm_message lines per fit-check function
files <- c("R/families.R", "R/families-extreme.R", "R/families-ordbeta.R",
           "R/thres.R", "extensions/frmtmb.survival/R/royston-parmar.R")
fns <- c("frechet_fit_check", "gev_fit_check", "gev_xi_nonregular",
         "ordbeta_fit_check", "zoi_beta_fit_check", "xbeta_fit_check",
         "ord_fit_check", "mixture_ord_fit_check", "mixture_ord_ident_check",
         "mixture_ord_degenerate_check", "thres_fit_check")
for (f in files) {
  ex <- parse(f, keep.source = TRUE)
  sr_all <- attr(ex, "srcref")
  for (i in seq_along(ex)) {
    e <- ex[[i]]
    if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        as.character(e[[2]]) %in% fns) {
      sr <- sr_all[[i]]
      lines <- as.character(sr)
      hit <- grep("frm_warning[(]|se_explain[(]|frm_message[(]|warning[(]|class = |return[(]",
                  lines)
      cat("==", as.character(e[[2]]), "(", f, "line", sr[1], ")\n")
      for (h in hit) cat(sprintf("  %4d %s\n", sr[1] + h - 1, trimws(lines[h])))
    }
  }
}
