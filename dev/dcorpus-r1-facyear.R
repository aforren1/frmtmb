# Lane dcorpus, re-check note c: boundary.R takes its verdict on the
# centered parameter of d-slope-facyear and applies it to the user key of
# the same index. Here the same test in the user's coordinates (the user
# key moved 5 units away from 0, every other user parameter held, on the
# user's tape), beside the centered verdict, for every theta key.
#   Rscript dev/dcorpus-r1-facyear.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases("d-slope-facyear")[[1]]
d <- cs$data(cs$seed)
f <- suppressWarnings(suppressMessages(cs$fit(d)))
tab <- fc_read_tsv("dev/fitcorpus/data/refs/d-slope-facyear.tsv")
tab <- tab[tab$outer %in% c(TRUE, "TRUE"), ]
bt <- fc_read_tsv("dev/fitcorpus/data/refs/d-slope-facyear.bnd.tsv")
pu <- as.numeric(tab$p_ref)
pc <- as.numeric(tab$p_ref_t)
fu <- fc_safe_fn(f$obj)
cen <- fc_centered(f)
fcn <- fc_safe_fn(cen$obj)
f0u <- fu(pu)
f0c <- fcn(pc)
cat(sprintf("user tape at the reference %.10g, centered %.10g\n", f0u, f0c))
for (i in grep("^theta:", tab$key)) {
  qu <- pu
  qu[i] <- pu[i] + sign(pu[i]) * 5
  qc <- pc
  qc[i] <- pc[i] + sign(pc[i]) * 5
  cat(sprintf(paste0("%-14s user %12.6g move %10.4g | centered %10.6g move ",
                     "%10.4g | centered verdict %s\n"),
              tab$key[i], pu[i], fu(qu) - f0u, pc[i], fcn(qc) - f0c,
              bt$at_limit[bt$key == tab$key[i]]))
}
cat("FACYEAR DONE\n")
