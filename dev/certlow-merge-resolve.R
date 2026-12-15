# Resolve the three R/se-check.R conflicts of the scratch merge with runoff
# (dev/certlow-findings.md, "Merge notes"): sdr_flat_lost() takes runoff's
# joint_null_add() with certlow's Nn; se_report() takes runoff's run-off
# edge first, then certlow's lost_flat/lost_se split of the rest; the
# helpers of both sides are kept.
p <- "C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-merge-pkg/R/se-check.R"
s <- readLines(p)
blk <- function(s) {
  a <- grep("^<<<<<<< ", s)[1]; m <- grep("^=======$", s); m <- m[m > a][1]
  z <- grep("^>>>>>>> ", s); z <- z[z > m][1]
  list(a = a, m = m, z = z, ours = s[(a + 1):(m - 1)], theirs = s[(m + 1):(z - 1)])
}
put <- function(s, b, new) c(s[seq_len(b$a - 1)], new, s[(b$z + 1):length(s)])
# 1: sdr_flat_lost()
b <- blk(s)
stopifnot(any(grepl("Nn <- N", b$ours)), any(grepl("joint_null_add", b$theirs)))
o <- b$ours
o[grepl("sdr\\$se_null <- cbind", o)] <-
  "  sdr$se_null <- joint_null_add(sdr$se_null %||% matrix(0, np, 0L), Nn)"
new1 <- c(o[-length(o)], b$theirs[1:2], o[length(o)])
s <- put(s, b, new1)
# 2: se_report()
b <- blk(s)
stopifnot(any(grepl("se_lost_undetermined", b$ours)), any(grepl("se_limit_edge", b$theirs)))
th <- b$theirs
k <- grep("^  rest <- !bnd & !quiet & !edge$", th)
ou <- b$ours
stopifnot(ou[1] == "  rest <- !bnd & !quiet")
new2 <- c(th[seq_len(k)], ou[-1])
s <- put(s, b, new2)
# 3: helpers, both kept
b <- blk(s)
stopifnot(any(grepl("^se_flat_src <- function", b$ours)), any(grepl("^se_limit_edge <- function", b$theirs)))
new3 <- c(b$ours, "}", "", b$theirs)
s <- put(s, b, new3)
stopifnot(!any(grepl("^(<<<<<<<|=======$|>>>>>>>)", s)))
writeLines(s, p)
cat("RESOLVED\n")
