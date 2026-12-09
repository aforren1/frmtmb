# Reviewer (d089 dcond): regenerate the lane's counts from the harvest
# outputs independently of dev/dcond-summarize.R, and check how missing
# systems are counted. Run from the worktree root.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
options(width = 200)
fs <- sort(Sys.glob("dev/dcond-out/harvest/*.rds"))
R <- list(); D <- list(); C <- list()
for (f in fs) {
  h <- readRDS(f)
  for (id in names(h$rows)) {
    r <- h$rows[[id]]
    if (!"system" %in% names(r)) next
    R[[id]] <- r[, c("id", "system", "kappa", "nbelow", "minratio", "note",
                     "same_as")]
    D[[id]] <- h$detail[[id]]
    C[[id]] <- h$ctx[[id]]
  }
}
rows <- do.call(rbind, R)
ctx <- do.call(rbind, C)
ids <- unique(rows$id[!is.na(rows$system)])
cat("fits with system rows:", length(ids), "\n")
get <- function(s, col) {
  x <- rows[rows$system %in% s, ]
  stats::setNames(x[[col]], x$id)[ids]
}
sysn <- c("natural", "units", "optimizer", "jacobi_opt", "jacobi_start",
          "white_start", "package", "design")
st <- sapply(sysn, function(s) {
  nb <- get(s, "nbelow"); k <- get(s, "kappa"); nt <- get(s, "note")
  ifelse(!is.na(nt) & grepl("not defined", nt), "undef",
         ifelse(is.na(k), "fail", ifelse(nb > 0, "below", "ok")))
})
rownames(st) <- ids
cat("\nstate per system (undef = T not built; fail = measured H not finite)\n")
print(apply(st, 2, table))
below <- st == "below" | st == "fail"
cur <- below[, "units"] | below[, "optimizer"]
cat("\nREGEN below in units|optimizer:", sum(cur), "\n")
cat("REGEN of these resolved in jacobi_start:", sum(cur & !below[, "jacobi_start"]),
    " white_start:", sum(cur & !below[, "white_start"]),
    " either:", sum(cur & (!below[, "jacobi_start"] | !below[, "white_start"])), "\n")
cat("   ... of the 'resolved in jacobi_start', jacobi_start undefined:",
    sum(cur & st[, "jacobi_start"] == "undef"), "\n")
cat("   ... of the 'resolved in white_start', white_start undefined:",
    sum(cur & st[, "white_start"] == "undef"), "\n")
every <- below[, "natural"] & below[, "units"] & below[, "optimizer"] &
  below[, "jacobi_opt"] & below[, "jacobi_start"] & below[, "white_start"]
cat("REGEN below in every system:", sum(every), "\n")
cat("   ... of these, how many are below only via a FAILED (non-finite) measurement in some system:",
    sum(every & apply(st[, c("natural","units","optimizer","jacobi_opt","jacobi_start","white_start")] == "fail", 1, any)), "\n")
hj <- !cur & below[, "jacobi_start"]
hw <- !cur & below[, "white_start"]
cat("REGEN harm jacobi_start:", sum(hj), " of which fail (not finite):",
    sum(hj & st[, "jacobi_start"] == "fail"), "\n")
cat("REGEN harm white_start:", sum(hw), " of which fail (not finite):",
    sum(hw & st[, "white_start"] == "fail"), "\n")
cat("   harm counts if 'undef' in units/optimizer were counted: units undef",
    sum(st[, "units"] == "undef"), " optimizer undef", sum(st[, "optimizer"] == "undef"), "\n")

# margins: minratio in the candidate for the harm fits, and the best
# minratio among units/optimizer
mr <- sapply(sysn, function(s) get(s, "minratio"))
rownames(mr) <- ids
curmr <- pmin(mr[, "units"], mr[, "optimizer"], na.rm = TRUE)
show <- function(sel, s) {
  x <- data.frame(id = ids[sel], cur_minratio = signif(curmr[sel], 3),
                  cand_minratio = signif(mr[sel, s], 3),
                  cand_state = st[sel, s])
  x[order(x$cand_minratio), ]
}
cat("\nharm jacobi_start: minratio in units/optimizer vs jacobi_start\n")
hjx <- show(hj, "jacobi_start"); print(hjx, row.names = FALSE)
cat("\nharm white_start: summary\n")
hwx <- show(hw, "white_start")
cat("cand minratio quantiles:\n"); print(quantile(hwx$cand_minratio, c(0, .1, .25, .5, .75, .9, 1), na.rm = TRUE))
cat("cur minratio quantiles:\n"); print(quantile(hwx$cur_minratio, c(0, .1, .25, .5, .75, .9, 1), na.rm = TRUE))
cat("harm white: cur minratio < 3 (within a factor 3 of the floor):", sum(hwx$cur_minratio < 3, na.rm = TRUE),
    "; cand minratio > 1/3:", sum(hwx$cand_minratio > 1/3, na.rm = TRUE),
    "; both (coin-flip band):", sum(hwx$cur_minratio < 3 & hwx$cand_minratio > 1/3, na.rm = TRUE), "\n")
cat("harm jacobi: both in coin-flip band:", sum(hjx$cur_minratio < 3 & hjx$cand_minratio > 1/3, na.rm = TRUE), "\n")
cat("harm white by source:\n"); print(sort(table(sub("#.*", "", hwx$id)), decreasing = TRUE))
cat("harm jacobi by source:\n"); print(sort(table(sub("#.*", "", hjx$id)), decreasing = TRUE))
# below-floor margin for the 228
cat("\n228: units/optimizer minratio among the below set: quantiles\n")
print(quantile(curmr[cur], c(0, .1, .25, .5, .75, .9, 1), na.rm = TRUE))
cat("228 with cur minratio in (1/3, 1]:", sum(cur & curmr > 1/3, na.rm = TRUE), "\n")
saveRDS(list(st = st, mr = mr, hj = ids[hj], hw = ids[hw], cur = ids[cur],
             every = ids[every]), "dev/dcond-rev-counts.rds")
writeLines(c(ids[hj]), "dev/dcond-rev-harm-jacobi.txt")
writeLines(c(ids[hw]), "dev/dcond-rev-harm-white.txt")
cat("DONE\n")
