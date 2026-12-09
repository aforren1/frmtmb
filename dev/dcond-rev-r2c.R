# Reviewer re-check 2: for the "flat" directions with a large repeating
# eigenvalue (dev/dcond-rev-r2.rds), is the system's status "resolved"
# only because of them, and would the headline counts move if they were
# "below"?
options(width = 200)
S <- readRDS("dev/dcond-rev-r2.rds")
S <- S[S$rel > 1e-3, ]
fs <- sort(Sys.glob("dev/dcond-out/harvest2/*.rds"))
rows <- list()
for (f in fs) { h <- readRDS(f); for (id in intersect(names(h$rows), unique(S$id))) {
  r <- h$rows[[id]]; rows[[id]] <- data.frame(id = id, system = r$system, nbelow = r$nbelow,
                                              built = r$built, finite = r$finite, same_as = r$same_as) } }
R <- do.call(rbind, rows)
key <- unique(S[, c("id", "system")])
m <- merge(key, R, by = c("id", "system"), all.x = TRUE)
cat("systems holding such a flat direction:", nrow(m), "; of these with nbelow == 0 (status resolved):",
    sum(m$nbelow == 0, na.rm = TRUE), "\n")
print(m[m$nbelow == 0 & !is.na(m$nbelow), ], row.names = FALSE)
# copies (same_as) inherit: list systems copying a flipped one
fl <- m[m$nbelow == 0 & !is.na(m$nbelow), ]
cp <- R[!is.na(R$same_as) & paste(R$id, R$same_as) %in% paste(fl$id, fl$system), ]
cat("systems that copy one of them:\n"); print(cp, row.names = FALSE)
cat("fits where units or optimizer would flip resolved -> below:",
    length(unique(c(fl$id[fl$system %in% c("units", "optimizer")],
                    cp$id[cp$system %in% c("units", "optimizer")]))), "\n")
cat("fits where jacobi_start or white_start would flip:",
    length(unique(c(fl$id[fl$system %in% c("jacobi_start", "white_start")],
                    cp$id[cp$system %in% c("jacobi_start", "white_start")]))), "\n")
cat("DONE\n")
