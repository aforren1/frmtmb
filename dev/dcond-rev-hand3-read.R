# Reviewer re-check 2: print the saved hand check of se-check#8 (its
# console output was captured by the test).
options(width = 200)
x <- readRDS("dev/dcond-rev-hand3-test-se-check.rds")
for (id in names(x)) { print(x[[id]], row.names = FALSE)
  o <- x[[id]]; cat(id, "package-rule right", sum(o$lam_ok, na.rm = TRUE), "/", nrow(o),
                    " natural-step right", sum(o$nat_ok, na.rm = TRUE), "/", nrow(o), "\n") }
