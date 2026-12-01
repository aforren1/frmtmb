# Dump gratia 0.12.1's simultaneous-interval code path, read-only.
.libPaths("C:/Users/adf44/AppData/Local/R/win-library/4.6")
ns <- asNamespace("gratia")
cat("gratia", as.character(packageVersion("gratia")), "\n")
fns <- c("confint.gam", "add_smooth_intervals", "smooth_uncertainty_design",
         "simultaneous_intervals", "smooth_estimates.gam")
for (f in fns) {
  cat("\n=====", f, "=====\n")
  if (exists(f, envir = ns, inherits = FALSE)) print(get(f, envir = ns)) else cat("MISSING\n")
}
cat("\n===== names matching simult|uncertainty_design|sim_interval =====\n")
print(grep("simult|uncertainty_design|sim_interval|crit", ls(ns, all.names = TRUE), value = TRUE))
