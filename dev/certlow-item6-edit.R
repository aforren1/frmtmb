f <- "R/se-check.R"
x <- paste(readLines(f), collapse = "\n")
old <- '  if (any(!bnd & !quiet)) {
    re_check_act(act, latres_par_text(fit, se_lost_message(fit,
                                                           lost[!bnd &
                                                                  !quiet])),
                 cert = "lost_se", pars = names(lost)[!bnd & !quiet])
  }'
new <- '  rest <- !bnd & !quiet
  # a direction the curvature does not determine is the flat test\'s
  # verdict, whichever check measured it: the same ridge read
  # "undetermined" from the flat test and "se" from here by how flat it
  # was (a poisson ray at 1e-3 and at 1e-4)
  flat <- rest & lost == "flat"
  if (any(rest & !flat)) {
    re_check_act(act, latres_par_text(fit, se_lost_message(fit,
                                                           lost[rest &
                                                                  !flat])),
                 cert = "lost_se", pars = names(lost)[rest & !flat])
  }
  if (any(flat)) {
    re_check_act(act, latres_par_text(fit, se_lost_message(fit,
                                                           lost[flat])),
                 cert = "lost_flat", pars = names(lost)[flat])
  }'
stopifnot(grepl(old, x, fixed = TRUE))
x <- sub(old, new, x, fixed = TRUE)
writeLines(x, f)
g <- "R/cert.R"
y <- paste(readLines(g), collapse = "\n")
old2 <- '    r("separation_held", "undetermined", "warning"),
    r("flat", "undetermined", "warning"))'
new2 <- '    r("separation_held", "undetermined", "warning"),
    # a standard error the standard-error check lost because the
    # curvature along its direction is flat (se_report())
    r("lost_flat", "undetermined", "warning"),
    r("flat", "undetermined", "warning"))'
stopifnot(grepl(old2, y, fixed = TRUE))
writeLines(sub(old2, new2, y, fixed = TRUE), g)
h <- "R/conditions.R"
z <- paste(readLines(h), collapse = "\n")
old3 <- "#'   \\item{undetermined}{`gp_basis_undetermined`, `nl_limit`, `nl_flat`,
#'     `separation_held`, `flat`.}"
new3 <- "#'   \\item{undetermined}{`gp_basis_undetermined`, `nl_limit`, `nl_flat`,
#'     `separation_held`, `lost_flat`, `flat`.}"
stopifnot(grepl(old3, z, fixed = TRUE))
writeLines(sub(old3, new3, z, fixed = TRUE), h)
cat("ok\n")
