undef $/; $_ = <STDIN>;
s/      out\$pars <- structure\(cert_flat_names\(fit\)\[hit\], outer = on\[hit\]\)/      # the directions, unit length at unit diagonal, in natural units
      out\$pars <- structure(cert_flat_names(fit)[hit], outer = on[hit],
                            null = Q \/ D)/;
s/#' held at their estimates in what predictions read \(sdr_sep_lost\(\),\n#' reason "flat"\), on an sdreport the fit already took and on every\n#' later one \(sdr_rescue\(\)\)\. Only the named parameters: the others keep\n#' theirs\./#' reason "flat", and the flat directions `N` join those a prediction\n#' must not move along (sdr_flat_lost()), on an sdreport the fit already\n#' took and on every later one (sdr_rescue()). Only the named parameters:\n#' the others keep theirs./;
s/cert_flat_lose <- function\(fit, outer\) \{/cert_flat_lose <- function(fit, outer, N = NULL) {/;
s/  fit\$cache\$se_flat_named <- unique\(c\(fit\$cache\$se_flat_named, outer\)\)\n/  fit\$cache\$se_flat_named <- unique(c(fit\$cache\$se_flat_named, outer))\n  fit\$cache\$se_flat_null <- cbind(fit\$cache\$se_flat_null, N)\n/;
s/    fit\$cache\$sdr <- sdr_sep_lost\(fit, fit\$cache\$sdr, outer, reason = "flat"\)/    fit\$cache\$sdr <- sdr_flat_lost(fit, fit\$cache\$sdr, outer,\n                                   fit\$cache\$se_flat_null)/;
s/#' verdict explained \(se_explained_pars\(\)\), and `named`, the parameters\n#' of the certificate's other records,/#' verdict explained (se_explained_pars()), and `named` with the\n#' certificate's records that cert_build() kept on the fit\n#' (`cache\$cert_named`): the parameters of its other records,/;
s/  nms <- c\(named, names\(an\$lost\),/  nms <- c(named, cache\$cert_named, names(an\$lost),/;
print;
