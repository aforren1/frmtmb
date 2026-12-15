# Sets the library path for an arm and prints the header every log needs.
# OLRE_ARM = "after" (default: the lane's library first) or "before"
# (rellib-r31 only, ahead of the user library).
olre_arm <- Sys.getenv("OLRE_ARM", "after")
.libPaths(c(if (identical(olre_arm, "after")) "C:/Users/adf44/source/r/wt-olre-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat(sprintf("arm: %s | frmtmb %s (%s) | RTMB %s | brms %s | R %s\n",
            olre_arm, packageVersion("frmtmb"),
            dirname(find.package("frmtmb")), packageVersion("RTMB"),
            tryCatch(as.character(packageVersion("brms")), error = function(e) "none"),
            getRversion()))
cat(sprintf("BLAS: %s | LAPACK: %s %s\n", extSoftVersion()[["BLAS"]], La_library(), La_version()))
local({
  ob <- file.path(R.home("bin"), "libopenblas.dll")
  cat(sprintf("R.home: %s | libopenblas.dll beside Rblas: %s\n", R.home(), file.exists(ob)))
  # Windows R reports no BLAS name, so an OpenBLAS copy is named from its
  # DLL: the config string it builds holds "OpenBLAS", then " 0.3.x "
  if (file.exists(ob)) {
    b <- readBin(ob, "raw", file.size(ob))
    b[b == as.raw(0)] <- as.raw(32)
    s <- rawToChar(b)
    m <- regmatches(s, regexpr("OpenBLAS.{0,12}? 0\\.[0-9]+\\.[0-9]+ ", s,
                               perl = TRUE, useBytes = TRUE))
    v <- regmatches(m, regexpr("0\\.[0-9]+\\.[0-9]+", m, useBytes = TRUE))
    cat(sprintf("BLAS in use: OpenBLAS %s at %s (md5 %s)\n",
                if (length(v)) v else "version not found", normalizePath(ob),
                unname(tools::md5sum(ob))))
  } else {
    cat(sprintf("BLAS in use: R's reference Rblas.dll at %s\n",
                normalizePath(file.path(R.home("bin"), "Rblas.dll"))))
  }
})
