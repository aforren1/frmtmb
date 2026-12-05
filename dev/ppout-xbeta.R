# Lane ppout: betareg's pxbeta() and qxbeta() bodies, and frmtmb's xbeta
# density, to see whether the xbeta CDF has a closed form
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
print(betareg::pxbeta)
print(betareg::qxbeta)
print(frmtmb:::fam_xbeta)
