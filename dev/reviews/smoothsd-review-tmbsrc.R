f <- get("MakeADFun", asNamespace("TMB")); b <- deparse(f)
i <- grep("parList <-", b); cat(b[i:(i+3)], sep="\n")
cat(grep("last.par.best|value.best", b, value = TRUE), sep="\n")
