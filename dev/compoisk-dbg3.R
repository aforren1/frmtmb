# Lane compoisk: accuracy-table points whose mean-form value is NaN on
# one arm and not the other.
wt <- "C:/Users/adf44/source/r/frmtmb-wt-compoisk"
a <- readRDS(file.path(wt, "dev/compoisk-out/acc-after.rds"))
b <- readRDS(file.path(wt, "dev/compoisk-out/acc-before.rds"))
k <- which(is.na(a$m_lpmf) != is.na(b$m_lpmf) | is.na(a$m_lS) != is.na(b$m_lS))
print(cbind(a[k, c("i", "mu", "nu", "m_lpmf", "m_lF", "m_lS")], before = b$m_lpmf[k]))
