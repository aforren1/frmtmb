# Latent class analysis, two classes over four binary items.
case <- list(
  id = "c-ext-lat-lca",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.latent/man/lca.Rd example: set.seed(1), n 300,",
    "class 2 w.p. 0.4, four items, bf(Y ~ 1), lca(K = 2)"),
  mechanism = "none",
  family_group = "latent",
  extension = "frmtmb.latent",
  re = "none",
  method = "ML",
  packages = "frmtmb.latent",
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    n <- 300
    cl <- rbinom(n, 1, 0.4) + 1
    pr <- rbind(c(0.85, 0.80, 0.75, 0.90), c(0.15, 0.20, 0.25, 0.10))
    Y <- matrix(0L, n, 4)
    for (j in 1:4) Y[, j] <- 1L + rbinom(n, 1, pr[cl, j])
    dd <- data.frame(x = rnorm(n))
    dd$Y <- Y
    dd
  },
  fit = function(d, ...) frm(bf(Y ~ 1), family = lca(K = 2), data = d, ...),
  # the model has no continuous column: the ulp perturbs the unused x, so
  # the draws repeat draw 0 and measure only that the fit is repeatable
  ulp = fc_ulp_col("x"),
  ref = list(
    # The classes are exchangeable: the likelihood has two labelings of
    # one value. The fit reached the one with every item's first logit
    # negative in class 1 and positive in class 2 (pi<j>_1 < 0 < pi<j>_2);
    # these boxes keep route A's starts on it, so its SEs are the same
    # parameters'.
    box = function(keys, p_fit) {
      i1 <- grep("^pi[0-9]+:pi[0-9]+_1$", keys)
      i2 <- grep("^pi[0-9]+:pi[0-9]+_2$", keys)
      c(stats::setNames(rep(list(c(-5, -0.2)), length(i1)), keys[i1]),
        stats::setNames(rep(list(c(0.2, 4)), length(i2)), keys[i2]))
    },
    # poLCA maximizes the same latent class likelihood (class shares
    # times products of item category probabilities, no constant) by EM;
    # 10 random starts at tol 1e-12.
    indep = function(d) {
      df <- data.frame(Y1 = d$Y[, 1], Y2 = d$Y[, 2], Y3 = d$Y[, 3],
                       Y4 = d$Y[, 4])
      set.seed(1)
      m <- poLCA::poLCA(cbind(Y1, Y2, Y3, Y4) ~ 1, data = df, nclass = 2,
                        nrep = 10, tol = 1e-12, maxiter = 20000,
                        verbose = FALSE, calc.se = FALSE)
      list(nll = -m$llik,
           how = paste("poLCA", utils::packageVersion("poLCA"),
                       "EM, 10 starts"))
    }
  )
)
