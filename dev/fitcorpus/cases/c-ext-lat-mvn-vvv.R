# Two-component bivariate normal mixture, unconstrained covariances.
case <- list(
  id = "c-ext-lat-mvn-vvv",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.latent/man/mixture_mvn.Rd example: set.seed(1),",
    "30 + 30 rows around 0 and 4, bf(Y ~ 1), mixture_mvn(K = 2, D = 2)"),
  mechanism = "none",
  family_group = "latent",
  extension = "frmtmb.latent",
  re = "none",
  method = "ML",
  packages = "frmtmb.latent",
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    Y <- rbind(matrix(rnorm(60, 0), ncol = 2),
               matrix(rnorm(60, 4), ncol = 2))
    dd <- data.frame(row = seq_len(nrow(Y)))
    dd$Y <- Y
    dd
  },
  fit = function(d, ...) frm(bf(Y ~ 1), family = mixture_mvn(K = 2, D = 2),
                             data = d, ...),
  # the response matrix carries the ulp
  ulp = function(d, k) {
    if (k == 0) return(d)
    d$Y <- d$Y * (1 + 2e-15 * k)
    d
  },
  ref = list(
    # The components are exchangeable: two labelings of one value. The
    # fit put component 1 at the low cluster; these boxes keep route A's
    # starts on that labeling, so its SEs are the same parameters'.
    box = list("beta:mu1d1_(Intercept)" = c(-1.5, 1.8),
               "beta:mu1d2_(Intercept)" = c(-1.5, 1.8),
               "beta:mu2d1_(Intercept)" = c(2.2, 5.5),
               "beta:mu2d2_(Intercept)" = c(2.2, 5.5)),
    # mclust's VVV model is the same mixture likelihood (two full
    # covariances, a free weight, no constant). mclust::meVVV() from a
    # k-means partition and from 10 random partitions, the best kept
    # (Mclust(), me() and hc() look their workers up by name and need
    # mclust attached).
    indep = function(d) {
      Y <- d$Y
      set.seed(1)
      zs <- list(mclust::unmap(stats::kmeans(Y, 2, nstart = 10)$cluster))
      set.seed(1)
      for (r in 1:10) zs[[r + 1]] <- mclust::unmap(sample(1:2, nrow(Y), TRUE))
      ll <- vapply(zs, function(z) {
        m <- mclust::meVVV(Y, z = z,
                          control = mclust::emControl(tol = c(1e-12, 1e-12)))
        if (is.null(m$loglik) || !is.finite(m$loglik)) -Inf else m$loglik
      }, 0)
      list(nll = -max(ll),
           how = paste("mclust", utils::packageVersion("mclust"),
                       "meVVV(), 11 starts"))
    }
  )
)
