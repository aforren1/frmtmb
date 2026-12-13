# Two-component bivariate normal mixture, shared spherical covariance.
case <- list(
  id = "c-ext-lat-mvn-eii",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.latent/man/mixture_mvn.Rd example, second fit:",
    "mixture_mvn(K = 2, D = 2, model = 'EII'); varied: seed 3 and 50 + 50",
    "rows around 0 and 3"),
  mechanism = "none",
  family_group = "latent",
  extension = "frmtmb.latent",
  re = "none",
  method = "ML",
  packages = "frmtmb.latent",
  seed = 3L,
  data = function(seed) {
    set.seed(seed)
    Y <- rbind(matrix(rnorm(100, 0), ncol = 2),
               matrix(rnorm(100, 3), ncol = 2))
    dd <- data.frame(row = seq_len(nrow(Y)))
    dd$Y <- Y
    dd
  },
  fit = function(d, ...) frm(bf(Y ~ 1),
                             family = mixture_mvn(K = 2, D = 2, model = "EII"),
                             data = d, ...),
  ulp = function(d, k) {
    if (k == 0) return(d)
    d$Y <- d$Y * (1 + 2e-15 * k)
    d
  },
  ref = list(
    # The components are exchangeable: two labelings of one value. The
    # fit put component 1 at the low cluster; these boxes keep route A's
    # starts on that labeling, so its SEs are the same parameters'.
    box = list("beta:mu1d1_(Intercept)" = c(-1.4, 1.4),
               "beta:mu1d2_(Intercept)" = c(-1.4, 1.4),
               "beta:mu2d1_(Intercept)" = c(1.6, 4.5),
               "beta:mu2d2_(Intercept)" = c(1.6, 4.5)),
    # mclust's EII model is the same likelihood (one spherical variance
    # shared by both components, a free weight, no constant).
    # mclust::meEII() from a k-means partition and from 10 random
    # partitions, the best kept (me() would need mclust attached).
    indep = function(d) {
      Y <- d$Y
      set.seed(1)
      zs <- list(mclust::unmap(stats::kmeans(Y, 2, nstart = 10)$cluster))
      set.seed(1)
      for (r in 1:10) zs[[r + 1]] <- mclust::unmap(sample(1:2, nrow(Y), TRUE))
      ll <- vapply(zs, function(z) {
        m <- mclust::meEII(Y, z = z,
                          control = mclust::emControl(tol = c(1e-12, 1e-12)))
        if (is.null(m$loglik) || !is.finite(m$loglik)) -Inf else m$loglik
      }, 0)
      list(nll = -max(ll),
           how = paste("mclust", utils::packageVersion("mclust"),
                       "meEII(), 11 starts"))
    }
  )
)
