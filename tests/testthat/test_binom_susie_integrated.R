test_that("integrated logit likelihood agrees with numerical integration", {
  y <- c(0L, 1L, 4L, 8L)
  m <- c(1L, 8L, 9L, 10L)
  eta <- c(-1, -2, 0, 1)
  z <- binomial_marginal_terms(y, m, eta, .7, 24L)
  exact <- vapply(seq_along(y), function(i) {
    log(integrate(function(e) dnorm(e) *
      dbinom(y[i], m[i], plogis(eta[i] + sqrt(.7)*e)), -Inf, Inf,
      rel.tol=1e-11)$value)
  }, numeric(1))
  expect_equal(z$loglik, exact, tolerance=1e-8)
  boundary <- binomial_marginal_terms(y, m, eta, 0)
  expect_equal(boundary$loglik, dbinom(y,m,plogis(eta),log=TRUE), tolerance=1e-10)
  expect_equal(boundary$score, y - m*plogis(eta), tolerance=1e-10)
  expect_equal(boundary$information, m*plogis(eta)*plogis(-eta), tolerance=1e-10)
  # Check both derivatives against the integrated likelihood, including
  # rows using the conditional logit variance identity in the C++ code.
  h <- 1e-4
  plus <- binomial_marginal_terms(y, m, eta+h, .7, 24L)
  minus <- binomial_marginal_terms(y, m, eta-h, .7, 24L)
  expect_equal(z$score, (plus$loglik-minus$loglik)/(2*h), tolerance=1e-6)
  expect_equal(z$information, (minus$score-plus$score)/(2*h), tolerance=1e-6)
})

test_that("a fixed zero-variance sweep reproduces the weighted Gaussian update", {
  X <- cbind(c(-1,-1,1,1), c(-1,1,-1,1))
  y <- c(2,4,6,8)
  scale <- var(log((y+.5)/(10-y+.5)))
  one <- suppressWarnings(binom_susie_integrated(X,y,10,L=1,
    intercept=FALSE,standardize=FALSE,residual_variance=0,
    estimate_residual_variance=FALSE,estimate_prior_variance=FALSE,
    scaled_prior_variance=.2/scale,max_iter=1))
  expect_false(one$converged)
  expect_equal(as.numeric(one$alpha),plogis(c(1.6,-1.6)),tolerance=1e-12)
  expect_equal(as.numeric(one$mu),c(8,4)/15,tolerance=1e-12)
})

test_that("integrated single effects support integer dosages, zero totals and zero variance", {
  set.seed(711)
  X <- matrix(as.integer(rbinom(160*9, 2, .28)), ncol=9L)
  colnames(X) <- paste0("S", 1:9)
  m <- c(0L, rep(10L, 159))
  y <- as.integer(rbinom(160, m, plogis(-1 + 1.2 * X[,2])))
  fit <- binom_susie_integrated(X, y, m, L=1L, residual_variance=0,
      estimate_residual_variance=FALSE, quadrature_order=12L)
  expect_s3_class(fit, "integrated_susie")
  expect_true(fit$converged)
  expect_equal(fit$sigma2, 0)
  expect_equal(fit$sample_index, 2:160)
  expect_equal(which.max(unname(fit$pip)), 2L)
  expect_equal(unname(fit$pip), unname(susie_get_pip(fit)))
  expect_equal(predict(fit, newx=X[-1,]), predict(fit), tolerance=1e-8)
  expect_equal(predict(fit), plogis(predict(fit,type="link")), tolerance=1e-8)
  expect_equal(predict(fit,type="coefficients"), coef(fit))
  expect_equal(fit$objective, susie_get_objective(fit, FALSE))
  expect_null(fit$elbo)
  expect_error(binom_susie_integrated(X, y, m, residual_variance=-.1))
  expect_error(binom_susie_integrated(X, y, m, quadrature_order=1))
  expect_error(binom_susie_integrated(X, as.integer(y>3), 1), "Fix residual")
  fit2 <- binom_susie_integrated(X[-1,], y[-1], 10L, L=1L, prior_weights=c(0, rep(1,8)))
  expect_equal(unname(fit2$pip[1]), 0)
  expect_true(is.finite(fit2$sigma2) && fit2$sigma2>=0)
  expect_equal(predict(fit2,newx=X[-1,]),fit2$fitted,tolerance=1e-8)
  expect_true(is.list(summary(fit2)))
})
