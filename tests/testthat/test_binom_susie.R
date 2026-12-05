context("Binomial SuSiE")

test_that("binomial Gaussian updates optimize the stated local objective", {
  rule <- binomial_quadrature(40)
  count <- c(0, 1, 7, 20, 0)
  total <- c(20, 2, 12, 20, 0)
  prior_mean <- c(-2, 0, 1, 3, -1)
  sigma2 <- 0.7
  local <- binomial_gaussian(count, total, prior_mean, sigma2,
                             prior_mean, rep(sigma2, 5), rule)
  expect_equal(local$mean[5], prior_mean[5], tolerance = 1e-8)
  expect_equal(local$variance[5], sigma2, tolerance = 1e-8)
  expect_true(all(local$variance > 0 & local$variance <= sigma2 * (1 + 1e-8)))

  # Independent integration and optimization, rather than the production
  # quadrature rule or its derivatives, check the objective and both moments.
  for (i in 1:4) {
    objective <- function(theta) {
      m <- theta[1]
      v <- exp(theta[2])
      expected_softplus <- integrate(function(z) {
        eta <- m + sqrt(v) * z
        (pmax(eta, 0) + log1p(exp(-abs(eta)))) * dnorm(z)
      }, -Inf, Inf, rel.tol = 1e-10)$value
      total[i] * expected_softplus - count[i] * m +
        ((m - prior_mean[i])^2 + v) / (2 * sigma2) - log(v) / 2
    }
    reference <- optim(c(prior_mean[i], log(sigma2)), objective,
                       method = "BFGS", control = list(reltol = 1e-12))
    expect_equal(local$mean[i], reference$par[1], tolerance = 2e-5)
    expect_equal(local$variance[i], exp(reference$par[2]), tolerance = 2e-5)
  }
})

test_that("binomial Gaussian updates handle large totals and extreme logits", {
  prior <- c(-30, 30, -8, 8)
  local <- binomial_gaussian(c(0, 100000, 1, 99999), rep(100000, 4),
                             prior, 2, prior, rep(0.1, 4),
                             binomial_quadrature(40))
  expect_true(all(is.finite(local$mean)))
  expect_true(all(is.finite(local$variance) & local$variance > 0))
  expect_equal(local$mean[1:2], -rev(local$mean[1:2]), tolerance = 1e-6)
  expect_equal(local$mean[3:4], -rev(local$mean[3:4]), tolerance = 1e-6)
})

test_that("splicing fits recover effects and expose interpretable predictions", {
  set.seed(18)
  X <- matrix(rbinom(160 * 12, 2, 0.35), 160, 12)
  colnames(X) <- paste0("snp", 1:12)
  total <- sample(30:70, 160, replace = TRUE)
  count <- rbinom(160, total, plogis(-1 + 1.5 * X[, 3] + rnorm(160, sd = 0.4)))
  fit <- binom_susie(X, count, total, L = 2)
  expect_s3_class(fit, "binom_susie")
  expect_s3_class(fit, "susie")
  expect_true(fit$converged)
  expect_gt(fit$pip[3], 0.95)
  expect_true(any(vapply(fit$sets$cs, function(cs) 3 %in% cs, logical(1))))
  expect_equal(unname(rowSums(fit$alpha)), rep(1, 2))
  expect_true(all(diff(fit$elbo) >= -1e-6))
  expect_equal(predict(fit, X), unname(fit$fitted), tolerance = 1e-12)
  expect_equal(predict(fit, X, type = "link"),
               unname(drop(coef(fit)[1] + X %*% coef(fit)[-1])))
  expect_equal(predict(fit, type = "coefficients"), coef(fit))
  expect_true(all(fit$fitted > 0 & fit$fitted < 1))
  expect_true(all(fit$posterior_probability > 0 & fit$posterior_probability < 1))
  expect_equal(fit$fitted_counts, total * fit$fitted)
  expect_equal(fit$posterior_counts, total * fit$posterior_probability)
  expect_true(all(is.finite(susie_get_posterior_sd(fit))))
  expect_equal(susie_get_objective(fit), tail(fit$elbo, 1))

  # The returned probabilities are logistic-normal integrals, not logits or
  # the sigmoid evaluated at a posterior mean.
  posterior_probability <- integrate(function(z)
    plogis(fit$latent_mean[1] + sqrt(fit$latent_variance[1]) * z) * dnorm(z),
    -Inf, Inf)$value
  expect_equal(fit$posterior_probability[1], posterior_probability, tolerance = 1e-7)
  prediction <- integrate(function(z)
    plogis(fit$linear_predictor[1] + sqrt(fit$sigma2) * z) * dnorm(z),
    -Inf, Inf)$value
  expect_equal(fit$fitted[1], prediction, tolerance = 1e-7)
})

test_that("variance updates and the joint objective include all uncertainty", {
  set.seed(25)
  X <- matrix(rnorm(70 * 8), 70, 8)
  total <- rep(15, 70)
  count <- rbinom(70, total, plogis(0.3 + 0.5 * X[, 2] + rnorm(70)))
  fit <- binom_susie(X, count, total, L = 2, estimate_prior_variance = FALSE)
  design <- scale(X)
  single_mean <- design %*% t(fit$alpha * fit$mu)
  genetic_variance <- drop(design^2 %*% colSums(fit$alpha * fit$mu2)) -
    rowSums(single_mean^2)
  residual <- sum((fit$latent_mean - fit$linear_predictor)^2 +
                    fit$latent_variance + genetic_variance)
  expect_equal(fit$sigma2, residual / nrow(X), tolerance = 1e-10)

  # Compute KL(q(b_l,gamma_l) || p(b_l,gamma_l)) directly from the
  # categorical probabilities and conditional normal distributions.
  conditional_variance <- fit$mu2 - fit$mu^2
  kl <- sum(fit$alpha * (log(fit$alpha / rep(fit$pi, each = 2)) +
    (log(fit$V / conditional_variance) + fit$mu2 / fit$V - 1) / 2))
  terms <- binomial_normal_moments(fit$latent_mean, fit$latent_variance,
                                   binomial_quadrature(20))
  objective <- sum(lchoose(total, count) + count * fit$latent_mean -
                     total * terms$softplus) -
    nrow(X) / 2 * log(2 * pi * fit$sigma2) - residual / (2 * fit$sigma2) +
    sum(log(2 * pi * exp(1) * fit$latent_variance)) / 2 - kl
  expect_equal(tail(fit$elbo, 1), objective, tolerance = 1e-9)
  expect_equal(fit$V, rep(0.2 * fit$prior_scale, 2))
})

test_that("zero-total samples do not influence the fit", {
  set.seed(12)
  X <- matrix(rnorm(50 * 6), 50, 6)
  total <- c(0, rep(20, 49))
  count <- rbinom(50, total, plogis(X[, 1]))
  with_zero <- binom_susie(X, count, total, L = 1,
                          estimate_residual_variance = FALSE)
  without_zero <- binom_susie(X[-1, ], count[-1], total[-1], L = 1,
                             estimate_residual_variance = FALSE)
  expect_equal(with_zero$alpha, without_zero$alpha)
  expect_equal(with_zero$elbo, without_zero$elbo)
  expect_equal(with_zero$sample_index, 2:50)
  expect_length(predict(with_zero), 49)
  expect_length(predict(with_zero, X), 50)
})

test_that("sparse inputs, prior weights and null effects use SuSiE conventions", {
  set.seed(81)
  X <- matrix(rbinom(80 * 6, 2, 0.2), 80, 6)
  count <- rbinom(80, 30, plogis(X[, 2] - 1))
  weights <- c(0, 4, 1, 1, 1, 1)
  fit <- binom_susie(X, count, 30, L = 2, prior_weights = weights,
                     null_weight = 0.2, estimate_residual_variance = FALSE)
  sparse <- binom_susie(as(X, "dgCMatrix"), count, 30, L = 2,
                        prior_weights = weights, null_weight = 0.2,
                        estimate_residual_variance = FALSE)
  expect_equal(fit$pi, c(0.8 * weights / sum(weights), 0.2))
  expect_identical(unname(fit$pip[1]), 0)
  expect_equal(fit$alpha, sparse$alpha, tolerance = 1e-8)
  expect_equal(predict(fit, X), fit$fitted, tolerance = 1e-10)
  expect_equal(predict(sparse, as(X, "dgCMatrix")), sparse$fitted, tolerance = 1e-10)
  expect_equal(fit$sigma2, 0.5)
})

test_that("high-depth counts approach Gaussian regression on log-odds", {
  set.seed(10)
  X <- matrix(rnorm(100, mean = 2), ncol = 1)
  eta <- 0.4 * X[, 1] + rnorm(100, sd = 0.5)
  total <- rep(1e7, 100)
  count <- round(total * plogis(eta))
  for (standardize in c(TRUE, FALSE)) {
    fit <- binom_susie(X, count, total, L = 1, intercept = FALSE,
                       standardize = standardize, residual_variance = 0.25,
                       estimate_residual_variance = FALSE,
                       estimate_prior_variance = FALSE, tol = 1e-7)
    original_prior_variance <- fit$V / fit$X_column_scale_factors^2
    posterior_variance <- 1 / (sum(X^2) / 0.25 + 1 / original_prior_variance)
    posterior_mean <- posterior_variance * sum(X[, 1] * eta) / 0.25
    expect_equal(unname(coef(fit)[2]), posterior_mean, tolerance = 2e-5)
    expect_equal(unname(susie_get_posterior_sd(fit)^2),
                 posterior_variance, tolerance = 2e-5)
    expect_equal(coef(fit)[1], 0)
  }
})

test_that("invalid counts and unconverged fits are reported clearly", {
  set.seed(1)
  X <- matrix(rnorm(24), 8, 3)
  count <- c(0, 1, 2, 3, 4, 5, 9, 10)
  expect_error(binom_susie(X, count / 3, 10), "integers")
  expect_error(binom_susie(X, count, 9), "count <= total_count")
  expect_error(binom_susie(X, count, c(10, 10)), "length")
  expect_error(binom_susie(X, replace(count, 1, NA), 10), "finite")
  expect_error(binom_susie(X, rep(0, 8), 0), "two samples")
  expect_error(binom_susie(X, rep(0, 8), 10), "one success and one failure")
  expect_error(binom_susie(X, rep(10, 8), 10), "one success and one failure")
  expect_error(binom_susie(X, count, 10, residual_variance = 0), "positive")
  expect_error(binom_susie(X, count, 10, quadrature_order = 2), "three")
  expect_error(binom_susie(X, count, 10, prior_weights = c(-1, 1, 1)), "weights")
  expect_warning(fit <- binom_susie(X, count, 10, max_iter = 1), "did not converge")
  expect_false(fit$converged)
  expect_equal(fit$niter, 1)
  expect_error(binom_susie(X, count > 4, 1), "count must")
})

test_that("Bernoulli fits warn about variance identification", {
  set.seed(5)
  X <- matrix(rnorm(200), 40, 5)
  count <- rep(c(0, 1), 20)
  expect_warning(binom_susie(X, count, 1, tol = 1e-2), "weakly identified")
  expect_warning(binom_susie(X, count, 1, estimate_residual_variance = FALSE), NA)
})

test_that("EM variance updates keep the joint objective consistent", {
  set.seed(21)
  X <- matrix(rnorm(100 * 10), 100, 10)
  count <- rbinom(100, 40, plogis(-1 + X[, 3] + rnorm(100, sd = 0.5)))
  fit <- binom_susie(X, count, 40, L = 2, estimate_prior_method = "EM")
  expect_true(fit$converged)
  expect_true(all(diff(fit$elbo) >= -1e-6))
  conditional_variance <- fit$mu2 - fit$mu^2
  kl <- rowSums(fit$alpha * (log(fit$alpha / rep(fit$pi, each = 2)) +
    (log(fit$V / conditional_variance) + fit$mu2 / fit$V - 1) / 2))
  expect_equal(fit$KL, kl, tolerance = 1e-10)
})
