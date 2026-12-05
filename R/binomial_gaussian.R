# Gaussian variational approximation for a binomial observation.
#
# This is the binomial block of split variational inference in Denault,
# Xie and Stephens, "High dimensional regression methods for inhomogeneous
# Poisson processes via split-variational inference", Section 5, eqs. 32-33.
# It also follows the logistic-normal calculation in fsusieR::Binomial_fSuSiE.
# We write the objective directly from the likelihood and Gaussian prior;
# the displayed expansion of eq. 32 in the draft has typographical errors.

# Nodes and weights for expectations under a standard normal distribution.
#' @keywords internal
#' @noRd
binomial_quadrature <- function(order) {
  jacobi <- matrix(0, order, order)
  off_diagonal <- sqrt(seq_len(order - 1L))
  jacobi[cbind(seq_len(order - 1L), 2:order)] <- off_diagonal
  jacobi[cbind(2:order, seq_len(order - 1L))] <- off_diagonal
  rule <- eigen(jacobi, symmetric = TRUE)
  list(nodes = rule$values, weights = rule$vectors[1, ]^2)
}

# Expectations and derivatives of E[log(1 + exp(m + s Z))]. Using the
# standard deviation s, rather than the variance, makes this function convex.
#' @keywords internal
#' @noRd
binomial_normal_moments <- function(mean, variance, quadrature) {
  eta <- outer(sqrt(variance), quadrature$nodes) + mean
  probability <- plogis(eta)
  curvature <- probability * plogis(-eta)
  weights <- quadrature$weights
  nodes <- quadrature$nodes
  list(softplus = drop((pmax(eta, 0) + log1p(exp(-abs(eta)))) %*% weights),
       probability = drop(probability %*% weights),
       probability_z = drop(probability %*% (weights * nodes)),
       curvature = drop(curvature %*% weights),
       curvature_z = drop(curvature %*% (weights * nodes)),
       curvature_z2 = drop(curvature %*% (weights * nodes^2)))
}

# Maximize, independently for each sample,
#   count*m - total*E[softplus(m + s Z)]
#     - ((m - prior_mean)^2 + s^2)/(2*sigma2) + log(s).
# Positive quadrature weights preserve strict concavity in (m, s), s > 0.
# Newton steps and backtracking are vectorized over samples, with a separate
# step length for each sample. No empirical-logit fallback is used.
#' @keywords internal
#' @noRd
binomial_gaussian <- function(count, total_count, prior_mean, sigma2,
                              mean, variance, quadrature,
                              max_iter = 100L, tol = 1e-8) {
  sd <- sqrt(variance)
  for (iter in seq_len(max_iter)) {
    terms <- binomial_normal_moments(mean, sd^2, quadrature)
    gradient_mean <- total_count * terms$probability - count +
      (mean - prior_mean) / sigma2
    gradient_sd <- total_count * terms$probability_z + sd / sigma2 - 1 / sd
    score <- pmax(abs(gradient_mean) /
                    (1 + count + total_count * terms$probability +
                       abs(mean - prior_mean) / sigma2),
                  abs(gradient_sd) /
                    (1 + abs(total_count * terms$probability_z) +
                       sd / sigma2 + 1 / sd))
    active <- score > tol
    if (!any(active))
      return(list(mean = mean, variance = sd^2, moments = terms))

    h11 <- total_count * terms$curvature + 1 / sigma2
    h12 <- total_count * terms$curvature_z
    h22 <- total_count * terms$curvature_z2 + 1 / sigma2 + 1 / sd^2
    determinant <- h11 * h22 - h12^2
    step_mean <- (h22 * gradient_mean - h12 * gradient_sd) / determinant
    step_sd <- (h11 * gradient_sd - h12 * gradient_mean) / determinant
    step_mean[!active] <- step_sd[!active] <- 0
    decrease <- gradient_mean * step_mean + gradient_sd * step_sd
    objective <- total_count * terms$softplus - count * mean +
      ((mean - prior_mean)^2 + sd^2) / (2 * sigma2) - log(sd)
    step <- rep(1, length(count))

    # Keep s positive, then require an increase in each local lower bound.
    positive_step <- step_sd > 0
    step[positive_step] <- pmin(1, 0.99 * sd[positive_step] /
                                     step_sd[positive_step])
    for (backtrack in seq_len(50L)) {
      next_mean <- mean - step * step_mean
      next_sd <- sd - step * step_sd
      next_terms <- binomial_normal_moments(next_mean, next_sd^2, quadrature)
      next_objective <- total_count * next_terms$softplus - count * next_mean +
        ((next_mean - prior_mean)^2 + next_sd^2) / (2 * sigma2) - log(next_sd)
      retry <- active & (!is.finite(next_objective) |
        next_objective > objective - 1e-4 * step * decrease +
                          1e-12 * (1 + abs(objective)))
      if (!any(retry))
        break
      step[retry] <- step[retry] / 2
    }
    if (any(retry))
      stop("Binomial Gaussian update failed its line search.")
    mean <- next_mean
    sd <- next_sd
  }
  stop("Binomial Gaussian update did not converge.")
}
