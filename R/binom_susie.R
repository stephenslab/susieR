#' @title Binomial SuSiE for Splicing Counts
#'
#' @description Fits one splicing event using success counts and total read
#' counts, a logistic-normal observation model, and the SuSiE prior on genetic
#' effects. The Gaussian latent layer allows extra-binomial variation.
#'
#' @inheritParams susie
#' @param count Numeric vector of non-negative integer counts for the selected
#'   splice junction or inclusion event, one per row of \code{X}.
#' @param total_count Numeric vector of integer totals, or a single common total.
#'   Each total includes the corresponding \code{count}. Totals may be zero;
#'   these rows are omitted from fitting and recorded in \code{sample_index}.
#' @param scaled_prior_variance Initial prior variance relative to
#'   \code{max(var(empirical_logit), residual_variance)}, where
#'   \code{empirical_logit = log((count + 0.5)/(total_count - count + 0.5))}.
#'   A scalar or vector of length \code{L}. This reference scale is computed
#'   once, after removing zero-total rows. As in \code{susie}, the prior is on
#'   coefficients of the standardized design when \code{standardize = TRUE}.
#' @param residual_variance Positive initial (or fixed) variance of individual
#'   latent log-odds around the genetic mean. This is not binomial sampling
#'   variance. The default is 0.5 on the log-odds scale.
#' @param estimate_residual_variance Estimate latent residual variance using
#'   both latent and genetic posterior uncertainty. When all retained totals
#'   are one, fix this variance instead: it can be weakly identified.
#' @param residual_variance_lowerbound,residual_variance_upperbound Positive
#'   bounds for the estimated latent residual variance.
#' @param max_iter Maximum number of split variational iterations. Each
#'   iteration updates the latent Gaussian factors, makes one SuSiE IBSS
#'   sweep, and optionally updates the residual variance.
#' @param tol Positive convergence tolerance. Both the absolute change in the
#'   joint variational objective and the maximum relative change in latent
#'   moments, genetic mean, prior variances and residual variance must be
#'   smaller than this value; the change in \code{alpha} must also be smaller.
#' @param quadrature_order Number of Gauss-Hermite nodes (at least three).
#'   Increase this and check stability for very dispersed latent log-odds.
#'
#' @details For sample i the model is
#' \deqn{c_i \mid z_i \sim \mathrm{Binomial}(t_i,\mathrm{logit}^{-1}(z_i)),}
#' \deqn{z_i = a + x_i^T b + e_i,\quad e_i \sim N(0,\sigma^2),
#'       \quad b = \sum_{l=1}^L b_l.}
#' Each single-effect vector has one selected variable with a zero-mean normal
#' effect, as in \code{\link{susie}}. A zero prior variance can remove an effect.
#' The intercept is estimated as a point parameter. With centering, this is
#' the intercept for the centered design; \code{coef} maps it back to the
#' original design. No additional adjustment covariates are fitted.
#'
#' This implements the split variational idea in Denault, Xie and Stephens,
#' \emph{High dimensional regression methods for inhomogeneous Poisson
#' processes via split-variational inference}, Sections 2 and 5 (binomial
#' case, equations 32-33), also used in \code{fsusieR::Binomial_fSuSiE}.
#' Gaussian factors \eqn{q(z_i)=N(m_i,v_i)} are updated using quadrature.
#' Their means are then responses for Gaussian SuSiE with residual variance
#' fixed at \eqn{\sigma^2}. The variance update includes \eqn{v_i} and
#' \eqn{\mathrm{Var}_q(x_i^T b)}. The returned objective includes the SuSiE KL
#' terms and latent entropies, with the binomial expectation approximated by
#' quadrature; it is not the Gaussian working-response objective.
#'
#' The function fits one event against the other reads contributing to its
#' total. Separate fits for several junctions do not impose a joint
#' multinomial constraint. This version requires positive latent variance;
#' it does not fit the zero-variance logistic regression boundary exactly.
#'
#' @return An object of classes \code{binom_susie} and \code{susie}. The usual
#'   \code{alpha}, \code{mu}, \code{mu2}, \code{V}, \code{pip} and \code{sets}
#'   describe genetic effects on the latent log-odds scale. Use \code{coef}
#'   for effects per unit of the original \code{X}, and
#'   \code{\link{susie_get_posterior_sd}} for their posterior standard deviations.
#'   Other fields are:
#' \item{linear_predictor}{Posterior mean of the genetic log-odds, including
#'   the intercept, for retained samples.}
#' \item{latent_mean, latent_variance}{Mean and variance of each fitted
#'   Gaussian factor for sample-specific log-odds, conditional on its counts.}
#' \item{fitted}{Expected splicing probability for a new sample with the same
#'   design, integrating \eqn{N(0,\sigma^2)} heterogeneity at the posterior mean
#'   coefficients. Coefficient uncertainty is not integrated.}
#' \item{fitted_counts}{\code{total_count * fitted}.}
#' \item{posterior_probability}{\eqn{E_q[\mathrm{logit}^{-1}(z_i)]}, conditional
#'   on the observed counts. This generally differs from \code{fitted} and
#'   from \code{plogis(latent_mean)}.}
#' \item{posterior_counts}{\code{total_count * posterior_probability}; the
#'   posterior mean underlying expected count, not the observed count.}
#' \item{sigma2}{Latent residual variance on the log-odds scale.}
#' \item{lbf, lbf_variable}{Single-effect log Bayes factors for the final
#'   Gaussian working responses. These are not marginal binomial Bayes
#'   factors; the same distinction applies to the values in \code{summary}.}
#' \item{elbo}{Joint variational objective evaluated by quadrature, including
#'   the binomial constants and all prior/KL and entropy terms.}
#' \item{converged, niter}{Convergence status and number of outer iterations.}
#' \item{sample_index, count, total_count}{Retained input rows and their counts.
#'   All sample-level output vectors use this order.}
#' \item{prior_scale, quadrature_order}{Reference scale for prior variances
#'   and quadrature order used in the fit.}
#'
#' @seealso \code{\link{predict.binom_susie}}, \code{\link{susie_get_cs}}
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(120 * 20, 2, 0.3), 120, 20)
#' total_count <- rep(40, 120)
#' probability <- plogis(-1 + X[, 3] + rnorm(120, sd = 0.5))
#' count <- rbinom(120, total_count, probability)
#' fit <- binom_susie(X, count, total_count, L = 2)
#' head(fit$pip)
#' head(fit$posterior_probability)
#' @export
binom_susie <- function(X, count, total_count, L = min(10, ncol(X)),
                        scaled_prior_variance = 0.2,
                        residual_variance = 0.5,
                        prior_weights = NULL, null_weight = 0,
                        standardize = TRUE, intercept = TRUE,
                        estimate_residual_variance = TRUE,
                        estimate_prior_variance = TRUE,
                        estimate_prior_method = c("optim", "EM", "simple"),
                        check_null_threshold = 0, prior_tol = 1e-9,
                        residual_variance_lowerbound = 1e-6,
                        residual_variance_upperbound = Inf,
                        coverage = 0.95, min_abs_corr = 0.5,
                        max_iter = 200, tol = 1e-3, verbose = FALSE,
                        n_purity = "auto", quadrature_order = 20L) {
  estimate_prior_method <- match.arg(estimate_prior_method)
  if (!(is.matrix(X) && is.numeric(X)) && !inherits(X, "dgCMatrix"))
    stop("X must be a numeric matrix or a dgCMatrix.")
  if (nrow(X) < 2L || ncol(X) < 1L || any(!is.finite(X)))
    stop("X must have at least two rows, one column, and finite entries.")
  if (is.matrix(X))
    storage.mode(X) <- "double"
  if (!is.numeric(count) || !is.null(dim(count)) || length(count) != nrow(X) ||
      !is.numeric(total_count) || !is.null(dim(total_count)) ||
      !(length(total_count) %in% c(1L, nrow(X))))
    stop("count must have length nrow(X); total_count must have length 1 or nrow(X).")
  total_count <- rep(total_count, length.out = nrow(X))
  if (any(!is.finite(count)) || any(!is.finite(total_count)) ||
      any(count < 0 | count != floor(count)) ||
      any(total_count < 0 | total_count != floor(total_count)) ||
      any(count > total_count))
    stop("Counts and totals must be finite non-negative integers with count <= total_count.")
  for (value in list(standardize, intercept, estimate_residual_variance,
                    estimate_prior_variance, verbose))
    if (!is.logical(value) || length(value) != 1L || is.na(value))
      stop("Logical options must be TRUE or FALSE.")
  for (value in list(L, max_iter, quadrature_order))
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 1 || value != floor(value))
      stop("L, max_iter and quadrature_order must be positive integers.")
  if (quadrature_order < 3)
    stop("quadrature_order must be at least three.")
  for (value in list(residual_variance, residual_variance_lowerbound, tol))
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value <= 0)
      stop("residual_variance, its lower bound, and tol must be positive and finite.")
  if (!is.numeric(residual_variance_upperbound) ||
      length(residual_variance_upperbound) != 1L ||
      is.na(residual_variance_upperbound) ||
      residual_variance_upperbound < residual_variance_lowerbound ||
      residual_variance < residual_variance_lowerbound ||
      residual_variance > residual_variance_upperbound)
    stop("residual_variance must lie within its lower and upper bounds.")
  if (!is.null(prior_weights) &&
      (!is.numeric(prior_weights) || length(prior_weights) != ncol(X) ||
       any(!is.finite(prior_weights)) || any(prior_weights < 0) ||
       sum(prior_weights) <= 0))
    stop("prior_weights must be finite non-negative weights of length ncol(X).")
  if (!is.null(prior_weights))
    prior_weights <- prior_weights / sum(prior_weights)

  # A zero-total row has likelihood one. Removing it avoids introducing an
  # artificial mean-field penalty from a latent variable with no observations.
  sample_index <- which(total_count > 0)
  if (length(sample_index) < 2L)
    stop("At least two samples must have positive total_count.")
  X <- X[sample_index, , drop = FALSE]
  count <- count[sample_index]
  total_count <- total_count[sample_index]
  if (intercept && (all(count == 0) || all(count == total_count)))
    stop("At least one success and one failure are needed across retained samples.")
  if (estimate_residual_variance && all(total_count == 1))
    warning("Latent residual variance is weakly identified with Bernoulli data; ",
            "consider estimate_residual_variance = FALSE.", call. = FALSE)

  # Empirical logits are used only to initialize. The likelihood always uses
  # the original integer counts and totals, without adding pseudo-counts.
  latent_mean <- log((count + 0.5) / (total_count - count + 0.5))
  latent_variance <- 1 / (1 / residual_variance + total_count / 4)
  prior_scale <- max(var(latent_mean), residual_variance)
  setup <- susie(X, latent_mean, L = L,
                 scaled_prior_variance = scaled_prior_variance,
                 residual_variance = residual_variance,
                 prior_weights = prior_weights, null_weight = null_weight,
                 standardize = standardize, intercept = intercept,
                 estimate_residual_variance = FALSE,
                 estimate_prior_variance = estimate_prior_variance,
                 estimate_prior_method = estimate_prior_method,
                 check_null_threshold = check_null_threshold,
                 prior_tol = prior_tol, coverage = coverage,
                 min_abs_corr = min_abs_corr, n_purity = n_purity,
                 max_iter = max_iter, tol = tol, init_only = TRUE)
  data <- setup$data
  params <- setup$params
  # The joint KL requires the supplied prior, including exact zero weights.
  params$exact_prior_weights <- TRUE
  fit <- ibss_initialize(data, params)
  fit$V <- rep(scaled_prior_variance, length.out = nrow(fit$alpha)) * prior_scale
  quadrature <- binomial_quadrature(quadrature_order)
  genetic_mean <- get_fitted(data, params, fit)
  elbo <- numeric(max_iter)

  for (iter in seq_len(max_iter)) {
    previous <- c(latent_mean, latent_variance, genetic_mean, fit$sigma2, fit$V)
    previous_alpha <- fit$alpha

    # 1. Binomial block: infer each individual's latent log-odds.
    latent <- binomial_gaussian(count, total_count, genetic_mean, fit$sigma2,
                                latent_mean, latent_variance, quadrature)
    latent_mean <- latent$mean
    latent_variance <- latent$variance

    # 2. Gaussian block: reuse SuSiE's IBSS sweep. Center but never scale the
    # latent response; sigma2 is a variance on the original log-odds scale.
    data$mean_y <- if (intercept) mean(latent_mean) else 0
    data$y <- latent_mean - data$mean_y
    fit <- ibss_fit(data, params, fit)
    genetic_mean <- get_fitted(data, params, fit)

    # Recompute KL at the current prior. In particular, the EM prior update
    # changes V after computing the conditional Gaussian posterior.
    for (l in seq_len(nrow(fit$alpha))) {
      included <- fit$alpha[l, ] > 0
      fit$KL[l] <- sum(fit$alpha[l, included] *
                        log(fit$alpha[l, included] / fit$pi[included]))
      if (fit$V[l] > 0) {
        informative <- included & fit$predictor_weights > 0
        post_variance <- fit$mu2[l, informative] - fit$mu[l, informative]^2
        fit$KL[l] <- fit$KL[l] + sum(fit$alpha[l, informative] *
          (log(fit$V[l] / post_variance) +
             fit$mu2[l, informative] / fit$V[l] - 1)) / 2
      }
    }

    # 3. Variance M-step. get_ER2 includes the uncertainty in X b;
    # sum(latent_variance) supplies the uncertainty in the latent response.
    expected_residual <- get_ER2(data, fit) + sum(latent_variance)
    if (estimate_residual_variance)
      fit$sigma2 <- min(residual_variance_upperbound,
                        max(residual_variance_lowerbound,
                            expected_residual / length(count)))

    # Full joint objective, not the ELBO for the Gaussian working response.
    expected_loglik <- sum(lchoose(total_count, count) + count * latent_mean -
                            total_count * latent$moments$softplus)
    elbo[iter] <- expected_loglik - length(count) / 2 * log(2 * pi * fit$sigma2) -
      expected_residual / (2 * fit$sigma2) +
      sum(log(2 * pi * exp(1) * latent_variance)) / 2 - sum(fit$KL)
    current <- c(latent_mean, latent_variance, genetic_mean, fit$sigma2, fit$V)
    change <- max(abs(current - previous) / (1 + abs(previous)),
                  abs(fit$alpha - previous_alpha))
    if (verbose)
      message(sprintf("iter %d: objective = %.6f, sigma2 = %.4f, change = %.3g",
                      iter, elbo[iter], fit$sigma2, change))
    if (iter > 1L && elbo[iter] - elbo[iter - 1L] < -1e-6)
      warning("Binomial variational objective decreased; inspect elbo.", call. = FALSE)
    if (iter > 1L && abs(elbo[iter] - elbo[iter - 1L]) < tol && change < tol) {
      fit$converged <- TRUE
      break
    }
  }
  if (!fit$converged)
    warning("binom_susie did not converge in ", max_iter, " iterations.", call. = FALSE)

  fit$elbo <- elbo[seq_len(iter)]
  fit <- ibss_finalize(data, params, fit, iter = iter)
  fit$linear_predictor <- fit$fitted
  fit$latent_mean <- latent_mean
  fit$latent_variance <- latent_variance
  fit$fitted <- binomial_normal_moments(fit$linear_predictor,
                                       rep(fit$sigma2, length(count)),
                                       quadrature)$probability
  fit$posterior_probability <- latent$moments$probability
  fit$fitted_counts <- total_count * fit$fitted
  fit$posterior_counts <- total_count * fit$posterior_probability
  fit$sample_index <- sample_index
  fit$count <- count
  fit$total_count <- total_count
  fit$prior_scale <- prior_scale
  fit$quadrature_order <- quadrature_order
  fit$family <- "binomial"
  class(fit) <- c("binom_susie", "susie")
  fit
}

#' @title Predict Splicing Probabilities from Binomial SuSiE
#' @param object A fitted \code{\link{binom_susie}} model.
#' @param newx New numeric design matrix with the same columns, in the same
#'   order, as the original \code{X}. If omitted, use retained fitting samples.
#' @param type \code{"response"} gives splicing probabilities, integrating
#'   latent residual variation at the posterior mean coefficients;
#'   \code{"link"} gives genetic log-odds; \code{"coefficients"} calls
#'   \code{coef}. These predictions do not condition on observed counts.
#' @param \dots Additional arguments, currently unused.
#' @return A numeric vector. Response predictions integrate individual
#'   heterogeneity, but not uncertainty in coefficients or hyperparameters.
#' @export
predict.binom_susie <- function(object, newx = NULL,
                                type = c("response", "link", "coefficients"), ...) {
  type <- match.arg(type)
  if (type == "coefficients") {
    if (!is.null(newx))
      stop("Do not supply newx when predicting coefficients.")
    return(coef(object))
  }
  if (is.null(newx))
    return(if (type == "link") object$linear_predictor else object$fitted)
  beta <- coef(object)[-1L]
  if (object$null_index > 0)
    beta <- beta[-object$null_index]
  if ((!(is.matrix(newx) && is.numeric(newx)) && !inherits(newx, "dgCMatrix")) ||
      ncol(newx) != length(beta) || any(!is.finite(newx)))
    stop("newx must be finite and have the same number of columns as the original X.")
  eta <- as.numeric(object$intercept + newx %*% beta)
  if (type == "link")
    return(eta)
  binomial_normal_moments(eta, rep(object$sigma2, length(eta)),
                          binomial_quadrature(object$quadrature_order))$probability
}
