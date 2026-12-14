# Integrated observation likelihood with a local Gaussian approximation for
# effect uncertainty. This is an experimental IRLS/IBSS approximation, not
# the joint split bound or exact Bayesian integration over all coefficients.
.integrated_rule <- function(k) {
  stopifnot(length(k)==1,k==as.integer(k),k>=5,k<=60)
  J <- matrix(0,k,k); J[cbind(2:k,seq_len(k-1))] <- sqrt(seq_len(k-1))
  node <- eigen(J+t(J),symmetric=TRUE,only.values=TRUE)$values
  prev <- 1; cur <- node
  for(j in 2:(k-1)){
    nex <- (node*cur-sqrt(j-1)*prev)/sqrt(j);prev <- cur;cur <- nex
  }
  weight <- 1/(k*cur^2)
  list(nodes=node,weights=weight/sum(weight))
}
.integrated_counts <- function(count,total_count,eta,sigma2) {
  n <- length(count)
  stopifnot(is.numeric(sigma2),is.null(dim(sigma2)))
  stopifnot(is.numeric(count),is.numeric(total_count),is.numeric(eta),is.null(dim(count)),
            is.null(dim(total_count)),is.null(dim(eta)),n>0,
            length(total_count)%in%c(1,n),length(eta)%in%c(1,n),length(sigma2)==1,
            all(is.finite(c(count,total_count,eta,sigma2))),sigma2>=0,
            all(count>=0),all(count==floor(count)),all(total_count==floor(total_count)),
            all(count<=total_count))
}
binomial_marginal_terms <- function(count,total_count,eta,sigma2,quadrature_order=16L) {
  .integrated_counts(count,total_count,eta,sigma2)
  q <- .integrated_rule(quadrature_order)
  marginal_cpp(as.double(count),as.double(rep_len(total_count,length(count))),
               as.double(rep_len(eta,length(count))),
               sigma2,q$nodes,q$weights)
}
.integrated_prior <- function(p,w) {
  if(is.null(w)) return(rep(1/p,p))
  stopifnot(is.numeric(w),length(w)==p,all(is.finite(w)),all(w>=0),sum(w)>0,is.finite(sum(w)))
  w/sum(w)
}
binomial_ser_quadratic <- function(X,count,total_count,offset=0,sigma2=0,V=.1,
                                  prior_weights=NULL,quadrature_order=16L) {
  stopifnot(is.matrix(X),is.numeric(X),all(is.finite(X)),nrow(X)==length(count),
            ncol(X)>0,length(V)==1,is.finite(V),V>=0)
  a <- binomial_marginal_terms(count,total_count,offset,sigma2,quadrature_order)
  g <- drop(crossprod(X,a$score)); info <- drop(crossprod(X^2,a$information))
  prior <- .integrated_prior(ncol(X),prior_weights)
  var <- V/(1+V*info); mu <- var*g
  lbf <- (g*mu-log1p(V*info))/2
  h <- log(prior)+lbf; lb <- max(h)+log(sum(exp(h-max(h))))
  list(mu=mu,mu2=mu^2+var,lbf_variable=lbf,lbf=lb,alpha=exp(h-lb),score=g,information=info)
}

#' Binomial SuSiE with integrated Gaussian logit deviations
#'
#' @description Fits the logistic-normal model in \code{\link{binom_susie}}.
#' Marginalizes each sample's latent deviation before constructing a local
#' quadratic approximation and updating the single effects.
#' @inheritParams binom_susie
#' @param X Dense numeric matrix with samples in rows and variants in columns.
#'   Remove columns constant among retained samples.
#' @param standardize Divide each column by its root sum of squares divided
#'   by \eqn{\sqrt{n-1}}, after any centering. The prior uses this scale.
#'   \code{coef} reports effects in the original input units.
#' @param intercept Estimate the intercept and center the columns of \code{X}.
#'   If false, use zero intercept and leave the columns uncentered.
#' @param check_null_threshold Minimum improvement in the working log Bayes
#'   factor for an estimated prior variance to be retained instead of zero.
#' @param verbose Print the objective, logit SD and convergence diagnostic
#'   at each outer sweep.
#' @param residual_variance Nonnegative initial or fixed variance on the logit
#'   scale. To specify an SD of \eqn{s}, use \code{residual_variance=s^2}.
#' @param residual_variance_lowerbound,residual_variance_upperbound Finite
#'   bounds on the residual variance, including its starting value.
#' @param estimate_residual_variance Profile the variance using a second-order
#'   adjustment for genetic uncertainty. Fix the variance for binary totals.
#' @param estimate_prior_method Currently only \code{"optim"} is supported.
#' @param quadrature_order Number of adaptive Gauss-Hermite nodes from 5 to 60.
#' @param max_iter Maximum number of outer sweeps.
#' @param tol Tolerance for parameter, assignment and objective changes.
#' @param damping Initial fraction of the change in the fitted predictor used
#'   to recenter the quadratic, in (0,1]. Smaller values may reduce oscillations.
#' @details Conditional on the mean linear predictor, the row likelihood
#'   integrates the Gaussian logit deviation by adaptive quadrature.
#'   At zero variance it uses the ordinary binomial likelihood.
#'   The method retains the SuSiE single-effect approximation. It has no
#'   independent variational factor for the latent logits. Coefficients are
#'   updated using the local marginal score and observed information.
#'   The diagnostic objective can decrease and is not the split variational
#'   lower bound. Check convergence before interpreting results.
#' @return An \code{integrated_susie} object inheriting from \code{susie}.
#'   Fields include \code{pip}, \code{sets}, \code{converged}, \code{niter},
#'   \code{sample_index}, \code{sigma2}, and \code{objective}. The last is
#'   the approximate marginal objective trace. The \code{lbf} fields use
#'   the working quadratic. The latent logit moments and posterior
#'   probabilities condition on the counts at the fitted genetic predictor.
#'   \code{coef} uses input column units. \code{predict} integrates fresh
#'   logit deviations at posterior mean coefficients.
#' @examples
#' set.seed(11)
#' X <- matrix(rbinom(100 * 12, 2, 0.35), 100)
#' M <- sample(5:10, 100, TRUE)
#' y <- rbinom(100, M, plogis(-1 + 0.9 * X[, 1]))
#' fit <- binom_susie_integrated(X, y, M, L = 3)
#' c(fit$converged, sqrt(fit$sigma2), max(fit$pip))
#' @seealso \code{\link{binom_susie}}, \code{\link{susie_get_cs}}
#' @importFrom stats qlogis
#' @export
binom_susie_integrated <- function(X,count,total_count,L=min(10L,ncol(X)),
    scaled_prior_variance=.2,residual_variance=.5,prior_weights=NULL,
    standardize=TRUE,intercept=TRUE,estimate_residual_variance=TRUE,
    estimate_prior_variance=TRUE,estimate_prior_method="optim",
    check_null_threshold=0,prior_tol=1e-9,residual_variance_lowerbound=0,
    residual_variance_upperbound=9,coverage=.95,min_abs_corr=.5,
    max_iter=100L,tol=.001,n_purity="auto",quadrature_order=12L,
    verbose=FALSE,damping=1) {
  .integrated_counts(count,total_count,0,residual_variance)
  for (value in list(L, max_iter, tol, check_null_threshold, prior_tol, damping,
                     residual_variance_lowerbound, residual_variance_upperbound))
    stopifnot(is.numeric(value), length(value)==1L, is.finite(value))
  stopifnot(is.matrix(X),is.numeric(X),nrow(X)==length(count),all(is.finite(X)),
            ncol(X)>0,L>=1,L==as.integer(L),max_iter>=1,max_iter==as.integer(max_iter),
            is.finite(tol),tol>0,check_null_threshold>=0,prior_tol>=0,
            estimate_prior_method=="optim",damping>0,damping<=1,
            is.finite(residual_variance_upperbound),residual_variance_lowerbound>=0,
            residual_variance>=residual_variance_lowerbound,residual_variance<=residual_variance_upperbound)
  for(flag in list(intercept,standardize,estimate_prior_variance,estimate_residual_variance))
    stopifnot(is.logical(flag),length(flag)==1,!is.na(flag))
  total_count <- rep_len(total_count,nrow(X))
  keep <- which(total_count>0)
  X <- X[keep,,drop=FALSE]; y <- count[keep]; M <- total_count[keep]
  storage.mode(X) <- "double"
  storage.mode(y) <- storage.mode(M) <- "double"
  p <- ncol(X);n <- nrow(X);L <- min(p,L)
  stopifnot(n>=2,length(scaled_prior_variance)%in%c(1,L),
            all(is.finite(scaled_prior_variance)),all(scaled_prior_variance>=0))
  if(intercept && (!any(y>0)||!any(y<M))) stop("No finite intercept")
  if(estimate_residual_variance && all(M==1)) stop("Fix residual_variance for Bernoulli observations")
  prior <- .integrated_prior(p,prior_weights)
  xm <- if(intercept) colMeans(X) else numeric(p)
  X <- sweep(X,2,xm,"-")
  xs <- sqrt(colSums(X*X)/(n-1))
  if(any(xs<=0))stop("Remove constant columns after dropping zero totals")
  if(standardize) X <- sweep(X,2,xs,"/") else xs[] <- 1
  q <- .integrated_rule(quadrature_order)
  terms <- function(eta,tau) marginal_cpp(y,M,eta,tau,q$nodes,q$weights)
  scale <- max(var(log((y+.5)/(M-y+.5))),residual_variance)
  init <- rep_len(scaled_prior_variance,L)*scale
  a <- if(intercept) qlogis(sum(y)/sum(M)) else 0
  tau <- residual_variance
  z <- list(eta=rep(a,n),var=numeric(n),intercept=a,pred=matrix(0,n,L),
            alpha=matrix(prior,p,L),V=init)
  ref <- z$eta
  converged <- FALSE; obj <- numeric(max_iter); history <- numeric(max_iter)
  step <- damping
  for(it in seq_len(max_iter)){
    u <- terms(ref,tau)
    now <- sweep_cpp(X,ref,u$score,u$information,z$intercept,z$pred,z$V,prior,
                     estimate_prior_variance,intercept,check_null_threshold)
    if(any(!is.finite(now$eta)))stop("Non-finite working update")
    # Bound movement of the expansion point in near-separated problems.
    change <- max(abs(now$eta-ref))
    if(change>30)stop("Unstable working update. Inspect the input or use a damped fit.")
    if(estimate_residual_variance) {
      next_tau <- profile_cpp(y,M,now$eta,now$var,tau,residual_variance_lowerbound,
          residual_variance_upperbound,q$nodes,q$weights)
    } else next_tau <- tau
    m <- terms(now$eta,next_tau)
    obj[it] <- sum(m$loglik-.5*m$information*now$var)-sum(now$KL)
    err <- max(abs(now$alpha-z$alpha),abs(now$V-z$V)/(1+z$V),
               abs(now$eta-ref)/(1+abs(ref)),abs(sqrt(next_tau)-sqrt(tau)))
    if(verbose)message(sprintf("sweep %d  approx objective %.6f  SD %.5g  change %.3g",it,obj[it],sqrt(next_tau),err))
    if(it>2L && change>history[it-1L]*1.15 && change>.025)
      step <- max(min(damping,.3),step*.65)
    history[it] <- change
    ref <- ref+min(step,3/max(change,1e-9))*(now$eta-ref)
    tau <- next_tau; z <- now
    if(it>1L && err<tol && abs(obj[it]-obj[it-1L])<tol){
      converged <- TRUE;break
    }
  }
  fit <- list(alpha=t(z$alpha),mu=t(z$mu),mu2=t(z$mu2),pi=prior,
              V=z$V,KL=z$KL,lbf=z$lbf,lbf_variable=t(z$lbf_variable),null_index=0L,
              sigma2=tau,intercept=unname(z$intercept-sum(xm*rowSums(z$alpha*z$mu)/xs)),
              X_column_scale_factors=xs,X_column_center=xm,linear_predictor=z$eta,
              genetic_variance=z$var,latent_mean=m$latent_mean,latent_variance=m$latent_variance,
              posterior_probability=m$posterior_probability,posterior_counts=M*m$posterior_probability,
              objective=obj[seq_len(it)],niter=it,converged=converged,quadrature_order=quadrature_order,
              count=y,total_count=M,sample_index=keep,family="binomial",prior_scale=scale,
              prior_tol=prior_tol,method="integrated",lbf_type="working quadratic")
  class(fit) <- c("integrated_susie","susie")
  fit$pip <- susie_get_pip(fit,prior_tol=prior_tol)
  names(fit$pip) <- colnames(X)
  fit$sets <- susie_get_cs(fit,X=X,coverage=coverage,min_abs_corr=min_abs_corr,n_purity=n_purity)
  fit$fitted <- predict.integrated_susie(fit)
  fit$fitted_counts <- M*fit$fitted
  if(!converged)warning("Integrated fit did not meet tolerance in ",it," sweeps",call.=FALSE)
  fit
}
#' @rdname binom_susie_integrated
#' @param object A fitted integrated model.
#' @param ... Additional arguments, currently unused.
#' @export
coef.integrated_susie <- function(object,...) {
  b <- colSums(object$alpha*object$mu)/object$X_column_scale_factors
  names(b) <- names(object$pip)
  c("(Intercept)"=object$intercept,b)
}
#' @rdname binom_susie_integrated
#' @param newx Optional dense matrix of new samples with the same columns.
#' @param type Predicted probabilities, mean log odds or coefficients.
#' @export
predict.integrated_susie <- function(object,newx=NULL,type=c("response","link","coefficients"),...) {
  type <- match.arg(type)
  if(type=="coefficients") {
    if(!is.null(newx))stop("Do not supply newx when predicting coefficients.")
    return(coef(object))
  }
  v <- object$linear_predictor
  if(!is.null(newx)) {
    stopifnot(is.matrix(newx),ncol(newx)==length(object$pip),all(is.finite(newx)))
    v <- object$intercept+drop(newx%*%coef(object)[-1])
  }
  if(type=="link")return(v)
  if(object$sigma2==0)return(plogis(v))
  q <- .integrated_rule(max(20L,object$quadrature_order))
  drop(plogis(outer(v,sqrt(object$sigma2)*q$nodes,"+"))%*%q$weights)
}
