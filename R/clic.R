#' @title Calculate the composite-likelihood information criterion
#'
#' @description Calculates the composite-likelihood information criterion proposed by Varin and Vidani (2005).
#'
#' @param model fitted model of class \code{"selmodel"}.
#'
#' @returns Numeric value of the composite-likelihood information criterion.
#'
#'
#' @export
#'
#' @examples
#' mod <- selection_model(
#'   data = self_control,
#'   yi = g,
#'   sei = se_g,
#'   cluster = studyid,
#'   steps = c(0.025, .5),
#'   estimator = "ARGL"
#' )
#' 
#' CLIC(mod)

CLIC <- function(model) UseMethod("CLIC")

#' @export
#' @rdname CLIC

CLIC.default <- function(model) {
  stop("Input model must be a fitted selmodel.")
}

#' @export
#' @rdname CLIC

CLIC.step.selmodel <- function(model) {
  
  md <- model$model_data
  theta <- model$est$Est
  norm_const <-  log(2 * base::pi) * length(md$yi) / 2
  
  log_lik <- step_loglik(
    theta = theta,  
    yi = md$yi, sei = md$sei, 
    pi = md$pi, ai = md$ai,
    steps = model$steps,
    X = md$X, 
    U = md$U, 
    Z0 = md$Z0, Z = md$Z,
    Hsgn = md$Hsgn
  ) - norm_const
  
  scores <- step_score(theta = theta, 
                       yi = md$yi, sei = md$sei, 
                       pi = md$pi, ai = md$ai,
                       steps = model$steps,
                       X = md$X, 
                       U = md$U, 
                       Z0 = md$Z0, Z = md$Z,
                       Hsgn = md$Hsgn,
                       priors = NULL,
                       contributions = TRUE)

  if (is.null(md$cluster)) {
    meat <- crossprod(scores)
  } else {
    score_j <- rowsum(scores, group = md$cluster)
    meat <- crossprod(score_j)
  }
  
  hess <- step_hessian(theta = theta,
                       yi = md$yi, sei = md$sei, 
                       pi = md$pi, ai = md$ai,
                       steps = model$steps,
                       X = md$X, 
                       U = md$U, 
                       Z0 = md$Z0, Z = md$Z,
                       Hsgn = md$Hsgn,
                       priors = NULL)
  
  hess_inv <- tryCatch(MASS::ginv(hess), error = function(e) e)
  if (inherits(hess_inv, "error")) {
    warning("Hessian matrix is not invertible. Cluster-robust standard errors cannot be computed.")
    hess_inv <- matrix(NA_real_, nrow = nrow(hess), ncol = ncol(hess))
  }
  
  correction <- sum(meat * hess_inv)
  
  return(log_lik + correction)
  
}

#' @export
#' @rdname CLIC

CLIC.beta.selmodel <- function(model) {
  
  md <- model$model_data
  theta <- model$est$Est
  norm_const <-  log(2 * base::pi) * length(md$yi) / 2
  
  log_lik <- beta_loglik(
    theta = theta,  
    yi = md$yi, sei = md$sei, 
    pi = md$pi, ai = md$ai,
    steps = model$steps,
    X = md$X, 
    U = md$U, 
    Hsgn = md$Hsgn
  ) - norm_const
  
  scores <- beta_score(theta = theta, 
                       yi = md$yi, sei = md$sei, 
                       pi = md$pi, ai = md$ai,
                       steps = model$steps,
                       X = md$X, 
                       U = md$U, 
                       Hsgn = md$Hsgn,
                       priors = NULL,
                       contributions = TRUE)
  
  if (is.null(md$cluster)) {
    meat <- crossprod(scores)
  } else {
    score_j <- rowsum(scores, group = md$cluster)
    meat <- crossprod(score_j)
  }
  
  hess <- beta_hessian(theta = theta,
                       yi = md$yi, sei = md$sei, 
                       pi = md$pi, ai = md$ai,
                       steps = model$steps,
                       X = md$X, 
                       U = md$U, 
                       Hsgn = md$Hsgn,
                       priors = NULL)
  
  hess_inv <- tryCatch(MASS::ginv(hess), error = function(e) e)
  if (inherits(hess_inv, "error")) {
    warning("Hessian matrix is not invertible. Cluster-robust standard errors cannot be computed.")
    hess_inv <- matrix(NA_real_, nrow = nrow(hess), ncol = ncol(hess))
  }
  
  correction <- sum(meat * hess_inv)
  
  return(log_lik + correction)
}
