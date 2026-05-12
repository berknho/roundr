#' Returns the probability mass function for the rounded asymmetric Laplace distribution
#'
#' @param x Vector of quantiles.
#' @param mu Vector of location parameters.
#' @param sigma Vector of scale parameters.
#' @param tau Vector of skewness parameters.
#' @param n.quad Numeric. The degree of a Legendre polynomial used for
#'  approximation.
#' @param thresh Numeric. Threshold used to truncate small probability values
#'  before taking logarithms when \code{log.p = TRUE}.
#' @param log Logical. If TRUE, probabilities p are given as log(p).
#'
#' @returns A vector of densities.
#' @export
#'
#' @examples
#' drdald(-1)
#'
#' drdald(x = 0, mu = 2, sigma = 2, tau = .3)
#'
#' x = -3:3
#' mu = 1
#' sigma = 1
#' tau = 0.5
#' drdald(x = x, mu = mu, sigma = sigma, tau = tau, log = TRUE)
drdald <- function(x, mu = 0, sigma = 1, tau = 0.5,
                   n.quad = 7, thresh = 1e-20,
                   log = FALSE){

  # check user-defined arguments are valid
  check_function_args(
    numeric_args = list(x = x, mu = mu, sigma = sigma, tau = tau,
                        n.quad = n.quad, thresh = thresh),
    length_args = list(x = x, mu = mu, sigma = sigma, tau = tau,
                       n.quad = n.quad, thresh = thresh, log = log),
    range_args = list(sigma = sigma, tau = tau, n.quad = n.quad, thresh = thresh),
    logical_args = list(log = log),
    min_l = list(x = 1, mu = 1, sigma = 1, tau = 1,
             n.quad = 1, thresh = 1, log = 1),
    max_l = list(x = Inf, mu = Inf, sigma = Inf, tau = Inf,
                 n.quad = 1, thresh = 1, log = 1),
    min_range = list(sigma = 0, tau = 0, n.quad = 1, thresh = 0),
    max_range = list(sigma = Inf, tau = 1, n.quad = Inf, thresh = Inf),
    inclusive = list(sigma = "bottom", tau = "exclusive", n.quad = "bottom",
                     thresh = "exclusive")
  )

  # get indexes where element is not integer
  na_idx = which(x %% 1 != 0)

  # get densities for integer input
  x_calc = x[x %% 1 == 0]

  if(length(x_calc) > 0){

    dens = get_density(n.quad = n.quad, x = x_calc,
                       mu = mu, sigma = sigma, tau = tau, dist = "ald")

    if(log == TRUE){
      dens[dens<thresh] = thresh
      dens = log(dens)
    }
  }
  # if no valid inputs return vector of 0s
  else{
    return(rep(0, length(x)))
  }

  # add 0s for non integer elements
  if(length(na_idx) > 0){
    for(i in 1:length(na_idx)){
      dens = append(dens, 0, after = na_idx[i]-1)
    }
  }

  return(dens)

}

#' Helper function for \code{"drpald"} to return the Cumulative Distribution Function for the rounded asymmetric Laplace distribution
#'
#' @param q Vector of quantiles.
#' @param mu Numeric. Location parameter.
#' @param sigma Numeric. Scale parameter.
#' @param tau Numeric. Skewness parameter.
#' @param lower.tail Logical. If TRUE, probabilities are \eqn{P\{X \le x\}}
#'  otherwise, \eqn{P\{X > x\}}.
#' @param log.p Logical. If TRUE, probabilities p are given as log(p).
#' @param n.quad Numeric. The degree of a Legendre polynomial used for
#'  approximation.
#' @param thresh Numeric. Threshold used to truncate small probability values
#'  before taking logarithms when \code{log.p = TRUE}.
#' @param tails Numeric. Threshold used to generate probabilities for sampling.
#'
#' @returns A vector of cumulative probability densities
#' @noRd
drpald_helper <- function(q, mu = 0, sigma = 1, tau = 0.5,
                          lower.tail = TRUE, log.p = FALSE,
                          n.quad = 7, thresh = 1e-20, tails = 35){

  # check user-defined arguments are valid
  check_function_args(
    numeric_args = list(q = q, mu = mu, sigma = sigma, tau = tau,
                        n.quad = n.quad, thresh = thresh, tails = tails),
    length_args = list(q = q, mu = mu, sigma = sigma, tau = tau,
                       lower.tail = lower.tail, log.p = log.p,
                       n.quad = n.quad, thresh = thresh, tails = tails),
    range_args = list(sigma = sigma, tau = tau, n.quad = n.quad,
                      thresh = thresh, tails = tails),
    logical_args = list(lower.tail = lower.tail, log.p = log.p),
    min_l = list(q = 1, mu = 1, sigma = 1, tau = 1,
                 lower.tail = 1, log.p = 1,
                 n.quad = 1, thresh = 1, tails = 1),
    max_l = list(q = Inf, mu = 1, sigma = 1, tau = 1,
                 lower.tail = 1, log.p = 1,
                 n.quad = 1, thresh = 1, tails = 1),
    min_range = list(sigma = 0, tau = 0, n.quad = 1, thresh = 0, tails = 1),
    max_range = list(sigma = Inf, tau = 1, n.quad = Inf,
                     thresh = Inf, tails = Inf),
    inclusive = list(sigma = "bottom", tau = "exclusive", n.quad = "bottom",
                     thresh = "exclusive", tails = "bottom")
  )

  if(sigma >= 1){
    lower <- floor(mu - tails*sigma)
    upper <- ceiling(mu + tails*sigma)
  } else{
    lower <- floor(mu - tails)
    upper <- ceiling(mu + tails)
  }

  if(lower.tail){
    k <- lower:q
  } else{
    k <- (q+1):upper
  }

  result = sum(drdald(k, mu, sigma, tau, n.quad, thresh))

  if(log.p){
    result = log(result)
  }

  return(result)

}

#' Returns the Cumulative Distribution Function for the rounded asymmetric Laplace distribution
#'
#' @param q Vector of quantiles.
#' @param mu Vector of location parameters.
#' @param sigma Vector of scale parameters.
#' @param tau Vector of skewness parameters.
#' @param lower.tail Logical. If TRUE, probabilities are \eqn{P\{X \le x\}}
#'  otherwise, \eqn{P\{X > x\}}.
#' @param log.p Logical. If TRUE, probabilities p are given as log(p).
#' @param n.quad Numeric. The degree of a Legendre polynomial used for
#'  approximation.
#' @param thresh Numeric. Threshold used to truncate small probability values
#'  before taking logarithms when \code{log.p = TRUE}.
#' @param tails Numeric. Threshold used to generate probabilities for sampling.
#'
#' @returns A vector of cumulative probability densities
#' @export
#'
#' @examples
#' drpald(0)
#'
#' drpald(q = 0.5, mu = 0, sigma = 1, tau = 0.75, log.p = TRUE)
#'
#' q = -1:3
#' mu = 1
#' sigma = 2
#' tau = 0.5
#' drpald(q = q, mu = mu, sigma = sigma, tau = tau, lower.tail = FALSE)
drpald <- function(q, mu = 0, sigma = 1, tau = 0.5,
                   lower.tail = TRUE, log.p = FALSE,
                   n.quad = 7, thresh = 1e-20, tails = 35){

  # check user-defined arguments are valid
  check_function_args(
    numeric_args = list(q = q, mu = mu, sigma = sigma, tau = tau,
                        n.quad = n.quad, thresh = thresh, tails = tails),
    length_args = list(q = q, mu = mu, sigma = sigma, tau = tau,
                       lower.tail = lower.tail, log.p = log.p,
                       n.quad = n.quad, thresh = thresh, tails = tails),
    range_args = list(sigma = sigma, tau = tau, n.quad = n.quad,
                      thresh = thresh, tails = tails),
    logical_args = list(lower.tail = lower.tail, log.p = log.p),
    min_l = list(q = 1, mu = 1, sigma = 1, tau = 1,
                 lower.tail = 1, log.p = 1,
                 n.quad = 1, thresh = 1, tails = 1),
    max_l = list(q = Inf, mu = Inf, sigma = Inf, tau = Inf,
                 lower.tail = 1, log.p = 1, n.quad = 1, thresh = 1, tails = 1),
    min_range = list(sigma = 0, tau = 0, n.quad = 1, thresh = 0, tails = 1),
    max_range = list(sigma = Inf, tau = 1, n.quad = Inf,
                     thresh = Inf, tails = Inf),
    inclusive = list(sigma = "bottom", tau = "exclusive", n.quad = "bottom",
                     thresh = "exclusive", tails = "bottom")
  )

  n = length(q)

  # cdf with constant mu, sigma, tau
  if(n == 1 | (length(mu) == 1 & length(sigma) == 1 & length(tau) == 1)){
    result = sapply(q, drpald_helper, mu[1], sigma[1], tau[1], lower.tail, log.p,
                    n.quad, thresh, tails)
  }

  # cdf with changing mu, sigma
  if(n > 1 & (length(mu) > 1 | length(sigma) > 1 | length(tau) > 1)){

    # coerce mu, sigma to vector
    mu_vec = vectorize_parameter(mu, n)
    sigma_vec = vectorize_parameter(sigma, n)
    tau_vec = vectorize_parameter(tau, n)

    result = rep(NA, n)
    # generate values
    for(i in 1:n){
      result[i] = drpald_helper(q[i], mu_vec[i], sigma_vec[i], tau_vec[i],
                                lower.tail, log.p,
                                n.quad, thresh, tails)
    }

  }

  return(result)

}

#' Helper function for \code{"drrald"} to generate values from the rounded asymmetric Laplace distribution
#'
#' @param n Number of observations. When \code{length(n) > 1}, the number of
#'  observations is taken as the length of \code{n}.
#' @param type Character. Type of rounding applied to the latent variable.
#' One of \code{"floor"}, \code{"ceil"}, or \code{"nearest"}.
#' @param mu Numeric. Location parameter.
#' @param sigma Numeric. Scale parameter.
#' @param tau Numeric. Skewness parameter.
#' @param tails Numeric. Threshold used to generate probabilities for sampling.
#'
#' @returns A vector of numbers randomly generated from a rounded asymmetric Laplace distribution.
#' @noRd
drrald_helper <- function(n, type = c("floor", "ceil", "nearest"),
                          mu = 0, sigma = 1, tau = 0.5, tails = 35){

  # check if user-defined arguments are valid
  check_function_args(
    numeric_args = list(n = n, mu = mu, sigma = sigma, tau = tau, tails = tails),
    length_args = list(n = n, type = type, mu = mu, sigma = sigma, tau = tau,
                       tails = tails),
    range_args = list(n = n, sigma = sigma, tau = tau, tails = tails),
    character_args = list(type = type),
    min_l = list(n = 1, type = 1, mu = 1, sigma = 1, tau = 1, tails = 1),
    max_l = list(n = Inf, type = 1, mu = 1, sigma = 1, tau = 1, tails = 1),
    min_range = list(n = 1, sigma = 0, tau = 0, tails = 1),
    max_range = list(n = Inf, sigma = Inf, tau = 1, tails = Inf),
    inclusive = list(n = TRUE, sigma = TRUE, tau = FALSE, tails = TRUE)
  )

  n = floor(n)

  if(sigma >= 1){
    lower <- floor(mu - tails*sigma)
    upper <- ceiling(mu + tails*sigma)
  } else{
    lower <- floor(mu - tails)
    upper <- ceiling(mu + tails)
  }
  k <- lower:upper

  if(type == "floor"){
    probs <- pald(k+1, mu, sigma, tau) - pald(k, mu, sigma, tau)
  }
  else if(type == "ceil"){
    probs <- pald(k, mu, sigma, tau) - pald(k-1, mu, sigma, tau)
  }
  else if(type == "nearest"){
    probs <- pald(k+0.5, mu, sigma, tau) - pald(k-0.5, mu, sigma, tau)
  }

  probs <- probs / sum(probs)

  val <- sample(k, size = n, replace = TRUE, prob = probs)
  return(val)

}

#' Returns randomly generated values from the rounded asymmetric Laplace distribution
#'
#' @param n Number of observations. When \code{length(n) > 1}, the number of
#'  observations is taken as the length of \code{n}.
#' @param type Character. Type of rounding applied to the latent variable.
#' One of \code{"floor"}, \code{"ceil"}, or \code{"nearest"}.
#' @param mu Vector of values for the location parameter.
#' @param sigma Vector of values for the scale parameter.
#' @param tau Vector of values to for the skewness parameter.
#' @param tails Numeric. Threshold used to generate probabilities for sampling.
#'
#' @returns A vector of numbers randomly generated from a rounded asymmetric Laplace distribution.
#' @export
#'
#' @examples
#' drrald(1, "floor")
#'
#' drrald(n = 5, type = "ceil", mu = 5, sigma = 4, tau = 0.5)
#'
#' mu = c(1, 4)
#' sigma = c(1, 2)
#' tau = c(0.3, 0.5)
#' drrald(n = 7, type = "nearest", mu = mu, sigma = sigma, tau = tau)
drrald <- function(n, type = c("floor", "ceil", "nearest"),
                   mu = 0, sigma = 1, tau = 0.5, tails = 35){

  # if n > 1, observations are length(n)
  if(length(n)>1){
    n = length(n)
  }

  # check if user-defined arguments are valid
  check_function_args(
    numeric_args = list(n = n, mu = mu, sigma = sigma, tau = tau, tails = tails),
    length_args = list(n = n, type = type, mu = mu, sigma = sigma, tau = tau,
                       tails = tails),
    range_args = list(n = n, sigma = sigma, tau = tau, tails = tails),
    character_args = list(type = type),
    min_l = list(n = 1, type = 1, mu = 1, sigma = 1, tau = 1, tails = 1),
    max_l = list(n = Inf, type = 1, mu = Inf, sigma = Inf, tau = Inf, tails = 1),
    min_range = list(n = 1, sigma = 0, tau = 0, tails = 1),
    max_range = list(n = Inf, sigma = Inf, tau = 1, tails = Inf),
    inclusive = list(n = "bottom", sigma = "bottom", tau = "exclusive",
                     tails = "bottom")
  )

  n = floor(n)

  if(n == 1 | (length(mu) == 1 & length(sigma) == 1 & length(tau) == 1)){
    result = drrald_helper(n, type, mu[1], sigma[1], tau[1], tails)
  }
  else if(n > 1 & (length(mu) > 1 | length(sigma) > 1 | length(tau) > 1)){

    # vectorize parameters
    mu_vec = vectorize_parameter(mu, n)
    sigma_vec = vectorize_parameter(sigma, n)
    tau_vec = vectorize_parameter(tau, n)

    result = rep(NA, n)

    for(i in 1:n){
      result[i] = drrald_helper(1, type, mu_vec[i], sigma_vec[i], tau_vec[i], tails)
    }
  }

  return(result)

}


#' Helper function for \code{"pald"} to get the Cumulative Distribution Function for the asymmetric Laplace distribution
#'
#' @param x Numeric. Quantile to evaluate.
#' @param mu Numeric. Value used for the location parameter.
#' @param sigma Numeric. Value used for the scale parameter.
#' @param tau Numeric. Value used for the skewness parameter.
#'
#' @returns Numeric cumulative probability density of \code{"x"}.
#' @noRd
pald_helper <- function(x, mu = 0, sigma = 1, tau = 0.5){

  # check user-defined arguments are valid
  check_function_args(
    numeric_args = list(x = x, mu = mu, sigma = sigma, tau = tau),
    length_args = list(x = x, mu = mu, sigma = sigma, tau = tau),
    range_args = list(sigma = sigma, tau = tau),
    min_l = list(x = 1, mu = 1, sigma = 1, tau = 1),
    max_l = list(x = 1, mu = 1, sigma = 1, tau = 1),
    min_range = list(sigma = 0, tau = 0),
    max_range = list(sigma = Inf, tau = 1),
    inclusive = list(sigma = TRUE, tau = FALSE)
  )

  if(x<mu){
    prob = tau*exp((1-tau)*(x-mu)/sigma)
  } else{
    prob = 1-(1-tau)*exp(-(tau)*(x-mu)/sigma)
  }

  return(prob)
}

#' Get the Cumulative Distribution Function for the Asymmetric Laplace distribution
#'
#' @param x  Vector of quantiles.
#' @param mu Vector of values for the location parameter.
#' @param sigma Vector of values for the scale parameter.
#' @param tau Vector of values to for the skewness parameter.
#'
#' @returns Vector or matrix of cumulative probability densities for \code{"x"}.
#' @noRd
pald <- function(x, mu = 0, sigma = 1, tau = 0.5){

  # check user-defined arguments are valid
  check_function_args(
    numeric_args = list(x = x, mu = mu, sigma = sigma, tau = tau),
    length_args = list(x = x, mu = mu, sigma = sigma, tau = tau),
    range_args = list(sigma = sigma, tau = tau),
    min_l = list(x = 1, mu = 1, sigma = 1, tau = 1),
    max_l = list(x = Inf, mu = Inf, sigma = Inf, tau = Inf),
    min_range = list(sigma = 0, tau = 0),
    max_range = list(sigma = Inf, tau = 1),
    inclusive = list(sigma = "bottom", tau = "exclusive")
  )

  n = length(x)

  # get cdf when object is a matrix
  if(is.matrix(x)==TRUE){

    # constant parameter values
    if(length(mu) == 1 & length(sigma) == 1 & length(tau) == 1){
      cdfs = mapply(pald_helper, x, mu[1], sigma[1], tau[1])
      result = matrix(cdfs, nrow = nrow(x), ncol = ncol(x))
    }
    # changing parameter values
    else {
      cdfs = rep(NA, n)
      mu_vec = vectorize_parameter(mu, n)
      sigma_vec = vectorize_parameter(sigma, n)
      tau_vec = vectorize_parameter(tau, n)
      for(i in 1:n){
        cdfs[i] = pald_helper(x[i], mu_vec[i], sigma_vec[i], tau_vec[i])
      }
      result = matrix(cdfs, nrow = nrow(x), ncol = ncol(x))
    }
  }
  # get cdf when object is vector
  else{

    result = rep(NA, n)

    # get cdf where tau, mu, sigma are constant
    if(length(mu) == 1 & length(sigma) == 1 & length(tau) == 1){
      for(i in 1:n){
        result[i] = pald_helper(x[i], mu[1], sigma[1], tau[1])
      }
    }
    # get cdf where parameters change values
    else if(length(mu)>1 | length(sigma)>1 | length(tau)>1){

      mu_vec = vectorize_parameter(mu, n)
      sigma_vec = vectorize_parameter(sigma, n)
      tau_vec = vectorize_parameter(tau, n)

      for(i in 1:n){
        result[i] = pald_helper(x[i], mu_vec[i], sigma_vec[i], tau_vec[i])
      }
    }
  }

  return(result)

}


