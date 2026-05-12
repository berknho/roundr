#' Returns the probability mass function for the rounded normal distribution
#'
#' @param x Vector of quantiles.
#' @param mu Vector of means.
#' @param sigma Vector of standard deviations.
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
#' drdnorm(x = 1)
#'
#' drdnorm(x = -1, mu = 1, sigma = 4)
#'
#' y <- c(-1, 0, 1, 2, 3)
#' mu <- 1.5
#' sigma <- 2
#' drdnorm(x = y, mu = mu, sigma = sigma, log = TRUE)
drdnorm <- function(x, mu = 0, sigma = 1,
                    n.quad = 7, thresh = 1e-20,
                    log = FALSE){

  # check if user-defined arguments are valid
  check_function_args(
    numeric_args = list(x = x, mu = mu, sigma = sigma, n.quad = n.quad,
                        thresh = thresh),
    length_args = list(x = x, mu = mu, sigma = sigma, n.quad = n.quad,
                       thresh = thresh, log = log),
    range_args = list(sigma = sigma, n.quad = n.quad, thresh = thresh),
    logical_args = list(log = log),
    min_l = list(x = 1, mu = 1, sigma = 1, n.quad = 1, thresh = 1, log = 1),
    max_l = list(x = Inf, mu = Inf, sigma = Inf,
                 n.quad = 1, thresh = 1, log = 1),
    min_range = list(sigma = 0, n.quad = 1, thresh = 0),
    max_range = list(sigma = Inf, n.quad = Inf, thresh = Inf),
    inclusive = list(sigma = "bottom", n.quad = "bottom", thresh = "exclusive")
  )

  ## computing density ##

  # get indexes where element is not integer
  na_idx = which(x %% 1 != 0)
  # get densities for integer input
  x_calc = x[x %% 1 == 0]

  if(length(x_calc) > 0){
    dens = get_density(n.quad = n.quad, x = x_calc,
                       mu = mu, sigma = sigma, dist = "normal")

    if(log){
      dens[dens<thresh] = thresh
      dens = log(dens)
    }

  }
  # return 0 if no calculations necessary
  else{
    return(rep(0, length(x)))
  }

  # insert 0s in vector for non integer elements
  if(length(na_idx) > 0){
    for(i in 1:length(na_idx)){
      dens = append(dens, 0, after = na_idx[i]-1)
    }
  }

  return(dens)

}

#' Helper function for \code{"drpnorm"} to return the Cumulative Distribution Function for the rounded normal distribution
#'
#' @param q Vector of quantiles.
#' @param mu Numeric. Mean.
#' @param sigma Numeric. Standard deviation.
#' @param lower.tail Logical. If TRUE, probabilities are \eqn{P\{X \le x\}}
#'  otherwise, \eqn{P\{X > x\}}.
#' @param log.p Logical. If TRUE, probabilities p are given as log(p).
#' @param n.quad Numeric. The degree of a Legendre polynomial used for
#'  approximation.
#' @param thresh Numeric. Threshold used to truncate small probability values
#'  before taking logarithms when \code{log.p = TRUE}.
#' @param tails Numeric. Threshold used to generate probabilities for sampling.
#'
#' @returns Cumulative probability density for the given quantile.
#' @noRd
drpnorm_helper <- function(q, mu = 0, sigma = 1,
                           lower.tail = TRUE, log.p = FALSE,
                           n.quad = 7, thresh = 1e-20, tails = 10){

  # check if user-defined arguments are valid
  check_function_args(
    numeric_args = list(q = q, mu = mu, sigma = sigma,
                        n.quad = n.quad, thresh = thresh, tails = tails),
    length_args = list(q = q, mu = mu, sigma = sigma,
                       lower.tail = lower.tail, log.p = log.p,
                       n.quad = n.quad, thresh = thresh, tails = tails),
    range_args = list(sigma = sigma, n.quad = n.quad,
                      thresh = thresh, tails = tails),
    logical_args = list(lower.tail = lower.tail, log.p = log.p),
    min_l = list(q = 1, mu = 1, sigma = 1, lower.tail = 1, log.p = 1,
                 n.quad = 1, thresh = 1, tails = 1),
    max_l = list(q = Inf, mu = Inf, sigma = Inf, lower.tail = 1, log.p = 1,
                 n.quad = 1, thresh = 1, tails = 1),
    min_range = list(sigma = 0, n.quad = 1, thresh = 0, tails = 1),
    max_range = list(sigma = Inf, n.quad = Inf, thresh = Inf, tails = Inf),
    inclusive = list(sigma = "bottom", n.quad = "bottom", thresh = "exclusive",
                     tails = "bottom")
  )

  # calculate cdf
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

  result = sum(drdnorm(k, mu, sigma, n.quad, thresh))

  if(log.p){
    result = log(result)
  }

  return(result)
}

#' Returns the Cumulative Distribution Function for the rounded normal distribution
#'
#' @param q Vector of quantiles.
#' @param mu Vector of means.
#' @param sigma Vector of standard deviations.
#' @param lower.tail Logical. If TRUE, probabilities are \eqn{P\{X \le x\}}
#'  otherwise, \eqn{P\{X > x\}}.
#' @param log.p Logical. If TRUE, probabilities p are given as log(p).
#' @param n.quad Numeric. The degree of a Legendre polynomial used for
#'  approximation.
#' @param thresh Numeric. Threshold used to truncate small probability values
#'  before taking logarithms when \code{log.p = TRUE}.
#' @param tails Numeric. Threshold used to generate probabilities for sampling.
#' @returns Vector of cumulative probability densities for the given quantiles.
#' @export
#'
#' @examples
#' drpnorm(2)
#'
#' drpnorm(q = 0, mu = 1, sigma = 1)
#'
#' q <- c(1, 2, 3)
#' mu <- 3
#' sigma <- 2
#'
#' drpnorm(q = q, mu = mu, sigma = sigma, lower.tail = FALSE)
drpnorm <- function(q, mu = 0, sigma = 1, lower.tail = TRUE, log.p = FALSE,
                    n.quad = 7, thresh = 1e-20, tails = 10){

  # check if user-defined arguments are valid
  check_function_args(
    numeric_args = list(q = q, mu = mu, sigma = sigma,
                        n.quad = n.quad, thresh = thresh, tails = tails),
    length_args = list(q = q, mu = mu, sigma = sigma,
                       lower.tail = lower.tail, log.p = log.p,
                       n.quad = n.quad, thresh = thresh, tails = tails),
    range_args = list(sigma = sigma, n.quad = n.quad,
                      thresh = thresh, tails = tails),
    logical_args = list(lower.tail = lower.tail, log.p = log.p),
    min_l = list(q = 1, mu = 1, sigma = 1, lower.tail = 1, log.p = 1,
                 n.quad = 1, thresh = 1, tails = 1),
    max_l = list(q = Inf, mu = Inf, sigma = Inf, lower.tail = 1, log.p = 1,
                 n.quad = 1, thresh = 1, tails = 1),
    min_range = list(sigma = 0, n.quad = 1, thresh = 0, tails = 1),
    max_range = list(sigma = Inf, n.quad = Inf, thresh = Inf, tails = Inf),
    inclusive = list(sigma = "bottom", n.quad = "bottom", thresh = "exclusive",
                     tails = "bottom")
  )


  # calculate cdf
  n = length(q)

  # cdf with constant mu, sigma
  if(n == 1 | (length(mu) == 1 & length(sigma) == 1)){
    result = sapply(q, drpnorm_helper, mu, sigma, lower.tail, log.p,
                    n.quad, thresh, tails)
  }

  # cdf with changing mu, sigma
  if(n > 1 & (length(mu) > 1 | length(sigma) > 1)){

    # coerce mu, sigma to vector
    mu_vec = vectorize_parameter(mu, n)
    sigma_vec = vectorize_parameter(sigma, n)

    result = rep(NA, n)
    # get cdf for each value
    for(i in 1:n){
      result[i] = drpnorm_helper(q[i], mu_vec[i], sigma_vec[i],
                                 lower.tail, log.p, n.quad, thresh, tails)
    }
  }

  return(result)

}

#' Helper function for \code{"drrnorm"} to generate values from the rounded normal distribution
#'
#' @param n Number of observations. When \code{length(n) > 1}, the number of
#'  observations is taken as the length of \code{n}.
#' @param type Character. Type of rounding applied to the latent variable.
#' One of \code{"floor"}, \code{"ceil"}, or \code{"nearest"}.
#' @param mu Numeric. Mean.
#' @param sigma Numeric. Standard deviation.
#' @param tails Numeric. Threshold used to generate probabilities for sampling.
#'
#' @returns A vector of numbers randomly generated from a rounded normal distribution.
#' @noRd
drrnorm_helper <- function(n, type = c("floor", "ceil", "nearest"),
                           mu = 0, sigma = 1, tails = 10){

  # check if user-defined arguments are valid
  check_function_args(
    numeric_args = list(n = n, mu = mu, sigma = sigma, tails = tails),
    length_args = list(n = n, type = type,
                       mu = mu, sigma = sigma, tails = tails),
    range_args = list(n = n, sigma = sigma, tails = tails),
    character_args = list(type = type),
    min_l = list(n = 1, type = 1, mu = 1, sigma = 1, tails = 1),
    max_l = list(n = Inf, type = 1, mu = 1, sigma = 1, tails = 1),
    min_range = list(n = 1, sigma = 0, tails = 1),
    max_range = list(n = Inf, sigma = Inf, tails = Inf),
    inclusive = list(n = "bottom", sigma = "bottom", tails = "bottom")
  )

  # generate value
  if(sigma >= 1){
    lower <- floor(mu - tails*sigma)
    upper <- ceiling(mu + tails*sigma)
  } else{
    lower <- floor(mu - tails)
    upper <- ceiling(mu + tails)
  }
  k <- lower:upper

  if(type == "floor"){
    probs <- stats::pnorm(k+1, mu, sigma) - stats::pnorm(k, mu, sigma)
  }
  else if(type == "ceil"){
    probs <- stats::pnorm(k, mu, sigma) - stats::pnorm(k-1, mu, sigma)
  }
  else if(type == "nearest"){
    probs <- stats::pnorm(k+0.5, mu, sigma) - stats::pnorm(k-0.5, mu, sigma)
  }

  probs <- probs / sum(probs)

  val <- sample(k, size = n, replace = TRUE, prob = probs)
  return(val)

}

#' Returns randomly generated values from the rounded normal distribution
#'
#' @param n Number of observations. When \code{length(n) > 1}, the number of
#'  observations is taken as the length of \code{n}.
#' @param type Character. Type of rounding applied to the latent variable.
#' One of \code{"floor"}, \code{"ceil"}, or \code{"nearest"}.
#' @param mu Vector of means.
#' @param sigma Vector of standard deviations.
#' @param tails Numeric. Threshold used to generate probabilities for sampling.
#'
#' @returns A vector of numbers randomly generated from a rounded normal distribution.
#' @export
#'
#' @examples
#' drrnorm(1, "floor")
#'
#' drrnorm(n = 10, type = "nearest", mu = 4, sigma = 2)
#'
#' mu <- c(0, 5)
#' sigma <- c(1, 4)
#' drrnorm(n = 20, "ceil", mu = mu, sigma = sigma)
drrnorm <- function(n, type = c("floor", "ceil", "nearest"),
                    mu = 0, sigma = 1, tails = 10){

  # if length(n) > 1, observations are length(n)
  if(length(n)>1){
    n = length(n)
  }

  # check if user-defined arguments are valid
  check_function_args(
    numeric_args = list(n = n, mu = mu, sigma = sigma, tails = tails),
    length_args = list(n = n, type = type,
                       mu = mu, sigma = sigma, tails = tails),
    range_args = list(n = n, sigma = sigma, tails = tails),
    character_args = list(type = type),
    min_l = list(n = 1, type = 1, mu = 1, sigma = 1, tails = 1),
    max_l = list(n = Inf, type = 1, mu = Inf, sigma = Inf, tails = 1),
    min_range = list(n = 1, sigma = 0, tails = 1),
    max_range = list(n = Inf, sigma = Inf, tails = Inf),
    inclusive = list(n = "bottom", sigma = "bottom", tails = "bottom")
  )

  n = floor(n)

  # randomly generate numbers where mu, sigma stay the same
  if(n == 1 | (length(mu) == 1 & length(sigma) == 1)){
    result = drrnorm_helper(n, type, mu[1], sigma[1], tails)
  }

  # randomly generate numbers when needing to cycle through mu, sigma values
  if(n > 1 & (length(mu) > 1 | length(sigma) > 1)){

    # coerce mu, sigma to vector
    mu_vec = vectorize_parameter(mu, n)
    sigma_vec = vectorize_parameter(sigma, n)

    result = rep(NA, n)
    # generate values
    for(i in 1:n){
      result[i] = drrnorm_helper(1, type, mu_vec[i], sigma_vec[i], tails)
    }

  }

  return(result)

}
