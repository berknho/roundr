#' Checks length of vector parameter and matches to desired length.
#'
#' @param parameter Vector. The vector whose length will be extended, truncated, or unedited to match \code{"desired_length"}.
#' @param desired_length Numeric. The final length of the parameter vector.
#'
#' @returns A vector with values repeated or truncated to match the desired length.
#' @noRd
vectorize_parameter <- function(parameter, desired_length){
  # if parameter is desired length, keep
  if(length(parameter) >= desired_length){
    result = parameter[1:desired_length]

  }
  # extend to necessary length
  else if (length(parameter) < desired_length){
    # number of times to repeat entire vector
    n_rep = desired_length %/% length(parameter)
    # remaining values after full repetition
    vec_end = desired_length%%length(parameter)

    if(vec_end > 0){
      result = c(rep(parameter, n_rep), parameter[1:(vec_end)])
    } else{
      result = rep(parameter, n_rep)
    }
  }

  return(result)

}

#' Gets densities for `drd` functions.
#'
#' @param n.quad Numeric. The degree of a Legendre polynomial used for approximation.
#' @param x Vector of quantiles.
#' @param dist Character. Type of distribution to get the density for.
#' One of \code{"normal"} or \code{"ald"}.
#' @param mu Vector of location parameters.
#' @param sigma Vector of scale parameters.
#' @param tau Vector of skewness parameters.
#' @param theta Vector of nodes used for approximation.
#' @param weights Vector of weights used for approximation.
#'
#' @importFrom stats pnorm
#' @returns Vector of densities for a specified rounded distribution
#' @noRd
get_density <- function(n.quad, x, dist,
                        mu, sigma, tau = NULL,
                        theta = NULL, weights = NULL){

  if(is.null(weights) || is.null(theta)){
    quad <- get_quadrature(n.quad)
    theta <- quad$nodes
    weights <- quad$weights
  }

  D.1 = outer(x, (theta+1)/2, "+")
  D.2 = outer(x, (theta-1)/2, "+")

  if(dist == "normal"){
    dens =
      (stats::pnorm(D.1, mu, sigma) -
       stats::pnorm(D.2, mu, sigma)) %*% weights/2

    dens = as.vector(dens)
  }

  else if(dist == "ald"){
    dens = (pald(D.1, mu, sigma, tau) -
            pald(D.2, mu, sigma, tau)) %*% weights/2

    dens = as.vector(dens)

  }

  return(dens)

}

#' Retrieve cached Gauss-Legendre quadrature weights and nodes
#'
#' Internal helper function used to access Gauss-Legendre quadrature
#' nodes and weights from [statmod::gauss.quad()]. Quadrature
#' rules are computed once for each value of `n.quad` and stored in a
#' private cache for reuse in subsequent calls.
#'
#' @param n.quad Numeric. Degree of the Gauss-Legendre quadrature rule.
#'
#' @importFrom statmod gauss.quad
#' @returns A list with components:
#' \describe{
#'   \item{nodes}{Quadrature nodes.}
#'   \item{weights}{Quadrature weights.}
#' }
#'
#' @noRd
get_quadrature <- local({

  cache <- new.env(parent = emptyenv())

  function(n.quad){

    key <- as.character(n.quad)

    if(!exists(key, envir = cache, inherits = FALSE)){

      cache[[key]] <-
        statmod::gauss.quad(n = n.quad, kind = "legendre")
    }

    cache[[key]]

  }

})

#' Checks if object passed to function is numeric
#'
#' @param x Object to validate.
#' @param name Character string used in error messages to identify the argument
#'
#' @returns Error message when indicating if object is not numeric
#' @noRd
check_numeric <- function(x, name){
  if (!is.numeric(x)) {
    rlang::abort(
      paste0("`", name, "` must be numeric."),
      class = "incompatible_type"
    )
  }
}


#' Checks if object passed to function is of appropriate length
#'
#' @param x Object to validate.
#' @param name Character string used in error messages to identify the argument.
#' @param min_l Numeric. Minimum length of object (inclusive).
#' @param max_l Numeric. Maximum length of object (inclusive).
#'
#' @returns Error message when indicating if object is not of appropriate length
#' @noRd
check_length <- function(x, name, min_l = 1, max_l = Inf){
  if (length(x) < min_l || length(x) > max_l) {
    rlang::abort(
      paste0("`", name, "` has invalid length."),
      class = "invalid_length")
  }
}


#' Checks if object passed to function is within necessary range
#'
#' @param x Object to validate.
#' @param name Character string in error messages identifying the argument.
#' @param inclusive Character Specifies whether range should be inclusive or
#'  exclusive.
#' @param min_val Numeric. Minimum value of object.
#' @param max_val Numeric. Maximum value of object.
#'
#' @returns Error message when indicating object is not within range
#' @noRd
check_range <- function(x, name, inclusive = TRUE, min_val = -Inf, max_val = Inf){

  if(inclusive == "bottom"){
    if (any(x < min_val) || any(x >= max_val)){
      rlang::abort(
        paste0("`", name, "` must be at least: ", min_val, " and less than: ", max_val),
        class = "invalid_range")
    }
  }
  else if(inclusive == "top"){
    if (any(x <= min_val) || any(x > max_val)){
      rlang::abort(
        paste0("`", name, "` must be greater than: ", min_val, " and less than or equal to: ", max_val),
        class = "invalid_range")
    }
  }
  else if(inclusive == "inclusive"){
    if (any(x < min_val) || any(x > max_val)){
      rlang::abort(
        paste0("`", name, "` must be between: ", min_val, " and ", max_val),
        class = "invalid_range")
    }
  }
  else if(inclusive == "exclusive"){
    if (any(x <= min_val) || any(x >= max_val)){
      rlang::abort(
        paste0("`", name, "` must be greater than ", min_val, " and less than ", max_val),
        class = "invalid_range")
    }
  }

}


#' Checks if object passed to function is logical
#'
#' @param x Object to validate.
#' @param name Character string in error messages identifying the argument.
#'
#' @returns Error message when indicating object is not logical
#' @noRd
check_logical <- function(x, name) {
    if (!is.logical(x)) {
      rlang::abort(paste0("`", name, "` must be TRUE or FALSE."),
                   class = "incompatible_type")
    }
}


#' Checks if object passed to function is in valid rounding types
#'
#' @param type User-defined object to be checked
#' @param name Character string in error messages identifying the argument.
#'
#' @returns Error message when indicating object is not appropriate type
#' @noRd
check_character <- function(type, name){
  if (!(type %in% c("floor", "ceil", "nearest"))) {
    rlang::abort(paste0("`", type, "` must be one of 'floor', 'ceil', or 'nearest'."),
                 class = "incompatible_type")
  }
}


#' Checks if node and weight arguments are valid for G-L Quadrature
#'
#' @param theta Vector of nodes used for approximation.
#' @param weights Vector of weights used for approximation.
#' @param tolerance Numeric. Margin of error allowed when checking sum of weights.
#'
#' @returns Error message when indicating nodes and weights have invalid arguments.
#' @noRd
check_quadrature <- function(theta, weights, tolerance = 1e-8) {

  supplied_theta   <- !is.null(theta)
  supplied_weights <- !is.null(weights)

  # nothing to check when both null
  if (!supplied_theta && !supplied_weights) {
    return(invisible(NULL))
  }
  # error when only one supplied
  else if(xor(supplied_theta, supplied_weights)){
    rlang::abort(
      "`theta` and `weights` must either both be supplied or both be NULL.",
      class = "incompatible_arguments"
    )
  }
  # check theta, weight arguments when both supplied
  else {

    # check numeric
    quad_args = list(theta = theta, weights = weights)
    Map(check_numeric, quad_args, names(quad_args))

    # check lengths are equal
    if (length(theta) != length(weights)) {
      rlang::abort(
        "`theta` and `weights` must have the same length.",
        class = "invalid_length"
      )
    }

    ## check weights
    # positive
    range_args <- list(weights = weights)
    Map(check_range,
        range_args,
        names(range_args),
        list(weights = 0),
        list(weights = 2),
        inclusive = "inclusive")

    # sum to 2
    if (!isTRUE(all.equal(sum(weights), 2, tolerance = tolerance))) {
      rlang::abort(
        "`weights` must sum to 2.",
        class = "invalid_weights"
      )
    }

    invisible(NULL)

  }

}


#' Check that all user-defined inputs for function are valid
#'
#' @param numeric_args List of arguments to check with `check_numeric`
#' @param length_args List of arguments to check with `check_length`
#' @param range_args List of arguments to check with `check_range`
#' @param logical_args List of arguments to check with `check_logical`
#' @param character_args List of arguments to check with `check_character`
#' @param min_l List of minimum lengths to provide for arguments used in
#'  `check_length`
#' @param max_l List of maximum lengths to provide for arguments used in
#'  `check_length`
#' @param min_range List of possible minimum values for arguments used in
#'  `check_range`
#' @param max_range List of possible maximum values for arguments used in
#'  `check_range`
#' @param inclusive List of arguments indicating if range is inclusive in
#'  `check_range`
#'
#' @returns Error message when indicating user-defined function inputs are not valid
#' @noRd
check_function_args <- function(numeric_args = NULL,
                                length_args = NULL,
                                range_args = NULL,
                                logical_args = NULL,
                                character_args = NULL,
                                min_l = NULL, max_l = NULL,
                                min_range = NULL, max_range = NULL,
                                inclusive = NULL){

  # check numeric arguments are numeric
  if(!is.null(numeric_args)){
    Map(check_numeric, numeric_args, names(numeric_args))
  }

  # check arguments are appropriate length
  if(!is.null(length_args)) {
    Map(check_length, length_args, names(length_args), min_l, max_l)
  }

  # check arguments are within appropriate range
  if(!is.null(range_args)) {
    Map(check_range, range_args, names(range_args), inclusive, min_range, max_range)
  }

  # check arguments are logical
  if(!is.null(logical_args)) {
    Map(check_logical, logical_args, names(logical_args))
  }

  # check specified strings are within options
  if(!is.null(character_args)) {
    Map(check_character, character_args, names(character_args))
  }

}
