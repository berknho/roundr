###### drdnorm ######
test_that("drdnorm returns vector of densities", {
  # single value using default arguments
  expect_equal(
    drdnorm(1),
    0.240802042
  )
  # single parameter for all arguments
  expect_equal(
    drdnorm(x = 1, mu = 1, sigma = 2,
            n.quad = 8, thresh = 1e-21, log = TRUE),
    -1.63261899
  )
  # vector input
  expect_equal(
    drdnorm(x = c(0, 1, 5)),
    c(0.368746380, 0.240802042, 0.00000703849148)
  )
  # vector of parameters
  expect_equal(
    drdnorm(x = c(0, 1, 5), mu = c(0, 2), sigma = c(1, 4)),
    c(0.36874638, 0.0961977654, 0.00000703849148)
  )
  # matrix of parameters
  expect_equal(
    drdnorm(c(2:4), mu = matrix(1, nrow = 1, ncol = 2)),
    c(0.240802042, 0.066716220, 0.007733539)
  )
  # values that should return 0
  expect_equal(
    drdnorm(x = .5),
    0
  )
  # vector that should contain a 0
  expect_equal(
    drdnorm(x = seq(from = 0, to = 1, by = 0.5)),
    c(0.36874638, 0, 0.24080204)
  )
  # log works
  expect_equal(
    drdnorm(1, log = TRUE),
    log(drdnorm(1, log = FALSE))
  )
  expect_equal(
    drdnorm(2, log = TRUE),
    -2.70730718
  )
})

test_that("drdnorm stops given invalid input", {
  expect_error(drdnorm(x = list(1,2,3)), class = "incompatible_type")
  expect_error(drdnorm(1, mu = list(1,2,3)), class = "incompatible_type")
  expect_error(drdnorm(1, sigma = list(1,2,3)), class = "incompatible_type")
  expect_error(drdnorm(1, n.quad = "7"), class = "incompatible_type")
  expect_error(drdnorm(1, thresh = "1e-20"), class = "incompatible_type")
  expect_error(drdnorm(1, log = 1), class = "incompatible_type")
})

test_that("drdnorm stops given input outside of specified length", {
  expect_error(drdnorm(1, n.quad = c(1:3)), class = "invalid_length")
  expect_error(drdnorm(1, thresh = c(1:3)), class = "invalid_length")
  expect_error(drdnorm(1, log = c(TRUE, FALSE)), class = "invalid_length")
})

test_that("drdnorm stops given input outside of specified range", {
  expect_error(drdnorm(1, sigma = -2), class = "invalid_range")
  expect_error(drdnorm(1, n.quad = -1), class = "invalid_range")
  expect_error(drdnorm(1, thresh = 0), class = "invalid_range")
  expect_error(drdnorm(1, thresh = Inf), class = "invalid_range")
})

##### drpnorm #####
test_that("drpnorm returns vector of cumulative densities", {
  # single value using default arguments
  expect_equal(
    drpnorm(1),
    0.925175232
  )
  # single parameter for all arguments
  expect_equal(
    drpnorm(q = 1, mu = 1, sigma = 2,
            lower.tail = TRUE, log.p = TRUE,
            n.quad = 8, thresh = 1e-21, tails = 13),
    -0.514652012
  )
  # vector input
  expect_equal(
    drpnorm(q = c(0, 1, 5)),
    c(0.684373190, 0.925175232, 0.999999947)
  )
  # vector of parameters
  expect_equal(
    drpnorm(q = c(0, 1, 5), mu = c(0, 2), sigma = c(1, 4)),
    c(0.684373190, 0.450390329, 0.999999947)
  )
  # matrix of parameters
  expect_equal(
    drpnorm(c(2:4), mu = matrix(1:2, nrow = 1, ncol = 2)),
    c(0.925175232, 0.925175232, 0.999624991)
  )
  # log works
  expect_equal(
    drpnorm(1, log = TRUE),
    log(drpnorm(1, log = FALSE))
  )
})

test_that("drpnorm stops given invalid input", {
  expect_error(drpnorm(q = list(1,2,3)), class = "incompatible_type")
  expect_error(drpnorm(1, mu = list(1,2,3)), class = "incompatible_type")
  expect_error(drpnorm(1, sigma = list(1,2,3)), class = "incompatible_type")
  expect_error(drpnorm(1, lower.tail = "True"), class = "incompatible_type")
  expect_error(drpnorm(1, log.p = 1), class = "incompatible_type")
  expect_error(drpnorm(1, n.quad = "7"), class = "incompatible_type")
  expect_error(drpnorm(1, thresh = "1e-20"), class = "incompatible_type")
  expect_error(drpnorm(1, tails = "10"), class = "incompatible_type")
})

test_that("drpnorm stops given input outside of specified length", {
  expect_error(drpnorm(1, lower.tail = c(TRUE, FALSE)), class = "invalid_length")
  expect_error(drpnorm(1, log.p = c(TRUE, FALSE)), class = "invalid_length")
  expect_error(drpnorm(1, n.quad = c(1, 2)), class = "invalid_length")
  expect_error(drpnorm(1, thresh = c(1, 2)), class = "invalid_length")
  expect_error(drpnorm(1, tails = c(10, 35)), class = "invalid_length")
})

test_that("drpnorm stops given input outside of specified range", {
  expect_error(drpnorm(1, sigma = -1), class = "invalid_range")
  expect_error(drpnorm(1, n.quad = 0), class = "invalid_range")
  expect_error(drpnorm(1, thresh = 0), class = "invalid_range")
  expect_error(drpnorm(1, thresh = Inf), class = "invalid_range")
  expect_error(drpnorm(1, tails = 0), class = "invalid_range")
})

##### drrnorm #####
test_that("drrnorm returns a vector of randomly generated values from a rounded normal distribution", {
  set.seed(832)
  # single value using default arguments
  expect_equal(
    drrnorm(1, "floor"),
    -1
  )
  # single parameter for all arguments
  expect_equal(
    drrnorm(n = 1, type = "floor", mu = 1, sigma = 2,
            tails = 10),
    1
  )
  # take length of object
  expect_equal(
    drrnorm(n = 3:6, "floor"),
    c(0, 0, -2, -1)
  )
  # vector of parameters
  expect_equal(
    drrnorm(n = 1:4, type = "ceil", mu = c(0, 2), sigma = c(1, 2),
            tails = 10),
    c(0, 0, -1, 0)
  )
  # matrix of parameters
  expect_equal(
    drrnorm(c(2:4), type = "nearest", mu = matrix(1, nrow = 1, ncol = 2)),
    c(1, 1, 1)
  )
})

test_that("drrnorm stops given invalid input", {
  expect_error(drrnorm(n = "5", type = "floor"), class = "incompatible_type")
  expect_error(drrnorm(1, type = 1), class = "incompatible_type")
  expect_error(drrnorm(1, type = "ceil", mu = list(1)), class = "incompatible_type")
  expect_error(drrnorm(1, type = "nearest", sigma = list(1)), class = "incompatible_type")
  expect_error(drrnorm(1, type = "floor", tails = "10"), class = "incompatible_type")
})

test_that("drrnorm stops given input outside of specified length", {
  expect_error(drrnorm(1, type = c("ceil", "floor")), class = "invalid_length")
  expect_error(drrnorm(1, type = "ceil", tails = c(1:3)), class = "invalid_length")
})

test_that("drrnorm stops given input outside of specified range", {
  expect_error(drrnorm(-1, type = "floor"), class = "invalid_range")
  expect_error(drrnorm(1, type = "ceil", sigma = -1), class = "invalid_range")
  expect_error(drrnorm(1, type = "nearest", tails = -3), class = "invalid_range")
})
