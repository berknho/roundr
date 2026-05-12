###### drdald ######
test_that("drdald returns vector of densities", {
  # single value using default arguments
  expect_equal(
    drdald(1),
    0.154818122
  )
  # single parameter for all arguments
  expect_equal(
    drdald(x = 1, mu = 1, sigma = 2, tau = 0.5,
            n.quad = 8, thresh = 1e-21, log = TRUE),
    -2.16105834
  )
  # vector input
  expect_equal(
    drdald(x = c(0, 1, 5)),
    c(0.2130613194, 0.1548181217, 0.0209523544)
  )
  # vector of parameters
  expect_equal(
    drdald(x = c(0, 1, 5), mu = c(0, 2), sigma = c(1, 4), tau = c(0.1, 0.2, 0.3)),
    c(0.0466479624, 0.0810264848, 0.0446399528)
  )
  # matrix of parameters
  expect_equal(
    drdald(c(2:4), mu = matrix(1, nrow = 1, ncol = 2)),
    c(0.1548181217, 0.0939019375, 0.0569544041)
  )
  # values that should return 0
  expect_equal(
    drdald(x = 0.5),
    0
  )
  # vector that should contain a 0
  expect_equal(
    drdald(x = seq(from = 0, to = 1, by = 0.5)),
    c(0.213061319, 0, 0.154818122)
  )
  # log works
  expect_equal(
    drdald(1, log = TRUE),
    log(drdald(1, log = FALSE))
  )
})

test_that("drdald stops given invalid input", {
  expect_error(drdald(x = list(1, 2, 3)), class = "incompatible_type")
  expect_error(drdald(1, mu = list(1)), class = "incompatible_type")
  expect_error(drdald(1, sigma = list(1)), class = "incompatible_type")
  expect_error(drdald(1, tau = list(1)), class = "incompatible_type")
  expect_error(drdald(1, n.quad = "7"), class = "incompatible_type")
  expect_error(drdald(1, thresh = "1e-20"), class = "incompatible_type")
  expect_error(drdald(1, log = 1), class = "incompatible_type")
})

test_that("drdald stops given input outside of specified length", {
  expect_error(drdald(1, n.quad = c(1, 2)), class = "invalid_length")
  expect_error(drdald(1, thresh = c(1, 2)), class = "invalid_length")
  expect_error(drdald(1, log = c(TRUE, FALSE)), class = "invalid_length")
})

test_that("drdald stops given input outside of specified range", {
  expect_error(drdald(1, sigma = -1), class = "invalid_range")
  expect_error(drdald(1, tau = 0), class = "invalid_range")
  expect_error(drdald(1, tau = 1), class = "invalid_range")
  expect_error(drdald(1, n.quad = -1), class = "invalid_range")
  expect_error(drdald(1, thresh = 0), class = "invalid_range")
  expect_error(drdald(1, thresh = Inf), class = "invalid_range")
})

###### drpald ######
test_that("drpald returns vector of cumulative densities", {
  # single value using default arguments
  expect_equal(
    drpald(1),
    0.761348772
  )
  # single parameter for all arguments
  expect_equal(
    drpald(q = 1, mu = 1, sigma = 2, tau = 0.5,
            lower.tail = TRUE, log.p = TRUE,
            n.quad = 8, thresh = 1e-20, tails = 13),
    -0.585304144
  )
  # vector input
  expect_equal(
    drpald(q = c(0, 1, 5)),
    c(0.606530650, 0.761348772, 0.967702060)
  )
  # vector of parameters
  expect_equal(
    drpald(q = c(0, 1, 5), mu = c(0, 2), sigma = c(1, 4),
           tau = c(0.25, 0.5, 0.75)),
    c(0.336402349, 0.470012378, 0.995758596)
  )
  # matrix of parameters
  expect_equal(
    drpald(c(2:4), mu = matrix(1:2, nrow = 1, ncol = 2)),
    c(0.761348772, 0.761348772, 0.912205113)
  )
  # log works
  expect_equal(
    drpald(1, log = TRUE),
    log(drpald(1, log = FALSE))
  )
})

test_that("drpald stops given invalid input", {
  expect_error(drpald(q = list(1)), class = "incompatible_type")
  expect_error(drpald(1, mu = list(1)), class = "incompatible_type")
  expect_error(drpald(1, sigma = list(1)), class = "incompatible_type")
  expect_error(drpald(1, tau = list(0.5)), class = "incompatible_type")
  expect_error(drpald(1, lower.tail = "TRUE"), class = "incompatible_type")
  expect_error(drpald(1, log.p = "TRUE"), class = "incompatible_type")
  expect_error(drpald(1, n.quad = "7"), class = "incompatible_type")
  expect_error(drpald(1, thresh = "1e-20"), class = "incompatible_type")
  expect_error(drpald(1, tails = "10"), class = "incompatible_type")
})

test_that("drpald stops given input outside of specified length", {
  expect_error(drpald(1, lower.tail = c(TRUE, FALSE)), class = "invalid_length")
  expect_error(drpald(1, log.p = c(TRUE, FALSE)), class = "invalid_length")
  expect_error(drpald(1, n.quad = c(6, 7, 8)), class = "invalid_length")
  expect_error(drpald(1, thresh = c(1e-20, 1e-5)), class = "invalid_length")
  expect_error(drpald(1, tails = c(10, 35)), class = "invalid_length")
})

test_that("drpald stops given input outside of specified range", {
  expect_error(drpald(1, sigma = -1), class = "invalid_range")
  expect_error(drpald(1, tau = 0), class = "invalid_range")
  expect_error(drpald(1, tau = 1), class = "invalid_range")
  expect_error(drpald(1, n.quad = 0), class = "invalid_range")
  expect_error(drpald(1, thresh = 0), class = "invalid_range")
  expect_error(drpald(1, thresh = Inf), class = "invalid_range")
  expect_error(drpald(1, tails = 0), class = "invalid_range")
})

###### drrald ######
test_that("drrald returns a vector of randomly generated values from a rounded asymmetric Laplace distribution", {
  set.seed(832)
  # single value using default arguments
  expect_equal(
    drrald(1, "floor"),
    -1
  )
  # single parameter for all arguments
  expect_equal(
    drrald(n = 1, type = "floor", mu = 1, sigma = 2, tau = 0.75, tails = 10),
    -1
  )
  # take length of object
  expect_equal(
    drrald(n = 3:6, "floor"),
    c(-2, -2, -6, -1)
  )
  # vector of parameters
  expect_equal(
    drrald(n = 1:4, type = "ceil", mu = c(0, 2), sigma = c(1, 2),
           tau = c(0.5, 0.25), tails = 10),
    c(-1, 15, -4, -2)
  )
  # matrix of parameters
  expect_equal(
    drrald(c(2:4), type = "nearest", mu = matrix(1, nrow = 1, ncol = 2)),
    c(1, 1, 2)
  )
})

test_that("drrald stops given invalid input", {
  expect_error(drrald(n = "5", type = "floor"), class = "incompatible_type")
  expect_error(drrald(1, type = 1), class = "incompatible_type")
  expect_error(drrald(1, type = "ceil", mu = list(1)), class = "incompatible_type")
  expect_error(drrald(1, type = "nearest", sigma = list(1)), class = "incompatible_type")
  expect_error(drrald(1, type = "floor", tau = list(1)), class = "incompatible_type")
  expect_error(drrald(1, type = "ceil", tails = "10"), class = "incompatible_type")
})

test_that("drrald stops given input outside of specified length", {
  expect_error(drrald(1, type = c("floor", "ceil")), class = "invalid_length")
  expect_error(drrald(1, type = "floor", tails = c(10, 35)), class = "invalid_length")
})

test_that("drrald stops given input outside of specified range", {
  expect_error(drrald(n = 0, type = "floor"), class = "invalid_range")
  expect_error(drrald(1, type = "floor", sigma = -1), class = "invalid_range")
  expect_error(drrald(1, type = "floor", tau = 0), class = "invalid_range")
  expect_error(drrald(1, type = "floor", tau = 1), class = "invalid_range")
  expect_error(drrald(1, type = "floor", tails = 0), class = "invalid_range")
})
