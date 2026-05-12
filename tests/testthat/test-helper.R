##### vectorize_parameter #####
test_that("vectorize_parameter returns vector of correct length", {
  # no change
  expect_equal(vectorize_parameter(c(1, 2, 3), 3), c(1, 2, 3))
  # extend by exact multiple
  expect_equal(vectorize_parameter(c(1, 2), 4), c(1, 2, 1, 2))
  # extend with a partial repeat at the end
  expect_equal(vectorize_parameter(c(1, 2, 3), 5), c(1, 2, 3, 1, 2))
  # scalar recycled to length > 1
  expect_equal(vectorize_parameter(5, 4), c(5, 5, 5, 5))
  # truncate when longer than desired
  expect_equal(vectorize_parameter(c(1, 2, 3, 4, 5), 3), c(1, 2, 3))
  # truncate to single value
  expect_equal(vectorize_parameter(c(10, 20, 30), 1), 10)
  # output is always the exact desired length
  expect_length(vectorize_parameter(c(1, 2), 7), 7)
  expect_length(vectorize_parameter(c(1, 2, 3, 4), 9), 9)
})


##### get_density #####
test_that("get_density returns numeric vector for normal distribution", {
  result <- get_density(n.quad = 8, x = c(0, 1, 2), dist = "normal",
                        mu = 0, sigma = 1)
  expect_true(is.numeric(result))
  expect_length(result, 3)
  # all densities non-negative
  expect_true(all(result >= 0))
})

test_that("get_density returns numeric vector for ALD distribution", {
  result <- get_density(n.quad = 8, x = c(0, 1, 2), dist = "ald",
                        mu = 0, sigma = 1, tau = 0.5)
  expect_true(is.numeric(result))
  expect_length(result, 3)
  expect_true(all(result >= 0))
})

test_that("get_density output length matches input x length", {
  expect_length(get_density(8, x = 1, dist = "normal", mu = 0, sigma = 1), 1)
  expect_length(get_density(8, x = c(1, 2), dist = "normal", mu = 0, sigma = 1), 2)
  expect_length(get_density(8, x = c(1, 2, 3), dist = "normal", mu = 0, sigma = 1), 3)
})

test_that("get_density increases with greater quadrature nodes", {
  # with a very smooth distribution the two estimates should be very close
  d8  <- get_density(n.quad = 8,  x = 1, dist = "normal", mu = 0, sigma = 1)
  d20 <- get_density(n.quad = 20, x = 1, dist = "normal", mu = 0, sigma = 1)
  expect_equal(d8, d20, tolerance = 1e-4)
})

test_that("get_density errors on unknown dist argument", {
  expect_error(
    get_density(n.quad = 8, x = 1, dist = "cauchy", mu = 0, sigma = 1)
  )
})


##### check_numeric #####
test_that("check_numeric passes for numeric input", {
  expect_no_error(check_numeric(1, "x"))
  expect_no_error(check_numeric(c(1, 2, 3), "x"))
  expect_no_error(check_numeric(1L, "x"))
  expect_no_error(check_numeric(Inf, "x"))
  expect_no_error(check_numeric(NaN, "x"))
})

test_that("check_numeric errors with incompatible_type for non-numeric input", {
  expect_error(check_numeric("a", "x"), class = "incompatible_type")
  expect_error(check_numeric(TRUE, "x"), class = "incompatible_type")
  expect_error(check_numeric(list(1), "x"), class = "incompatible_type")
  expect_error(check_numeric(NULL, "x"), class = "incompatible_type")
  expect_error(check_numeric(c("1", "2"), "x"), class = "incompatible_type")
})


# check_length
test_that("check_length passes when length is within bounds", {
  expect_no_error(check_length(1, "x", min_l = 1, max_l = 1))
  expect_no_error(check_length(c(1, 2), "x", min_l = 1, max_l = 5))
  expect_no_error(check_length(c(1, 2), "x", min_l = 2, max_l = 2))
  expect_no_error(check_length(c(1:10), "x", min_l = 1, max_l = Inf))
  expect_no_error(check_length(42, "x"))
})

test_that("check_length errors with invalid_length when too short", {
  expect_error(check_length(integer(0), "x", min_l = 1), class = "invalid_length")
  expect_error(check_length(1, "x", min_l = 2), class = "invalid_length")
  expect_error(check_length(c(1, 2), "x", min_l = 3), class = "invalid_length")
})

test_that("check_length errors with invalid_length when too long", {
  expect_error(check_length(c(1, 2, 3), "x", max_l = 2), class = "invalid_length")
  expect_error(check_length(c(1, 2), "x", min_l = 1, max_l = 1), class = "invalid_length")
})

# check_range
test_that("check_range passes for values within range", {
  # closed interval
  expect_no_error(check_range(0, "x", inclusive = "inclusive", min_val = 0, max_val = 1))
  expect_no_error(check_range(1, "x", inclusive = "inclusive", min_val = 0, max_val = 1))
  expect_no_error(check_range(0.5, "x", inclusive = "inclusive", min_val = 0, max_val = 1))
  # open interval
  expect_no_error(check_range(0.5, "x", inclusive = "exclusive", min_val = 0, max_val = 1))
  # closed min open max interval
  expect_no_error(check_range(0, "x", inclusive = "bottom", min_val = 0, max_val = 1))
  expect_no_error(check_range(0.9, "x", inclusive = "bottom", min_val = 0, max_val = 1))
  # open min closed max interval
  expect_no_error(check_range(1, "x", inclusive = "top", min_val = 0, max_val = 1))
  expect_no_error(check_range(0.1, "x", inclusive = "top", min_val = 0, max_val = 1))
})

test_that("check_range errors with invalid_range for values outside range", {
  expect_error(check_range(-1, "x", inclusive = "inclusive", min_val = 0, max_val = 1),
               class = "invalid_range")
  expect_error(check_range(2, "x", inclusive = "inclusive", min_val = 0, max_val = 1),
               class = "invalid_range")
  expect_error(check_range(c(0.5, 2), "x", inclusive = "inclusive", min_val = 0, max_val = 1),
               class = "invalid_range")
})

test_that("check_range errors at boundary for exclusive mode", {
  expect_error(check_range(0, "x", inclusive = "exclusive", min_val = 0, max_val = 1),
               class = "invalid_range")
  expect_error(check_range(1, "x", inclusive = "exclusive", min_val = 0, max_val = 1),
               class = "invalid_range")
})

test_that("check_range errors at correct boundary for bottom mode", {
  expect_error(check_range(1, "x", inclusive = "bottom", min_val = 0, max_val = 1),
               class = "invalid_range")
  expect_error(check_range(-0.1,"x", inclusive = "bottom", min_val = 0, max_val = 1),
               class = "invalid_range")
  expect_no_error(check_range(0, "x", inclusive = "bottom",  min_val = 0, max_val = 1))
})

test_that("check_range errors at correct boundary for top mode", {
  expect_error(check_range(0, "x", inclusive = "top", min_val = 0, max_val = 1),
               class = "invalid_range")
  expect_error(check_range(1.1, "x", inclusive = "top", min_val = 0, max_val = 1),
               class = "invalid_range")
  expect_no_error(check_range(1, "x", inclusive = "top", min_val = 0, max_val = 1))
})


# check_logical
test_that("check_logical passes silently for logical input", {
  expect_no_error(check_logical(TRUE,  "x"))
  expect_no_error(check_logical(FALSE, "x"))
})

test_that("check_logical errors with incompatible_type for non-logical input", {
  expect_error(check_logical(1, "x"), class = "incompatible_type")
  expect_error(check_logical(0, "x"), class = "incompatible_type")
  expect_error(check_logical("TRUE","x"), class = "incompatible_type")
  expect_error(check_logical(NULL, "x"), class = "incompatible_type")
  expect_error(check_logical(list(), "x"), class = "incompatible_type")
})


# check_character
test_that("check_character passes for valid rounding types", {
  expect_no_error(check_character("floor", "type"))
  expect_no_error(check_character("ceil", "type"))
  expect_no_error(check_character("nearest", "type"))
})

test_that("check_character errors with incompatible_type for invalid strings", {
  expect_error(check_character("round", "type"), class = "incompatible_type")
  expect_error(check_character("Floor", "type"), class = "incompatible_type")
  expect_error(check_character("CEIL", "type"), class = "incompatible_type")
  expect_error(check_character("", "type"), class = "incompatible_type")
  expect_error(check_character("ceiling", "type"), class = "incompatible_type")
})


# check_function_args
test_that("check_function_args passes with valid inputs", {
  expect_no_error(
    check_function_args(
      numeric_args = list(x = 1),
      length_args = list(x = 1),
      range_args = list(x = 0.5),
      logical_args = list(flag = TRUE),
      character_args = list(type = "floor"),
      min_l = list(1), max_l = list(1),
      min_range = list(0), max_range = list(1),
      inclusive = list("inclusive")
    )
  )
})

test_that("check_function_args indicates numeric error", {
  expect_error(
    check_function_args(numeric_args = list(x = "a")),
    class = "incompatible_type"
  )
})

test_that("check_function_args indicates length error", {
  expect_error(
    check_function_args(
      length_args = list(x = c(1, 2, 3)),
      min_l = list(1), max_l = list(1)),
    class = "invalid_length"
  )
})

test_that("check_function_args indicates range error", {
  expect_error(
    check_function_args(
      range_args = list(sigma = -1),
      inclusive  = list("exclusive"),
      min_range  = list(0),
      max_range  = list(Inf)
    ),
    class = "invalid_range"
  )
})

test_that("check_function_args indicates logical error", {
  expect_error(
    check_function_args(logical_args = list(log = 1)),
    class = "incompatible_type"
  )
})

test_that("check_function_args indicates character error", {
  expect_error(
    check_function_args(character_args = list(type = "truncate")),
    class = "incompatible_type"
  )
})

test_that("check_function_args handles NULL arguments without error", {
  expect_no_error(check_function_args())
  expect_no_error(check_function_args(numeric_args = NULL, logical_args = NULL))
})


