test_that("power_p1s_test returns stable normal and exact results", {
  normal <- power_p1s_test(n = 50, p0 = 0.1, p1 = 0.25)
  exact <- power_p1s_test(n = 50, p0 = 0.1, p1 = 0.25, exact = TRUE)

  expect_s3_class(normal, "power.htest")
  expect_s3_class(exact, "power.htest")
  expect_equal(normal$power, 0.8624926, tolerance = 1e-7)
  expect_true(exact$achieved.sig.level <= exact$sig.level)
})

test_that("power functions share the base-aligned normal defaults", {
  expect_identical(formals(power_p1s_test)$correct, FALSE)
  expect_identical(formals(power_p1s_test)$strict, FALSE)
  expect_identical(formals(power_p2s_test)$correct, FALSE)
  expect_identical(formals(power_p2s_test)$strict, FALSE)

  default <- power_p1s_test(n = 50, p0 = 0.1, p1 = 0.25)
  explicit <- power_p1s_test(
    n = 50, p0 = 0.1, p1 = 0.25, correct = FALSE, strict = FALSE
  )
  expect_equal(default$power, explicit$power)
})

test_that("one-sample exact mid-p methods use their stated rejection rules", {
  n <- 35
  p0 <- 0.1
  p1 <- 0.25
  alpha <- 0.05
  x <- 0:n

  lower_midp <- pbinom(x - 1, n, p0) + 0.5 * dbinom(x, n, p0)
  upper_midp <- pbinom(x, n, p0, lower.tail = FALSE) +
    0.5 * dbinom(x, n, p0)
  reject <- 2 * pmin(lower_midp, upper_midp) <= alpha
  expected_midp <- sum(dbinom(x[reject], n, p1))

  midp <- power_p1s_test(
    n = n, p0 = p0, p1 = p1, power = NULL,
    alternative = "two.sided", exact = TRUE, exact_method = "midp"
  )
  expect_equal(midp$power, expected_midp)

  k_lo <- qbinom(alpha / 2, n, p0) - 1L
  k_hi <- qbinom(1 - alpha / 2, n, p0) + 1L
  expected_rand <-
    pbinom(k_lo - 1, n, p1) + 0.5 * dbinom(k_lo, n, p1) +
    pbinom(k_hi, n, p1, lower.tail = FALSE) +
    0.5 * dbinom(k_hi, n, p1)

  midp_rand <- power_p1s_test(
    n = n, p0 = p0, p1 = p1, power = NULL,
    alternative = "two.sided", exact = TRUE,
    exact_method = "midp-rand"
  )
  expect_equal(midp_rand$power, expected_rand)
})

test_that(
  "randomized mid-p tails treat upper and lower boundaries symmetrically",
  {
  upper <- power_p1s_test(
    n = 35, p0 = 0.1, p1 = 0.25, power = NULL,
    alternative = "greater", exact = TRUE,
    exact_method = "midp-rand"
  )
  lower <- power_p1s_test(
    n = 35, p0 = 0.9, p1 = 0.75, power = NULL,
    alternative = "less", exact = TRUE,
    exact_method = "midp-rand"
  )

  expect_equal(upper$power, lower$power)
  expect_equal(upper$achieved.sig.level, lower$achieved.sig.level)
  }
)

test_that("power_p2s_test returns stable unequal-allocation power", {
  result <- power_p2s_test(n = 100, p1 = 0.3, p2 = 0.5,
                           group_rate = 2)

  expect_s3_class(result, "power.htest")
  expect_equal(result$power, 0.9192899, tolerance = 1e-7)
  expect_equal(result$method, "Two-sample proportions power calculation")
  expect_equal(
    result$note,
    "n is number in the 1st group; no continuity correction"
  )
})

test_that("power functions solve sample sizes", {
  one_sample <- power_p1s_test(p0 = 0.1, p1 = 0.25, power = 0.8)
  two_sample <- power_p2s_test(p1 = 0.3, p2 = 0.5, power = 0.8,
                               group_rate = 1.5)

  expect_equal(one_sample$n, 40.31589, tolerance = 1e-6)
  expect_equal(two_sample$n, 77.91435, tolerance = 1e-6)
})

test_that("power_p1s_test solves missing effect and significance inputs", {
  p1_result <- power_p1s_test(n = 50, p0 = 0.1, power = 0.8)
  p0_result <- power_p1s_test(n = 50, p1 = 0.25, power = 0.8)
  sig_result <- power_p1s_test(n = 50, p0 = 0.1, p1 = 0.25,
                               sig_level = NULL, power = 0.8)
  less_result <- power_p1s_test(n = 50, p0 = 0.25, power = 0.8,
                                alternative = "less")

  expect_equal(p1_result$p1, 0.2335085, tolerance = 1e-6)
  expect_equal(p0_result$p0, 0.1112904, tolerance = 1e-6)
  expect_equal(sig_result$sig.level, 0.02029989, tolerance = 1e-6)
  expect_equal(less_result$p1, 0.1117713, tolerance = 1e-6)
})

test_that("power_p2s_test defaults agree with stats::power.prop.test", {
  result <- power_p2s_test(n = 100, p1 = 0.3, p2 = 0.5,
                           group_rate = 1)
  stats_result <- stats::power.prop.test(n = 100, p1 = 0.3, p2 = 0.5,
                                         sig.level = 0.05,
                                         alternative = "two.sided")

  expect_equal(result$power, stats_result$power)
  expect_equal(result$method, "Two-sample proportions power calculation")
  expect_equal(
    result$note,
    "n is number in the 1st group; no continuity correction"
  )
})

test_that("power functions validate inputs", {
  expect_error(power_p1s_test(n = 10, p0 = 0.1, p1 = 0.2,
                              power = 0.8),
               "Exactly one")
  expect_error(power_p1s_test(n = NULL, p0 = 0.1, p1 = 0.2,
                              power = 0.8, max_n = 0),
               "max_n")
  expect_error(power_p2s_test(n = 10, p1 = -0.1, p2 = 0.2),
               "p1")
  expect_error(power_p2s_test(n = 10, p1 = 0.1, p2 = 0.2,
                              group_rate = 0),
               "group_rate")
  expect_error(power_p2s_test(n = 10, p1 = 0.1, p2 = 1),
               "p2")
  expect_error(power_p1s_test(n = c(10, 20), p0 = 0.1, p1 = 0.2,
                              power = NULL),
               "n")
  expect_error(power_p1s_test(n = 10, p0 = 0.1, p1 = 0.2,
                              power = NULL, correct = NA),
               "correct")
  expect_error(power_p2s_test(n = 10, p1 = 0.1, p2 = 0.2,
                              correct = c(TRUE, FALSE)),
               "correct")
  expect_error(power_p2s_test(n = 10, p1 = 0.1, p2 = 0.2,
                              tol = c(1e-4, 1e-5)),
               "tol")
})
