test_that("or_2x2_ci returns stable Wald intervals", {
  tab <- matrix(c(7, 27, 1, 33), nrow = 2, byrow = TRUE)

  wald <- or_2x2_ci(tab)
  gart <- or_2x2_ci(tab, method = "gart")

  expect_s3_class(wald, "ibist_ci")
  expect_equal(wald$estimate, c("odds ratio" = 8.555556), tolerance = 1e-6)
  expect_equal(as.numeric(wald$conf.int), c(0.9904903, 73.9003),
               tolerance = 1e-6)
  expect_equal(as.numeric(gart$conf.int), c(0.9827961, 37.7486),
               tolerance = 1e-6)
})

test_that("or_2x2_ci avoids integer overflow for large valid counts", {
  tab <- matrix(c(100000L, 200000L, 300000L, 400000L), nrow = 2, byrow = TRUE)
  result <- or_2x2_ci(tab)
  se <- sqrt(1 / 100000 + 1 / 200000 + 1 / 300000 + 1 / 400000)
  expected <- exp(log(2 / 3) + c(-1, 1) * qnorm(0.975) * se)

  expect_equal(unname(result$estimate), 2 / 3)
  expect_equal(as.numeric(result$conf.int), expected)
  expect_type(tab, "integer")
})

test_that("or_2x2_ci returns the four conditional intervals", {
  tab <- matrix(c(7, 27, 1, 33), nrow = 2, byrow = TRUE)

  exact <- or_2x2_ci(tab, method = c("cornfield", "baptista-pike"))
  midp <- or_2x2_ci(
    tab,
    method = c("cornfield", "baptista-pike"),
    midp = TRUE
  )

  expect_s3_class(exact, "ibist_ci")
  expect_s3_class(midp, "ibist_ci")
  expect_equal(exact$method, c("cornfield-exact", "baptista-pike-exact"))
  expect_equal(midp$method, c("cornfield-midp", "baptista-pike-midp"))
  expect_equal(exact$conf.int["baptista-pike-exact", ], c(lower = 1, upper = 195.495),
               tolerance = 0.01)
  expect_equal(midp$conf.int["baptista-pike-midp", ], c(lower = 1.3277, upper = 98.8359),
               tolerance = 1e-3)
})

test_that("or_2x2_ci supports multiple methods", {
  tab <- matrix(c(7, 27, 1, 33), nrow = 2, byrow = TRUE)
  result <- or_2x2_ci(tab, method = c("wald", "baptista-pike"))

  expect_s3_class(result, "ibist_ci")
  expect_equal(result$method, c("wald", "baptista-pike-exact"))
  expect_equal(result$estimate, c("odds ratio" = 8.555556), tolerance = 1e-6)
  expect_equal(rownames(result$conf.int), c("wald", "baptista-pike-exact"))
  expect_equal(colnames(result$conf.int), c("lower", "upper"))
})

test_that("Agresti-Min reproduces the paper's Table 1 interval", {
  tab <- matrix(c(2, 24, 1, 25), nrow = 2, byrow = TRUE)
  result <- or_2x2_ci(tab, method = "agresti-min")
  grid <- or_2x2_ci(tab, method = "agresti-min", inversion = "grid")
  comparison <- or_2x2_ci(tab, method = "unconditional",
                          tsmethod = "square")

  expect_equal(result$method, "agresti-min:root")
  expect_equal(round(as.numeric(result$conf.int), c(2, 1)), c(0.23, 29.4))
  expect_equal(grid$method, "agresti-min:grid")
  expect_equal(unname(grid$conf.int), unname(comparison$conf.int))
  expect_false(asym_check(result)$applicable)
  expect_error(or_2x2_ci(tab, method = "agresti-min", side = "lower"),
               "two-sided")
  expect_error(or_2x2_ci(tab, method = "wald", inversion = "grid"),
               "applies only")
})

test_that("or_2x2_ci validates inputs", {
  expect_error(or_2x2_ci(matrix(1:6, nrow = 2)), "2 x 2")
  expect_error(or_2x2_ci(matrix(c(1, 2, 3, -1), nrow = 2)), "non-negative")
  expect_error(or_2x2_ci(matrix(c(1, 2, 3, 4.5), nrow = 2)), "integer")
  expect_error(
    or_2x2_ci(matrix(c(1, 2, 3, 4), nrow = 2), conf_level = 1),
    "conf_level"
  )
  expect_error(
    or_2x2_ci(matrix(c(1, 2, 3, 4), nrow = 2), midp = NA),
    "midp"
  )
  expect_error(
    or_2x2_ci(matrix(c(1, 0, 3, 4), nrow = 2)),
    "positive"
  )
})
