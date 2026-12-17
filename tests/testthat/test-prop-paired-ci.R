test_that("prop_paired_ci returns stable Wald-family intervals", {
  result <- prop_paired_ci(b = 8, c = 25, n = 180, method = "wald")
  corrected <- prop_paired_ci(
    b = 8, c = 25, n = 180, method = "wald", correct = TRUE
  )
  agresti_min <- prop_paired_ci(b = 8, c = 25, n = 180, method = "agresti-min")

  expect_s3_class(result, "ibist_ci")
  expect_equal(result$estimate, c("proportion difference" = -17 / 180))
  expect_equal(dim(result$conf.int), c(1L, 2L))
  expect_equal(rownames(result$conf.int), "wald")
  expect_equal(rownames(corrected$conf.int), "wald-corrected")
  expect_equal(as.numeric(result$conf.int), c(-0.155455, -0.03343391),
               tolerance = 1e-5)
  expect_equal(as.numeric(corrected$conf.int), c(-0.1610106, -0.02787836),
               tolerance = 1e-5)
  expect_equal(as.numeric(agresti_min$conf.int), c(-0.1547155, -0.03209658),
               tolerance = 1e-5)
})

test_that("prop_paired_ci score interval matches book exercise values", {
  ci1 <- prop_paired_ci(b = 160, c = 3, n = 320)$conf.int
  ci2 <- prop_paired_ci(b = 154, c = 3, n = 320)$conf.int
  ci3 <- prop_paired_ci(b = 43, c = 23, n = 320)$conf.int
  ci4 <- prop_paired_ci(b = 23, c = 96, n = 320)$conf.int

  expect_equal(as.numeric(ci1), c(0.4334417, 0.5466968), tolerance = 1e-4)
  expect_equal(as.numeric(ci2), c(0.4149951, 0.5281011), tolerance = 1e-4)
  expect_equal(as.numeric(ci3), c(0.01306769, 0.11320331), tolerance = 1e-4)
  expect_equal(as.numeric(ci4), c(-0.2902044, -0.1657910), tolerance = 1e-4)
})

test_that("prop_paired_ci validates inputs", {
  expect_error(prop_paired_ci(1, 2, 2), "must not exceed")
  expect_error(prop_paired_ci(1.5, 2, 5), "integer")
  expect_error(prop_paired_ci(1, -2, 5), "non-negative")
  expect_error(prop_paired_ci(1, 2, 5, conf_level = 1), "conf_level")
  expect_error(prop_paired_ci(1, 2, 5, correct = TRUE), "only to Wald")
})

test_that("prop_paired_ci supports Wang's exact interval", {
  result <- prop_paired_ci(
    b = 3, c = 0, n = 4, method = "wang", precision = 0.0001
  )

  expect_s3_class(result, "ibist_ci")
  expect_equal(as.numeric(result$conf.int), c(-0.2494, 0.9937),
               tolerance = 1e-4)
  expect_equal(result$method, "wang")
})

test_that("prop_paired_ci supports multiple methods", {
  result <- prop_paired_ci(
    b = 8, c = 25, n = 180, method = c("score", "wald")
  )

  expect_s3_class(result, "ibist_ci")
  expect_equal(result$method, c("score", "wald"))
  expect_equal(result$estimate, c("proportion difference" = -17 / 180))
  expect_equal(rownames(result$conf.int), c("score", "wald"))
  expect_equal(colnames(result$conf.int), c("lower", "upper"))
  expect_equal(attr(result$conf.int, "conf.level"), 0.95)
})

test_that("paired score handles completely discordant boundaries", {
  for (sign in c(-1, 1)) {
    result <- prop_paired_ci(if (sign > 0) 8 else 0,
                             if (sign < 0) 8 else 0, 8)
    z2 <- qnorm(0.975)^2
    bound <- (8 - z2) / (8 + z2)
    expected <- if (sign > 0) c(bound, 1) else c(-1, -bound)
    expect_equal(as.numeric(result$conf.int), expected, tolerance = 1e-4)
  }
  expect_error(prop_paired_ci(0, 0, 0, method = "wald"), "positive")
})
