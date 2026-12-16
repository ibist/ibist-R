test_that("agreement_test matches the internal kappa calculation", {
  ratings <- matrix(c(9, 1, 2, 8), 2, byrow = TRUE)
  for (weights in c("unweighted", "linear", "quadratic")) {
    for (variance in c("fce", "delta")) {
      for (alternative in c("two.sided", "greater", "less")) {
        args <- list(x = ratings, weights = weights, conf_level = 0.9,
                     alternative = alternative, test_variance = variance)
        expect_warning(old <- do.call(ibist:::cohen_kappa_test, args), NA)
        expect_warning(new <- do.call(agreement_test, args), NA)
        old$data.name <- new$data.name <- NULL
        expect_identical(new, old)
      }
    }
  }
  expect_identical(agreement_test(ratings)$data.name, "ratings")
  expect_identical(agreement_test(ratings, "linear")$weight.method, "linear")
})

test_that("agreement weights retain empty categories and category positions", {
  ratings <- matrix(c(4, 0, 1, 0, 0, 0, 2, 0, 5), 3, byrow = TRUE)
  result <- agreement_test(ratings, weights = "linear")
  expect_equal(result$weights, rbind(c(1, 0.5, 0), c(0.5, 1, 0.5),
                                   c(0, 0.5, 1)))
  expect_equal(result$n, 12)
  old <- ibist:::cohen_kappa_test(ratings, weights = "linear")
  expect_equal(result$estimate, old$estimate)
  dimnames(ratings) <- list(c("1", "2", "10"), c("1", "2", "10"))
  expect_equal(agreement_test(ratings, weights = "linear")$estimate,
               result$estimate)
  custom <- diag(3)
  expect_identical(agreement_test(ratings, weights = custom)$weight.method,
                   "custom")
})

test_that("agreement_test validates precision without changing the old API", {
  ratings <- matrix(c(9, 1, 2, 8), 2, byrow = TRUE)
  expect_error(agreement_test(matrix(0, 2, 2)), "positive total")
  expect_error(agreement_test(matrix(1:6, 2)), "square")
  expect_error(agreement_test(matrix(c(1, 0, 0, 0), 2)), "undefined")
  expect_error(agreement_test(ratings, weights = matrix(1, 2, 2)), "undefined")
  expect_error(agreement_test(diag(4, 2), test_variance = "delta"),
                "selected test variance")
  expect_error(agreement_test(ratings, weights = "other"))
  expect_error(agreement_test(ratings, conf_level = 1))
  expect_error(agreement_test(ratings, test_variance = "other"))
  expect_error(agreement_test(matrix(c(2^53, 1, 1, 1), 2)), "2\\^53")
})
