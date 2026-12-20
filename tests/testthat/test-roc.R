test_that("ROC curves and areas agree for ordinary and tied scores", {
  roc <- roc_curve(c(1, 1, 0, 0), c(3, 1, 2, 0), event = 1)
  expect_s3_class(roc, "ibist_roc")
  expect_equal(roc$auc, 0.75)
  expect_equal(roc_auc(roc), 0.75)
  expect_equal(roc_auc(roc, fpr_lim = c(0, 1), tpr_lim = c(0.5, 1)),
               0.25)
})

test_that("ROC direction and validation are explicit", {
  high <- roc_curve(c(1, 1, 0, 0), c(3, 1, 2, 0), event = 1,
                    direction = "higher")
  low <- roc_curve(c(1, 1, 0, 0), c(0, 2, 1, 3), event = 1,
                   direction = "lower")
  expect_equal(high$auc, low$auc)
  expect_error(roc_curve(c(0, 1, 2), c(1, 2, 3), event = 1),
               "exactly two")
  expect_error(roc_auc(high, fpr_lim = c(0.5, 0.5)), "increasing")
})

test_that("ROC comparison procedures handle identical curves", {
  x <- roc_curve(c(1, 1, 0, 0), c(3, 1, 2, 0), event = 1)
  auc_test <- roc_auc_test(x, x)
  expect_equal(auc_test$estimate[["difference"]], 0)
  expect_equal(auc_test$p.value, 1)
  shape_test <- roc_curve_test(x, x, n_resamples = 99, seed = 12)
  expect_equal(shape_test$statistic[["ks"]], 0)
  expect_equal(shape_test$p.value, 1)
  expect_identical(roc_curve_test(x, x, n_resamples = 99, seed = 12),
                   shape_test)
  area_boot <- roc_auc_test(
    x, x, fpr_lim = c(0, 0.5), method = "bootstrap",
    n_resamples = 99, seed = 13
  )
  expect_equal(area_boot$p.value, 1)
  expect_equal(as.numeric(area_boot$conf.int), c(0, 0))
})

test_that("restricted curve comparison supports all distance statistics", {
  response <- c(1, 1, 0, 0)
  first <- roc_curve(response, c(3, 1, 2, 0), event = 1)
  second <- roc_curve(response, c(2, 0, 3, 1), event = 1)
  for (statistic in c("ks", "l1", "l2")) {
    result <- roc_curve_test(
      first, second, fpr_lim = c(0, 0.75), tpr_lim = c(0.25, 1),
      statistic = statistic, n_resamples = 99, seed = 29
    )
    expect_gte(result$statistic[[1L]], 0)
    expect_gte(result$p.value, 1 / 100)
    expect_lte(result$p.value, 1)
  }
})

test_that("ROC tests preserve one-sided alternatives and intervals", {
  response <- c(1, 1, 0, 0)
  good <- roc_curve(response, c(3, 1, 2, 0), event = 1)
  poor <- roc_curve(response, c(1, 0, 3, 2), event = 1,
                    direction = "higher")
  expect_gt(good$auc, poor$auc)
  result <- roc_auc_test(good, poor, alternative = "greater")
  expect_gt(result$p.value, 0)
  expect_true(is.infinite(result$conf.int[2L]))
  boot <- roc_auc_test(good, poor, method = "bootstrap", n_resamples = 99,
                       seed = 17)
  expect_lt(boot$p.value, 1)
})
