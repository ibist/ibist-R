test_that("melded endpoints satisfy the Fay-Lumbard tail equations", {
  # Renal-stone example. Both lower-tail quantiles are negative, so
  # the discordance distribution for each is Beta(m + 1, n - m).
  fit <- prop_paired_ci(12, 4, 38, method = "melded")
  lower <- fit$conf.int[1, "lower"]
  upper <- fit$conf.int[1, "upper"]
  direct_tail <- function(delta, b, c) {
    integrate(function(t) {
      pbeta((1 + delta / t) / 2, b, c + 1) * dbeta(t, 17, 22)
    }, -delta, 1, rel.tol = 1e-11)$value
  }
  expect_equal(direct_tail(lower, 12, 4), 0.025, tolerance = 1e-9)
  expect_equal(direct_tail(-upper, 4, 12), 0.025, tolerance = 1e-9)
  expect_equal(unname(fit$estimate), 8 / 38)
  # exact2x2 1.7.0 uses coarser numerical inversion.
  ref <- c(-0.0201581821537, 0.4204260149532)
  expect_lt(max(abs(as.numeric(fit$conf.int) - ref)), 1e-5)
})

test_that("melded bounds agree with the corresponding McNemar decision", {
  # 12 of 16 discordances gives p = .0384 one-sided and .0768 central.
  lower <- prop_paired_ci(12, 4, 38, method = "melded", side = "lower")
  central <- prop_paired_ci(12, 4, 38, method = "melded")
  reversed <- prop_paired_ci(4, 12, 38, method = "melded", side = "upper")
  bound <- lower$conf.int[1, "lower"]
  expect_gt(bound, 0)
  tail <- pbeta(bound, 16, 23) + integrate(function(t) {
    pbeta((1 + bound / t) / 2, 12, 5) * dbeta(t, 16, 23)
  }, bound, 1, rel.tol = 1e-11)$value
  expect_equal(tail, 0.05, tolerance = 1e-9)
  expect_equal(lower$conf.int[1, "upper"], 1)
  expect_lt(central$conf.int[1, "lower"], 0)
  expect_equal(as.numeric(reversed$conf.int),
               -rev(as.numeric(lower$conf.int)))
  expect_equal(prop_paired_ci(12, 4, 38, method = "melded",
                            conf_level = 0.975, side = "lower")$conf.int[1, 1],
               central$conf.int[1, 1])
})

test_that("melded bounds account for point masses at the boundaries", {
  none <- prop_paired_ci(0, 0, 12, method = "melded")
  discordance_upper <- qbeta(0.975, 1, 12)
  expect_equal(as.numeric(none$conf.int),
               c(-discordance_upper, discordance_upper))
  all <- prop_paired_ci(5, 0, 5, method = "melded", side = "lower")
  expect_equal(all$conf.int[1, "upper"], 1)
  opposite <- prop_paired_ci(0, 5, 5, method = "melded", side = "lower")
  expect_equal(as.numeric(opposite$conf.int), c(-1, 1))
  mixed <- prop_paired_ci(3, 4, 7, method = "melded", side = "lower")
  expect_equal(mixed$conf.int[1, "lower"], 2 * qbeta(0.05, 3, 5) - 1)
})
