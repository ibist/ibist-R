test_that("rate_1s_ci returns stable exact intervals", {
  result <- rate_1s_ci(5, exposure = 10)

  expect_s3_class(result, "ibist_ci")
  expect_output(print(result), "95% confidence interval")
  expect_equal(unname(result$estimate), 0.5)
  expect_equal(as.numeric(result$conf.int), c(0.1623486, 1.1668332),
               tolerance = 1e-7)
})

test_that("Daly rate interval matches its gamma and zero-count formulas", {
  zero <- rate_1s_ci(0, exposure = 1, method = c("daly", "exact"))
  positive <- rate_1s_ci(5, exposure = 10, method = c("daly", "exact"))
  lower <- rate_1s_ci(0, exposure = 2, method = "daly", side = "lower")
  upper <- rate_1s_ci(0, exposure = 2, method = "daly", side = "upper")

  expect_equal(unname(zero$conf.int["daly", ]), c(0, -log(0.05)))
  expect_equal(unname(zero$conf.int["exact", ]), c(0, qchisq(0.975, 2) / 2))
  expect_equal(unname(positive$conf.int["daly", ]),
               unname(positive$conf.int["exact", ]))
  expect_equal(as.numeric(lower$conf.int), c(0, Inf))
  expect_equal(as.numeric(upper$conf.int), c(0, -log(0.05) / 2))
  expect_false(asym_check(rate_1s_ci(0, method = "daly"))$applicable)
})

test_that("rate_1s_ci methods return stable intervals", {
  methods <- c("score", "wilson-hilferty", "wald", "log")
  expected <- list(
    score = c(0.2135701, 1.1705758),
    `wilson-hilferty` = c(0.1611348, 1.1668164),
    wald = c(0.06173873, 0.93826127),
    log = c(0.2081139, 1.2012652)
  )

  for (method in methods) {
    result <- rate_1s_ci(5, exposure = 10, method = method, correct = FALSE)
    expect_equal(as.numeric(result$conf.int), expected[[method]],
                 tolerance = 1e-7)
  }
})

test_that("rate_1s_ci Wilson-Hilferty continuity correction uses midpoint", {
  result <- rate_1s_ci(5, exposure = 10, method = "wilson-hilferty",
                       correct = TRUE)

  expect_equal(as.numeric(result$conf.int), c(0.1896388, 1.0959559),
               tolerance = 1e-7)
})

test_that("rate_2s_ci returns log-Wald rate ratio intervals", {
  result <- rate_2s_ci(
    x = c(151, 55), exposure = c(57518.1, 74573.5)
  )

  expect_s3_class(result, "ibist_ci")
  expect_equal(unname(result$estimate["rate ratio"]), 3.559543,
               tolerance = 1e-6)
  expect_equal(as.numeric(result$conf.int), c(2.614178, 4.846780),
               tolerance = 1e-6)
})

test_that("rate_2s_ci returns transformed binomial intervals", {
  score <- rate_2s_ci(x = c(151, 55), exposure = c(57518.1, 74573.5),
                      method = "score")
  exact <- rate_2s_ci(x = c(9, 12), exposure = c(1817.6, 7496.3),
                      method = "exact")
  poisson <- poisson.test(x = c(9, 12), T = c(1817.6, 7496.3))

  expect_equal(as.numeric(score$conf.int), c(2.617350, 4.840907),
               tolerance = 1e-6)
  expect_equal(as.numeric(exact$conf.int), as.numeric(poisson$conf.int),
               tolerance = 1e-12)
})

test_that("rate_test handles one- and two-sample tests", {
  one_sample <- rate_test(x = 411, exposure = 25800, r = 0.0119,
                          correct = FALSE)
  two_sample <- rate_test(x = c(12, 5), exposure = c(100, 80),
                          correct = FALSE)

  expect_s3_class(one_sample, "htest")
  expect_s3_class(two_sample, "htest")
  expect_equal(unname(one_sample$estimate), 411 / 25800)
  expect_equal(two_sample$p.value, 0.2122691, tolerance = 1e-6)
})

test_that("rate_test reports a log-Wald rate ratio interval for two samples", {
  result <- rate_test(
    x = c(151, 55), exposure = c(57518.1, 74573.5)
  )

  expect_equal(unname(result$estimate["rate ratio"]), 3.559543,
               tolerance = 1e-6)
  expect_equal(as.numeric(result$conf.int), c(2.614178, 4.846780),
               tolerance = 1e-6)
  expect_equal(unname(result$null.value), 1)
  expect_named(result$null.value, "rate ratio")
  expect_match(result$method, "rate ratio by log-Wald")
})

test_that("rate_test uses score interval for one-sample rate", {
  greater <- rate_test(x = 411, exposure = 25800, r = 0.0119,
                       alternative = "greater")
  less <- rate_test(x = 411, exposure = 25800, r = 0.0119,
                    alternative = "less")
  score_ci <- rate_1s_ci(411, exposure = 25800,
                         conf_level = 0.9,
                         method = "score")$conf.int

  expect_equal(as.numeric(greater$conf.int), c(score_ci[1], Inf))
  expect_equal(as.numeric(less$conf.int), c(0, score_ci[2]))
  expect_equal(attr(greater$conf.int, "conf.level"), 0.95)
})

test_that("rate_test handles one-sided alternatives", {
  greater <- rate_test(x = 411, exposure = 25800, r = 0.0119,
                       alternative = "greater", correct = FALSE)
  less <- rate_test(x = 411, exposure = 25800, r = 0.0119,
                    alternative = "less", correct = FALSE)

  expect_equal(greater$p.value, 1.47588e-09, tolerance = 1e-6)
  expect_equal(greater$p.value + less$p.value, 1, tolerance = 1e-12)
  expect_equal(greater$alternative, "greater")
  expect_equal(less$alternative, "less")
})

test_that("rate functions validate inputs", {
  expect_error(rate_1s_ci(-1), "non-negative integer")
  expect_error(rate_1s_ci(1, exposure = 0), "positive")
  expect_error(rate_2s_ci(c(1, 2, 3)), "length-2")
  expect_error(rate_2s_ci(c(1, 2), exposure = c(1, 0)), "positive")
  expect_error(rate_2s_ci(c(0, 0)), "at least one event")
  expect_error(rate_2s_ci(c(0, 2), method = "log"),
               "requires positive event counts")
  expect_equal(as.numeric(rate_2s_ci(c(0, 2), method = "score")$conf.int[1]),
               0)
  expect_error(rate_test(x = c(1, 2), exposure = 1), "same length")
  expect_error(rate_test(x = c(0, 0), exposure = c(1, 1)),
               "at least one event")
  expect_error(rate_test(x = c(0, 2), exposure = c(1, 1)),
               "requires positive event counts")
})

test_that("rate CI functions support multiple methods", {
  one <- rate_1s_ci(5, exposure = 10,
                     method = c("exact", "score", "log"))
  two <- rate_2s_ci(c(151, 55), exposure = c(57518.1, 74573.5),
                    method = c("log", "score"))

  expect_s3_class(one, "ibist_ci")
  expect_equal(one$method, c("exact", "score", "log"))
  expect_equal(rownames(one$conf.int), c("exact", "score", "log"))
  expect_s3_class(two, "ibist_ci")
  expect_equal(two$method, c("log", "score"))
  expect_equal(rownames(two$conf.int), c("log", "score"))
})
