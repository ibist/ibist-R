test_that("the book mesh example reproduces its common-effect summaries", {
  biologic.n <- c(66, 33, 82, 127)
  biologic.events <- c(9, 10, 32, 26)
  synthetic.n <- c(61, 37, 83, 126)
  synthetic.events <- c(5, 5, 18, 7)
  yi <- log(biologic.events * (synthetic.n - synthetic.events) /
              ((biologic.n - biologic.events) * synthetic.events))
  vi <- 1 / biologic.events + 1 / (biologic.n - biologic.events) +
    1 / synthetic.events + 1 / (synthetic.n - synthetic.events)
  fit <- meta(yi, vi, model = "random",
                       tau_method = "dersimonian-laird")
  expect_equal(fit$Q, 1.8855, tolerance = 5e-5)
  expect_equal(fit$Q_p.value, 0.5965, tolerance = 5e-5)
  expect_equal(fit$tau2, 0)
  expect_equal(fit$I2, 0)
  expect_equal(fit$H2, 1)
  expect_equal(fit$estimate, sum(yi / vi) / sum(1 / vi))
  expect_length(fit$prediction.interval, 2L)
})

test_that("all agreed random-effects estimators return valid summaries", {
  yi <- c(-1, -0.4, 0.5, 1.8, 2.1)
  vi <- rep(0.1, 5)
  methods <- c("dersimonian-laird", "hedges", "hunter-schmidt",
               "sidik-jonkman", "ml", "reml", "paule-mandel")
  fits <- lapply(methods, function(method) {
    meta(yi, vi, tau_method = method)
  })
  expect_true(all(vapply(fits, function(x) is.finite(x$tau2), logical(1))))
  expect_true(all(vapply(fits, function(x) x$tau2 >= 0, logical(1))))
  expect_true(all(vapply(fits, function(x) {
    length(x$conf.int) == 2L && length(x$prediction.interval) == 2L
  }, logical(1))))
  pm <- meta(yi, vi, tau_method = "paule-mandel")
  pm_weights <- 1 / (vi + pm$tau2)
  pm_mean <- sum(pm_weights * yi) / sum(pm_weights)
  expect_equal(sum(pm_weights * (yi - pm_mean)^2), length(yi) - 1,
               tolerance = 1e-7)
})

test_that("tau-squared estimators match metafor reference calculations", {
  yi <- c(-1, -0.4, 0.5, 1.8, 2.1)
  vi <- c(0.12, 0.08, 0.2, 0.15, 0.09)
  methods <- c("dersimonian-laird", "hedges", "hunter-schmidt",
               "sidik-jonkman", "ml", "reml", "paule-mandel")
  reference <- c(1.89398564295, 1.687, 1.45420828431, 1.68623911227,
                 1.35726858436, 1.72055278666, 1.7040756597)
  reference.I2 <- c(94.153725370939, 93.483165189310, 92.517995149373,
                    93.480416290394, 92.026221279187, 93.602120269242,
                    93.544251294251)
  reference.H2 <- c(17.104909766454, 15.344872611465, 13.365401653224,
                    15.338402642589, 12.541105478508, 15.630178154061,
                    15.490070099995)
  fits <- lapply(methods, function(method) {
    meta(yi, vi, tau_method = method)
  })
  expect_equal(vapply(fits, `[[`, numeric(1), "tau2"), reference,
               tolerance = 5e-6)
  expect_equal(vapply(fits, `[[`, numeric(1), "I2"), reference.I2,
               tolerance = 1e-5)
  expect_equal(vapply(fits, `[[`, numeric(1), "H2"), reference.H2,
               tolerance = 3e-5)
})

test_that("common-effect model uses inverse-variance weights", {
  yi <- c(0.2, 0.5, -0.1)
  vi <- c(0.04, 0.09, 0.16)
  fit <- meta(yi, vi, model = "common")
  weights <- 1 / vi
  estimate <- sum(weights * yi) / sum(weights)
  expect_equal(fit$estimate, estimate)
  expect_equal(fit$std.error, sqrt(1 / sum(weights)))
  expect_equal(fit$tau2, 0)
  expect_null(fit$prediction.interval)
})

test_that("meta-analysis validates inputs and provides an inspectable result", {
  fit <- meta(c(0.1, 0.3, 0.2), c(0.1, 0.2, 0.1))
  expect_s3_class(fit, "ibist_meta")
  expect_equal(fit$k, 3L)
  expect_equal(nrow(as.data.frame(fit)), 3L)
  expect_output(print(fit), "Inverse-variance meta-analysis")
  expect_error(meta(1, 0.2), "at least two studies")
  expect_error(meta(c(1, 2), c(0, 1)), "strictly positive")
  expect_error(meta(c(1, NA), c(1, 1)), "finite numeric")
  expect_error(meta(c(1, 2), c(1, 1), conf_level = 1),
               "conf_level")
  expect_error(meta(c(1, 2), c(1, 1), tau_method = "DL"),
               "should be one of")
})
