test_that("GLM tests reproduce published SAS examples", {
  d <- utils::read.csv(test_path("fixtures", "glm-gof-sas-mroz.csv"))
  fit <- glm(observed ~ ., d, family = binomial(),
              control = glm.control(epsilon = 1e-10))
  methods <- c("pearson", "deviance", "hosmer-lemeshow", "osius-rojek",
                "stukel")
  result <- suppressWarnings(glm_gof(fit, methods))
  expected <- c(538.4877, 606.5035, 13.2967, 0.8412, 2.2581)
  values <- vapply(result, function(z) unname(z$statistic), numeric(1))
  expect_true(all(abs(values - expected) <= 5.1e-5))
  expect_equal(vapply(result, function(z) unname(z$parameter), numeric(1)),
                 setNames(c(544, 544, 8, 1, 2), methods))
  expect_equal(result[[3]]$groups$n, c(rep(55, 9), 57))
  expect_equal(nrow(as.data.frame(result)), 5L)
})

test_that("Pearson and deviance match independent native statistics", {
  d <- data.frame(y = c(42, 37, 1, 101, 73, 14),
    car = factor(rep(c("small", "medium", "large"), 2)),
    age = factor(rep(1:2, each = 3)),
    exposure = c(500, 1200, 100, 400, 500, 300))
  fit <- glm(y ~ car + age + offset(log(exposure)), d, family = poisson())
  result <- suppressWarnings(glm_gof(fit, c("pearson", "deviance")))
  expect_equal(unname(result[[1]]$statistic), 2.8416, tolerance = 2e-5)
  expect_equal(unname(result[[2]]$statistic), 2.8207, tolerance = 2e-5)
  expect_equal(unname(result[[1]]$statistic),
                 sum(residuals(fit, type = "pearson")^2))
  expect_equal(unname(result[[2]]$statistic), deviance(fit))
})

test_that("GLM goodness-of-fit accepts a factor binomial response", {
  utils::data(fluorosis, package = "ibist")
  OM0 <- fluorosis[fluorosis$om == 0, ]
  factor_fit <- stats::glm(
    fluorosis ~ amox + factor(fl_lev), family = stats::binomial(),
    weights = count, data = OM0
  )
  numeric_data <- OM0
  numeric_data$fluorosis <- as.numeric(as.character(numeric_data$fluorosis))
  numeric_fit <- stats::glm(
    fluorosis ~ amox + factor(fl_lev), family = stats::binomial(),
    weights = count, data = numeric_data
  )

  expect_equal(glm_gof(factor_fit)$statistic,
               glm_gof(numeric_fit)$statistic)
})

test_that("pre and post diagnostics agree and pre-checks do not run tests", {
  d <- data.frame(x = 1:6, y = c(1, 3, 4, 2, 5, 7), n = rep(50, 6))
  fit <- glm(cbind(y, n-y) ~ x, d, family = binomial())
  result <- glm_gof(fit, "stukel", asym_check = TRUE)
  expect_equal(unname(result$parameter), 1)
  expect_equal(result$diagnostics, asym_check(result))
  expect_equal(result$diagnostics, asym_check(glm_gof, fit, method = "stukel"))
  repeated <- glm_gof(fit, c("stukel", "stukel"))
  expect_equal(repeated[[1]], repeated[[2]])
  expect_equal(asym_check(repeated),
                 asym_check(glm_gof, fit, method = c("stukel", "stukel")))
  local_mocked_bindings(.glm_gof_stat = function(...) stop("test ran"))
  expect_s3_class(asym_check(glm_gof, fit, method = "stukel"),
                   "ibist_asym_check")
})

test_that("offsets, aliasing, and response encodings are preserved", {
  d <- data.frame(x = rep(0:2, each = 2), y = c(3, 5, 9, 10, 13, 16),
    n = rep(20, 6), off = rep(c(0, 0.5), 3))
  fit <- glm(cbind(y, n-y) ~ x + offset(off), d, family = binomial())
  alias <- glm(I(y/n) ~ x + I(2*x) + offset(off), d, weights = n,
                family = binomial())
  first <- suppressWarnings(glm_gof(fit))
  second <- suppressWarnings(glm_gof(alias))
  expect_equal(first$groups, second$groups)
  expect_equal(unname(first$parameter), 4)
  expect_equal(first$statistic, second$statistic)
})

test_that("unsupported families and singular tests fail clearly", {
  d <- data.frame(x = 0:7, y = c(0, 1, 1, 0, 0, 1, 1, 0))
  fit <- glm(y ~ x, d, family = binomial())
  expect_error(glm_gof(fit, "osius-rojek"), "variance")
  expect_error(glm_gof(fit, "stukel"), "degrees of freedom")
  expect_error(glm_gof(fit, "hosmer-lemeshow"), "degrees of freedom")
  check <- asym_check(glm_gof, fit, method = "osius-rojek")
  expect_true(is.na(check$condition.met))
  expect_false(check$details$computability$ok)
  expect_error(glm_gof(glm(y ~ x, data = d)), "dispersion one")
  expect_error(glm_gof(fit, "unknown"), "method")
  expect_error(glm_gof(fit, n_groups = 4), "Hosmer-Lemeshow")
  fit$converged <- FALSE
  expect_error(glm_gof(fit), "converged")
})

test_that("zero-weight boundary predictions do not affect GOF", {
  d <- data.frame(x = c(0:5, 1000), y = c(2, 4, 6, 7, 9, 12, 0)/20,
                  w = c(rep(20, 6), 0))
  fit <- suppressWarnings(glm(y ~ x, data = d, weights = w,
                               family = binomial()))
  base <- glm(y ~ x, data = d[1:6, ], weights = w, family = binomial())
  expect_equal(suppressWarnings(glm_gof(fit))$statistic,
                 suppressWarnings(glm_gof(base))$statistic)
})

test_that("quantile grouping matches expanded type-7 groups with ties", {
  d <- data.frame(x = 0:5, n = c(9, 25, 6, 18, 12, 30),
                  y = c(1, 5, 2, 9, 9, 25))
  expanded <- data.frame(x = rep(d$x, d$n),
    y = unlist(Map(function(y, n) rep(c(1, 0), c(y, n-y)), d$y, d$n)))
  fit <- glm(y ~ x, expanded, family = binomial())
  p <- fitted(fit)
  group <- cut(p, unique(quantile(p, seq(0, 1, 0.1))),
                include.lowest = TRUE)
  expected <- rowsum(cbind(observed = expanded$y, expected = p, n = 1),
                      group)
  result <- suppressWarnings(glm_gof(fit, "hosmer-lemeshow",
    grouping = "quantile", asym_check = TRUE))
  expect_equal(unname(as.matrix(result$groups)), unname(expected))
  expect_equal(nrow(result$groups), length(unique(group)))
  expect_equal(result$groups$n, as.numeric(table(droplevels(group))))
  variance <- expected[, "expected"] *
    (1-expected[, "expected"]/expected[, "n"])
  statistic <- sum((expected[, "observed"]-expected[, "expected"])^2 /
                     variance)
  expect_equal(unname(result$statistic), statistic)
  expect_equal(result$p.value,
    pchisq(statistic, nrow(expected)-2, lower.tail = FALSE))
  grouped <- glm(cbind(y, n-y) ~ x, d, family = binomial())
  weighted <- suppressWarnings(glm_gof(grouped, "hosmer-lemeshow",
                                        grouping = "quantile"))
  expect_equal(weighted$groups$n, result$groups$n)
  expect_equal(unname(weighted$statistic), statistic, tolerance = 1e-6)
  expect_identical(result$grouping, "quantile")
  expect_identical(result$diagnostics$details$grouping, "quantile")
  expect_equal(asym_check(glm_gof, fit, method = "hosmer-lemeshow",
                         grouping = "quantile"), asym_check(result))
})

test_that("grouping validates and constant quantiles are uncomputable", {
  d <- data.frame(x = 0:5, y = c(2, 3, 4, 6, 7, 8), n = 20)
  fit <- glm(cbind(y, n-y) ~ x, d, family = binomial())
  expect_error(glm_gof(fit, grouping = "unknown"), "grouping")
  expect_error(glm_gof(fit, grouping = NA_character_), "grouping")
  expect_error(asym_check(glm_gof, fit, grouping = "quantile"),
                 "only to Hosmer-Lemeshow")
  flat <- glm(cbind(y, n-y) ~ 1, d, family = binomial())
  check <- asym_check(glm_gof, flat, method = "hosmer-lemeshow",
                      grouping = "quantile")
  expect_equal(check$details$actual.groups, 1L)
  expect_false(check$details$computability$ok)
  expect_error(glm_gof(flat, "hosmer-lemeshow", grouping = "quantile"),
                 "degrees of freedom")
})
