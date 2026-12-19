test_that("proportion tests dispatch to base R or match exact references", {
  actual.one <- prop_test(7, 34)
  base.one <- stats::prop.test(7, 34)
  expect_equal(actual.one$statistic, base.one$statistic)
  expect_equal(actual.one$p.value, base.one$p.value)
  expect_equal(actual.one$conf.int, base.one$conf.int)
  expect_equal(actual.one$estimate, base.one$estimate)
  expect_equal(prop_test(7, 34, method = "exact")$p.value,
               stats::binom.test(7, 34)$p.value)

  x <- c(8, 4)
  n <- c(20, 20)
  for (alternative in c("two.sided", "less", "greater")) {
    for (correct in c(FALSE, TRUE)) {
      actual <- prop_test(x, n, alternative = alternative,
                          correct = correct)
      expected <- stats::prop.test(x, n, alternative = alternative,
                                   correct = correct)
      expect_equal(actual$statistic, expected$statistic)
      expect_equal(actual$p.value, expected$p.value)
    }
  }

  ## exact2x2::uncondExact2x2, method = "score", at the null difference 0.
  exact <- prop_test(x, n, method = "exact")
  expect_equal(exact$p.value, 0.230988269186, tolerance = 1e-8)
  expect_equal(prop_test(x, n, method = "exact", tsmethod = "square")$p.value,
               0.230988269186, tolerance = 1e-8)
  expect_error(prop_test(x, n, tsmethod = "square"), "only.*exact")
})

test_that("independent ratio score and exact tests match references", {
  tab <- matrix(c(8, 12, 4, 16), 2, byrow = TRUE)
  base <- stats::prop.test(tab[, 1], rowSums(tab), correct = FALSE)
  for (test in list(rr_2x2_test, or_2x2_test)) {
    score <- test(tab)
    expect_equal(unname(score$statistic)^2,
                 unname(base$statistic), tolerance = 1e-10)
    expect_equal(score$p.value, base$p.value, tolerance = 1e-10)
    exact <- test(tab, method = "exact")
    expect_equal(exact$p.value, 0.230988269186, tolerance = 1e-8)
    expect_equal(test(tab, method = "exact", tsmethod = "square")$p.value,
                 0.230988269186, tolerance = 1e-5)
  }

  ## Published Miettinen--Nurminen score statistic at a non-unit null is
  ## checked directly from the constrained binomial likelihood score.
  rr <- rr_2x2_test(tab, null_value = 1.5)
  expect_true(is.finite(rr$statistic))
  expect_equal(unname(rr$p.value),
               unname(2 * stats::pnorm(-abs(rr$statistic))))
  for (parameter in c("ratio", "odds_ratio")) {
    theta <- 1.5
    x <- tab[, 1L]
    n <- rowSums(tab)
    if (parameter == "ratio") {
      slope <- function(q) {
        p <- c(theta * q, q)
        dp <- c(theta, 1)
        sum(x * dp / p - (n - x) * dp / (1 - p))
      }
      q <- stats::uniroot(slope, c(1e-10, 1 / theta - 1e-10),
                          tol = 1e-12)$root
      p1 <- theta * q
      p2 <- q
      z <- (x[1] / n[1] - theta * x[2] / n[2]) /
        sqrt(p1 * (1 - p1) / n[1] + theta^2 * p2 * (1 - p2) / n[2])
      result <- rr_2x2_test(tab, null_value = theta)
    } else {
      slope <- function(q) {
        p2 <- q
        p1 <- theta * q / (1 - q + theta * q)
        dp1 <- theta / (1 + (theta - 1) * q)^2
        sum(x[1] * dp1 / p1 - (n[1] - x[1]) * dp1 / (1 - p1) +
              x[2] / p2 - (n[2] - x[2]) / (1 - p2))
      }
      q <- stats::uniroot(slope, c(1e-10, 1 - 1e-10),
                          tol = 1e-12)$root
      p2 <- q
      p1 <- theta * q / (1 - q + theta * q)
      v1 <- n[1] * p1 * (1 - p1)
      v2 <- n[2] * p2 * (1 - p2)
      z <- (x[1] - n[1] * p1) / sqrt(v1 * v2 / (v1 + v2))
      result <- or_2x2_test(tab, null_value = theta)
    }
    expect_equal(unname(result$statistic), z, tolerance = 1e-7)
  }
})

test_that("paired tests agree with exact binomial and base McNemar tests", {
  b <- 12; c <- 4; n <- 38
  for (alternative in c("two.sided", "less", "greater")) {
    exact <- prop_paired_test(b, c, n, method = "exact",
                              alternative = alternative)
    expect_equal(exact$p.value,
                 stats::binom.test(b, b + c, p = 0.5,
                                   alternative = alternative)$p.value)
    tab <- matrix(c(20, b, c, 2), 2, byrow = TRUE)
    expect_equal(rr_paired_test(tab, method = "exact",
                                alternative = alternative)$p.value,
                 exact$p.value)
    expect_equal(or_paired_test(tab, method = "exact",
                                alternative = alternative)$p.value,
                 exact$p.value)
  }

  tab <- matrix(c(20, b, c, 2), 2, byrow = TRUE)
  for (correct in c(FALSE, TRUE)) {
    score <- prop_paired_test(b, c, n, method = "score", correct = correct)
    base <- stats::mcnemar.test(tab, correct = correct)
    expect_equal(unname(score$statistic)^2, unname(base$statistic),
                 tolerance = 1e-12)
    expect_equal(score$p.value, base$p.value, tolerance = 1e-12)
    expect_equal(rr_paired_test(tab, method = "score", correct = correct)$p.value,
                 base$p.value, tolerance = 1e-12)
    expect_equal(or_paired_test(tab, method = "score", correct = correct)$p.value,
                 base$p.value, tolerance = 1e-12)
  }
  expect_equal(prop_paired_test(0, 0, 10, method = "exact")$p.value, 1)
})

test_that("new exact independent intervals have valid limits at boundaries", {
  difference <- prop_2s_ci(c(8, 4), c(20, 20), method = "unconditional")
  rr <- rr_2x2_ci(matrix(c(8, 12, 4, 16), 2, byrow = TRUE),
                  method = "unconditional")
  or <- or_2x2_ci(matrix(c(8, 12, 4, 16), 2, byrow = TRUE),
                  method = "unconditional")
  expect_true(difference$conf.int[1, 1] <= difference$estimate &&
              difference$conf.int[1, 2] >= difference$estimate)
  expect_true(rr$conf.int[1, 1] <= rr$estimate &&
              rr$conf.int[1, 2] >= rr$estimate)
  expect_true(or$conf.int[1, 1] <= or$estimate &&
              or$conf.int[1, 2] >= or$estimate)
  expect_true(all(is.finite(prop_2s_ci(c(0, 0), c(2, 2),
                                      method = "unconditional")$conf.int)))
  expect_true(all(is.finite(rr_2x2_ci(matrix(c(0, 2, 1, 1), 2, byrow = TRUE),
                                     method = "unconditional")$conf.int)))
  square <- prop_2s_ci(c(8, 4), c(20, 20), method = "unconditional",
                       tsmethod = "square")
  expect_true(square$conf.int[1, 1] <= square$estimate &&
              square$conf.int[1, 2] >= square$estimate)
  expect_true(is.infinite(rr_2x2_ci(matrix(c(8, 12, 4, 16), 2, byrow = TRUE),
                                   method = "unconditional",
                                   alternative = "greater")$conf.int[1, 2]))
  expect_true(is.infinite(or_2x2_ci(matrix(c(8, 12, 4, 16), 2, byrow = TRUE),
                                   method = "unconditional",
                                   alternative = "greater")$conf.int[1, 2]))
})
