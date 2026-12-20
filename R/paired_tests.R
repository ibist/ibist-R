#' Tests for Matched Binary Outcomes
#'
#' Exact or asymptotic tests of equality for paired binary outcomes, reported
#' on the paired risk-difference, risk-ratio, or conditional odds-ratio scale.
#'
#' @param x A 2 x 2 table of matched binary outcomes. Rows represent the first
#'   measurement and columns the second. For \code{or_paired_test()}, the
#'   estimate is the conditional odds ratio among discordant pairs.
#' @param b Number of pairs with outcome 1 at the first measurement and 0 at
#'   the second.
#' @param c Number of pairs with outcome 0 at the first measurement and 1 at
#'   the second.
#' @param n Total number of pairs, including concordant pairs.
#' @param alternative The alternative hypothesis: \code{"two.sided"},
#'   \code{"less"}, or \code{"greater"}. The direction is first measurement
#'   minus second measurement.
#' @param conf_level Confidence level for the compatible confidence interval.
#' @param method \code{"exact"} for the conditional binomial test or
#'   \code{"score"} for the asymptotic McNemar score test.
#' @param correct Apply the continuity correction to the score test.
#'
#' @details
#' All three tests assess equality of the two marginal risks, which is
#' equivalent to equality of the two discordant-pair probabilities. The exact
#' test conditions on the number of discordant pairs and uses a binomial
#' distribution with success probability one half. \code{prop_paired_test()}
#' reports the paired risk difference and a Fay--Lumbard interval;
#' \code{or_paired_test()} reports the conditional odds ratio among discordant
#' pairs and its exact conditional interval. The risk-ratio test reports the
#' marginal risk ratio; no confidence interval is returned for that estimand.
#'
#' @return An object of class \code{"htest"}.
#' @references
#' Fay, M. P., and Lumbard, K. (2021). Confidence intervals for difference in
#' proportions for matched pairs compatible with exact McNemar's or sign
#' tests. \emph{Statistics in Medicine}, 40, 1147--1159.
#' \doi{10.1002/sim.8829}.
#' @name paired_tests
NULL

#' @rdname paired_tests
#' @export
prop_paired_test <- function(
  b, c, n, alternative = c("two.sided", "less", "greater"),
  conf_level = 0.95, method = c("exact", "score"), correct = FALSE
) {
  alternative <- match.arg(alternative)
  method <- match.arg(method)
  validate_ci_flag(correct, "correct")
  if (correct && method != "score") {
    stop("'correct' applies only to the score test.")
  }
  counts <- validate_paired_counts(b, c, n)
  b <- counts[["b"]]
  c <- counts[["c"]]
  n <- counts[["n"]]
  discordant <- b + c
  difference <- (b - c) / n
  p.value <- paired_equality_p(b, c, alternative, method, correct)
  ci <- prop_paired_ci(b, c, n, conf_level = conf_level,
                       method = if (method == "exact") "melded" else "score",
                       alternative = alternative)
  statistic <- if (method == "exact") base::c(successes = b) else {
    correction <- if (correct && discordant > 0) 1 else 0
    z <- sign(b - c) * max(abs(b - c) - correction, 0) /
      sqrt(discordant)
    base::c(z = z)
  }
  paired_test_result(
    statistic, p.value, method, alternative,
    conf.int = ci$conf.int[1L, ], conf.level = conf_level,
    estimate = base::c("proportion difference" = difference),
    null.value = base::c("proportion difference" = 0),
    data.name = paste0("b = ", b, ", c = ", c, ", n = ", n),
    method.name = "paired risk difference"
  )
}

#' @rdname paired_tests
#' @export
rr_paired_test <- function(
  x, alternative = c("two.sided", "less", "greater"),
  method = c("exact", "score"), correct = FALSE
) {
  alternative <- match.arg(alternative)
  method <- match.arg(method)
  validate_ci_flag(correct, "correct")
  if (correct && method != "score") {
    stop("'correct' applies only to the score test.")
  }
  tab <- validate_2x2_table(x)
  b <- tab[1L, 2L]
  c <- tab[2L, 1L]
  p.value <- paired_equality_p(b, c, alternative, method, correct)
  estimate <- sum(tab[1L, ]) / sum(tab[, 1L])
  statistic <- paired_test_statistic(b, c, method, correct)
  paired_test_result(
    statistic, p.value, method, alternative,
    estimate = base::c("risk ratio" = estimate),
    null.value = base::c("risk ratio" = 1),
    data.name = deparse(substitute(x)), method.name = "paired risk ratio"
  )
}

#' @rdname paired_tests
#' @export
or_paired_test <- function(
  x, alternative = c("two.sided", "less", "greater"),
  conf_level = 0.95, method = c("exact", "score"), correct = FALSE
) {
  alternative <- match.arg(alternative)
  method <- match.arg(method)
  validate_ci_flag(correct, "correct")
  if (correct && method != "score") {
    stop("'correct' applies only to the score test.")
  }
  tab <- validate_2x2_table(x)
  b <- tab[1L, 2L]
  c <- tab[2L, 1L]
  p.value <- paired_equality_p(b, c, alternative, method, correct)
  ci <- or_paired_ci(tab, conf_level = conf_level,
                     method = if (method == "exact") {
                       "clopper-pearson"
                     } else {
                       "wilson"
                     }, alternative = alternative)
  estimate <- if (c == 0) if (b == 0) NA_real_ else Inf else b / c
  paired_test_result(
    paired_test_statistic(b, c, method, correct), p.value, method,
    alternative, conf.int = ci$conf.int[1L, ], conf.level = conf_level,
    estimate = base::c("conditional odds ratio" = estimate),
    null.value = base::c("conditional odds ratio" = 1),
    data.name = deparse(substitute(x)),
    method.name = "paired conditional odds ratio"
  )
}

paired_equality_p <- function(b, c, alternative, method, correct) {
  discordant <- b + c
  if (method == "exact") {
    if (discordant == 0) return(1)
    return(stats::binom.test(b, discordant, p = 0.5,
                             alternative = alternative)$p.value)
  }
  if (alternative == "two.sided") {
    if (discordant == 0) return(1)
    tab <- matrix(c(0, b, c, 0), nrow = 2L, byrow = TRUE)
    return(stats::mcnemar.test(tab, correct = correct)$p.value)
  }
  z <- paired_test_statistic(b, c, method, correct)[[1L]]
  switch(alternative,
    two.sided = 2 * stats::pnorm(-abs(z)),
    less = stats::pnorm(z),
    greater = stats::pnorm(z, lower.tail = FALSE)
  )
}

paired_test_statistic <- function(b, c, method, correct) {
  discordant <- b + c
  if (method == "exact") return(base::c(successes = b))
  if (discordant == 0) return(base::c(z = 0))
  tab <- matrix(c(0, b, c, 0), nrow = 2L, byrow = TRUE)
  statistic <- stats::mcnemar.test(tab, correct = correct)$statistic
  base::c(z = sign(b - c) * sqrt(unname(statistic)))
}

paired_test_result <- function(
  statistic, p.value, method, alternative, conf.int = NULL,
  conf.level = NULL, estimate, null.value, data.name, method.name
) {
  result <- list(
    statistic = statistic,
    parameter = if (method == "exact") NULL else c(df = 1),
    p.value = as.numeric(p.value),
    conf.int = if (is.null(conf.int)) NULL else {
      structure(as.numeric(conf.int), names = c("lower", "upper"),
                conf.level = conf.level)
    },
    estimate = estimate,
    null.value = null.value,
    alternative = switch(alternative, less = "less", greater = "greater",
                         two.sided = "two.sided"),
    method = paste(method, "McNemar test for", method.name),
    data.name = data.name
  )
  class(result) <- "htest"
  result
}
