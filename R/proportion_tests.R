#' Test One or Two Proportions
#'
#' Tests a single binomial proportion or equality of two independent binomial
#' proportions.
#'
#' @param x Number of successes or, for two samples, a vector of two counts or
#'   a 2 x 2 table. Rows are samples; columns are successes and failures.
#' @param n Sample size or, for two samples, a vector of two sample sizes.
#'   Omit when \code{x} is a 2 x 2 table.
#' @param p Null probability for a one-sample test; defaults to 0.5.
#' @param alternative Alternative hypothesis: \code{"two.sided"},
#'   \code{"less"}, or \code{"greater"}.
#' @param conf_level Confidence level for the accompanying interval.
#' @param method \code{"score"} uses the score approximation;
#'   \code{"exact"} uses an exact binomial test for one sample and an exact
#'   unconditional score test for two independent samples.
#' @param correct Apply the continuity correction to the score test.
#' @param tsmethod Two-sided ordering for exact two-sample tests:
#'   \code{"central"} or \code{"square"}. The one-sample binomial test
#'   always uses its standard two-sided ordering.
#'
#' @details
#' For two samples, \code{method = "exact"} conditions only on the two sample
#' sizes. The central two-sided p-value is twice the smaller of the separately
#' maximized inclusive score tails; ties contribute to both tails. Nuisance
#' probabilities are evaluated on a 100-point grid. The accompanying
#' interval is \code{prop_2s_ci(method = "chan-zhang")}. For one sample, the exact
#' method is the binomial test and its Clopper--Pearson interval. The score
#' method follows \code{stats::prop.test()}.
#'
#' @return An object of class \code{"htest"}.
#' @references
#' Chan, I. S. F., and Zhang, Z. (1999). Test-based exact confidence
#' intervals for the difference of two binomial proportions.
#' \emph{Biometrics}, 55, 1202--1209.
#' \doi{10.1111/j.0006-341x.1999.01202.x}.
#' @examples
#' prop_test(7, 34)
#' prop_test(c(7, 1), c(34, 34), method = "exact")
#' @export
prop_test <- function(
  x, n = NULL, p = NULL,
  alternative = c("two.sided", "less", "greater"),
  conf_level = 0.95, method = c("score", "exact"), correct = TRUE,
  tsmethod = c("central", "square")
) {
  alternative <- match.arg(alternative)
  method <- match.arg(method)
  tsmethod <- match.arg(tsmethod)
  validate_ci_flag(correct, "correct")
  if (length(x) == 1L) {
    if (tsmethod != "central") {
      stop("'tsmethod' applies only to exact two-sample tests.")
    }
    if (is.null(n)) stop("'n' is required for a one-sample test.")
    counts <- validate_binomial_counts(x, n)
    if (is.null(p)) p <- 0.5
    invalid_p <- !is.numeric(p) || length(p) != 1L ||
      !is.finite(p) || if (method == "score") {
        p <= 0 || p >= 1
      } else {
        p < 0 || p > 1
      }
    if (invalid_p) {
      stop("'p' is invalid for the selected method.")
    }
    if (method == "exact") {
      result <- stats::binom.test(
        counts$x, counts$n, p = p, alternative = alternative,
        conf.level = conf_level
      )
      result$method <- "Exact binomial test"
      return(result)
    }
    return(stats::prop.test(
      counts$x, counts$n, p = p, alternative = alternative,
      conf.level = conf_level, correct = correct
    ))
  }

  counts <- independent_binomial_counts(x, n)
  if (method != "exact" && tsmethod != "central") {
    stop("'tsmethod' applies only to exact two-sample tests.")
  }
  if (!is.null(p)) stop("'p' is only used for a one-sample test.")
  if (method == "score") {
    return(stats::prop.test(
      counts$x, counts$n, alternative = alternative,
      conf.level = conf_level, correct = correct
    ))
  }
  difference <- counts$x[1L] / counts$n[1L] -
    counts$x[2L] / counts$n[2L]
  statistic <- unconditional_score_stat(
    counts$x[1L], counts$x[2L], counts$n, "difference", 0
  )
  p.value <- exact_unconditional_score(
    counts$x, counts$n, "difference", 0, alternative,
    tsmethod = tsmethod, tol = 1e-8
  )
  interval <- prop_2s_ci(
    counts$x, counts$n, conf_level = conf_level,
    method = if (tsmethod == "central") "chan-zhang" else "unconditional",
    alternative = alternative, tsmethod = tsmethod
  )
  result <- list(
    statistic = c(z = statistic), parameter = NULL,
    p.value = p.value,
    conf.int = structure(as.numeric(interval$conf.int[1L, ]),
                         names = c("lower", "upper"),
                         conf.level = conf_level),
    estimate = c("prop 1" = counts$x[1L] / counts$n[1L],
                 "prop 2" = counts$x[2L] / counts$n[2L]),
    null.value = c("prop 1 - prop 2" = 0),
    alternative = switch(alternative,
      two.sided = "two.sided", less = "less", greater = "greater"),
    method = "Exact unconditional score test for two proportions",
    data.name = deparse(substitute(x))
  )
  class(result) <- "htest"
  result
}

#' Exact and Score Tests for Independent Risk Ratios and Odds Ratios
#'
#' Tests a specified risk ratio or odds ratio for two independent binomial
#' samples.
#'
#' @param x A 2 x 2 table with samples in rows and events in the first column.
#' @param null_value Positive finite ratio under the null; default 1.
#' @param alternative Alternative hypothesis: \code{"two.sided"},
#'   \code{"less"}, or \code{"greater"}.
#' @param method \code{"score"} uses the asymptotic constrained score test;
#'   \code{"exact"} enumerates all tables and maximizes the score-tail
#'   probability over the nuisance risk under the null. The nuisance risk is
#'   evaluated on a 100-point grid. Central tails exclude outcomes tied with
#'   the observed statistic; square ordering sums outcomes with a strictly
#'   larger squared statistic. Enumeration is
#'   limited to one million possible tables. These tests do not return a
#'   confidence interval.
#' @param tsmethod Two-sided ordering for \code{method = "exact"}:
#'   \code{"central"} or \code{"square"}.
#'
#' @details
#' For the risk ratio, the score statistic is based on
#' \eqn{\hat p_1-\theta_0\hat p_2}, where the constrained estimates satisfy
#' \eqn{\tilde p_1=\theta_0\tilde p_2}. For the odds ratio, the score uses the
#' efficient score for the log odds ratio under the constrained binomial
#' likelihood. Exact central two-sided p-values use twice the smaller of the
#' separately maximized inclusive one-sided tails, capped at one. Tables with
#' no information about the ratio parameter are excluded from those tails.
#' @return An object of class \code{"htest"}.
#' @references
#' Miettinen, O., and Nurminen, M. (1985). Comparative analysis of two rates.
#' \emph{Statistics in Medicine}, 4, 213--226.
#' \doi{10.1002/sim.4780040211}.
#'
#' Agresti, A., and Min, Y. (2002). Unconditional small-sample confidence
#' intervals for the odds ratio. \emph{Biostatistics}, 3(3), 379--386.
#' \doi{10.1093/biostatistics/3.3.379}.
#' @name independent_ratio_tests
NULL

#' @rdname independent_ratio_tests
#' @export
rr_2x2_test <- function(
  x, null_value = 1,
  alternative = c("two.sided", "less", "greater"),
  method = c("score", "exact"), tsmethod = c("central", "square")
) {
  alternative <- match.arg(alternative)
  method <- match.arg(method)
  tsmethod <- match.arg(tsmethod)
  ratio_or_test(x, null_value, alternative, method, "ratio", tsmethod)
}

#' @rdname independent_ratio_tests
#' @export
or_2x2_test <- function(
  x, null_value = 1,
  alternative = c("two.sided", "less", "greater"),
  method = c("score", "exact"), tsmethod = c("central", "square")
) {
  alternative <- match.arg(alternative)
  method <- match.arg(method)
  tsmethod <- match.arg(tsmethod)
  ratio_or_test(x, null_value, alternative, method, "odds_ratio", tsmethod)
}

ratio_or_test <- function(x, null_value, alternative, method, parameter,
                          tsmethod) {
  alternative <- match.arg(alternative,
                           c("two.sided", "less", "greater"))
  method <- match.arg(method, c("score", "exact"))
  if (method != "exact" && tsmethod != "central") {
    stop("'tsmethod' applies only to exact tests.")
  }
  tab <- validate_2x2_table(x)
  n <- rowSums(tab)
  if (any(n == 0)) stop("Both sample sizes must be positive.")
  if (!is.numeric(null_value) || length(null_value) != 1L ||
      !is.finite(null_value) || null_value <= 0) {
    stop("'null_value' must be a single positive finite number.")
  }
  successes <- as.numeric(tab[, 1L])
  if (parameter == "ratio") {
    estimate <- (successes[1L] / n[1L]) / (successes[2L] / n[2L])
    estimate_name <- "risk ratio"
  } else {
    estimate <- odds_ratio_estimate(tab)
    estimate_name <- "odds ratio"
  }
  statistic <- unconditional_score_stat(
    successes[1L], successes[2L], n, parameter, null_value
  )
  if (method == "exact") {
    p.value <- exact_unconditional_score(
      successes, n, parameter, null_value, alternative,
      tsmethod = tsmethod
    )
  } else {
    p.value <- switch(alternative,
      two.sided = 2 * stats::pnorm(-abs(statistic)),
      less = stats::pnorm(statistic),
      greater = stats::pnorm(statistic, lower.tail = FALSE)
    )
  }
  result <- list(
    statistic = c(z = statistic), parameter = if (method == "exact") {
      NULL
    } else {
      c(df = 1)
    },
    p.value = p.value,
    estimate = stats::setNames(estimate, estimate_name),
    null.value = stats::setNames(null_value, estimate_name),
    alternative = alternative,
    method = paste(
      if (method == "exact") "Exact unconditional score test" else
        "Score test", "for", estimate_name
    ),
    data.name = deparse(substitute(x))
  )
  class(result) <- "htest"
  result
}
