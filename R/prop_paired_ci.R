#' Confidence Intervals for Paired Proportion Difference
#'
#' Computes confidence intervals for the difference of two paired proportions.
#'
#' @param b Number of discordant pairs favorable to group 1.
#' @param c Number of discordant pairs favorable to group 2.
#' @param n Positive total number of matched pairs.
#' @param side Interval form: \code{"two.sided"} (default),
#'   \code{"lower"}, or \code{"upper"}. An omitted (\code{NULL}) value
#'   selects two-sided limits. One-sided bounds use the full error probability.
#' @param alternative Compatibility alias: \code{"two.sided"},
#'   \code{"greater"} (lower bound), or \code{"less"} (upper bound).
#'   Conflicting \code{side} and \code{alternative} values are errors.
#' @param conf_level Confidence level for the interval.
#' @param method Method or methods for confidence interval. One or more of
#'   \code{"score"}, \code{"wald"}, \code{"agresti-min"},
#'   \code{"wang"}, or \code{"melded"}.
#' @param correct Logical. Apply the continuity correction to Wald intervals
#'   by adding \eqn{1 / n} to the margin; default \code{FALSE}. It applies
#'   only when \code{method} includes \code{"wald"}.
#' @param ... Additional arguments for the selected method. For
#'   \code{"score"}, these include \code{tol}; for \code{"wang"}, they
#'   include \code{precision}, \code{grid_one}, and \code{grid_two}.
#'
#' @section Method-specific arguments:
#' For \code{method = "score"}, \code{tol} is the numerical tolerance used
#' when solving for the confidence limits; its default is \code{1e-8}. For
#' \code{method = "wang"}, \code{precision} controls the numerical precision
#' of the confidence limits (default \code{1e-5}), while \code{grid_one} and
#' \code{grid_two} control the sizes of the two nuisance-parameter search
#' grids (defaults \code{30} and \code{20}, respectively). Increasing these
#' values can improve numerical accuracy at the cost of longer computation.
#'
#' @details
#' For a matched-pair table with discordant counts \eqn{b} and \eqn{c}, let
#' \eqn{m=b+c} and \eqn{\widehat{\Delta}=(b-c)/n} estimate
#' \eqn{\Delta=\pi_1-\pi_2}. For a two-sided interval, let
#' \eqn{z=z_{1-\alpha/2}}; for a one-sided bound, let
#' \eqn{z=z_{1-\alpha}}. Here \eqn{\alpha} is one minus
#' \code{conf_level}.
#' Limits are restricted to the parameter space \eqn{[-1,1]}.
#'
#' The \code{"wald"} interval is
#' \deqn{\widehat{\Delta} \mathbin{+/-}
#' z \sqrt{\{m-(b-c)^2/n\}/n^2}.}
#' When \code{correct = TRUE}, its margin is increased by \eqn{1/n}.
#' The \code{"agresti-min"} interval applies this Wald formula after setting
#' \eqn{b^*=b+1/2}, \eqn{c^*=c+1/2}, and \eqn{n^*=n+2}; its center and
#' standard error are
#' \deqn{(b^*-c^*)/n^*, \qquad
#' \sqrt{\{n^*(b^*+c^*)-(b^*-c^*)^2\}/(n^*)^3}.}
#'
#' The \code{"score"} interval inverts Tango's score statistic. For each
#' candidate \eqn{\Delta}, maximize the multinomial likelihood subject to
#' \eqn{\pi_{10}-\pi_{01}=\Delta}, giving constrained estimates
#' \eqn{\widetilde{\pi}_{10}(\Delta)} and
#' \eqn{\widetilde{\pi}_{01}(\Delta)}. The interval contains values
#' satisfying
#' \deqn{\frac{|\widehat{\Delta}-\Delta|}
#' {\sqrt{[\widetilde{\pi}_{10}(\Delta)+
#' \widetilde{\pi}_{01}(\Delta)-\Delta^2]/n}} \le z.}
#' The limits are found numerically.
#'
#' The \code{"wang"} method constructs a Buehler-type exact interval by
#' inductively ordering the paired multinomial sample space. It maximizes the
#' relevant tail probability over nuisance parameters to obtain each
#' one-sided limit; a two-sided interval is the intersection of two
#' one-sided intervals with equal tail allocation. The nuisance-parameter
#' search uses the \code{grid_one} and \code{grid_two} grids, followed by
#' numerical refinement to \code{precision}. See Wang (2012) for the ordering
#' and construction.
#'
#' The \code{"melded"} method of Fay and Lumbard combines binomial
#' confidence distributions for the discordance probability \eqn{T} and the
#' conditional probability \eqn{B} of favoring group 1 among discordant
#' pairs. Their product transformation targets the paired difference:
#' \deqn{\Delta=T(2B-1).}
#' With \eqn{m=b+c}, define independent beta confidence variables
#' \eqn{B_L\sim\mathrm{Beta}(b,c+1)},
#' \eqn{B_U\sim\mathrm{Beta}(b+1,c)},
#' \eqn{T_L\sim\mathrm{Beta}(m,n-m+1)}, and
#' \eqn{T_U\sim\mathrm{Beta}(m+1,n-m)}, with boundary cases interpreted by
#' their limiting point masses. Let \eqn{d(T,B)=T(2B-1)} and
#' \eqn{p_L=\Pr(B_L\le 1/2)}. If \eqn{Q_\alpha(X)} denotes the lower
#' \eqn{\alpha} quantile of \eqn{X}, the one-sided lower limit is
#' \deqn{L_{1-\alpha}=
#' \begin{cases}
#' Q_\alpha\{d(T_L,B_L)\}, & p_L<\alpha,\\
#' 0, & p_L=\alpha,\\
#' Q_\alpha\{d(T_U,B_L)\}, & p_L>\alpha.
#' \end{cases}}
#' The upper limit follows by reflection:
#' \eqn{U_{1-\alpha}(b,c,n)=-L_{1-\alpha}(c,b,n)}. A central
#' \eqn{1-\alpha} interval uses \eqn{[L_{1-\alpha/2},U_{1-\alpha/2}]}.
#' These equations follow Fay and Lumbard (2021, equations 8--10). The bounds
#' are compatible with the exact conditional McNemar test at a null
#' difference of zero. The authors found numerical evidence for nominal
#' coverage and left a general coverage proof open. Numerical integration and
#' root finding calculate the limits.
#'
#' @return An object of class \code{"ibist_ci"} containing the common estimate,
#'   a confidence-limit matrix with one row per method, and the \code{correct}
#'   setting.
#'
#' @examples
#' prop_paired_ci(b = 8, c = 25, n = 180)
#' prop_paired_ci(b = 8, c = 25, n = 180, method = "wald", correct = TRUE)
#' prop_paired_ci(b = 8, c = 25, n = 180, method = "agresti-min")
#' prop_paired_ci(b = 3, c = 0, n = 4, method = "wang",
#'                 precision = 0.0001)
#'
#' prop_paired_ci(b = 12, c = 4, n = 38, method = "melded")
#'
#' @references
#' Fay, M. P., and Lumbard, K. (2021). Confidence intervals for difference in
#' proportions for matched pairs compatible with exact McNemar's or sign
#' tests. \emph{Statistics in Medicine}, 40, 1147--1159.
#' \doi{10.1002/sim.8829}.
#'
#' Tango, T. (1998). Equivalence test and confidence interval for the difference
#' in proportions for the paired-sample design. \emph{Statistics in Medicine},
#' 17, 891--908.
#'
#' Agresti, A., and Min, Y. (2005). Simple improved confidence intervals for
#' comparing matched proportions. \emph{Statistics in Medicine}, 24, 729--740.
#'
#' Wang, W. (2012). An inductive order construction for the difference of two
#' dependent proportions. \emph{Statistics & Probability Letters}, 82,
#' 1623--1628.
#'
#' @importFrom stats optimize qnorm uniroot
#' @export
prop_paired_ci <- function(
  b,
  c,
  n,
  conf_level = 0.95,
  method = c("score", "wald", "agresti-min", "wang", "melded"),
  correct = FALSE,
  side = NULL, alternative = NULL, ...
) {
  side <- resolve_ci_side(side, alternative)$side
  counts <- validate_paired_counts(b, c, n)
  b <- counts[["b"]]
  c <- counts[["c"]]
  n <- counts[["n"]]

  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
        !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single number between 0 and 1.")
  }

  methods <- if (missing(method)) method[1L] else {
    match.arg(method, several.ok = TRUE)
  }
  validate_ci_flag(correct, "correct")
  if (correct && !"wald" %in% methods) {
    stop("'correct' applies only to Wald intervals.")
  }
  estimate <- (b - c) / n
  intervals <- lapply(
    methods,
    function(method) switch(
      method,
      score = paired_ci_score(b, c, n, conf_level, side = side, ...),
      wald = paired_ci_wald(b, c, n, conf_level, correct = correct,
                            side = side),
      "agresti-min" = paired_ci_agresti_min(b, c, n, conf_level, side = side),
      wang = paired_ci_wang(b, c, n, conf_level, side = side, ...),
      melded = paired_ci_melded(b, c, n, conf_level, side)
    )
  )

  labels <- methods
  labels[correct & methods == "wald"] <- "wald-corrected"
  result <- new_ibist_ci(
    method = labels,
    estimate = c("proportion difference" = estimate),
    intervals = intervals,
    conf_level = conf_level,
    parameter = "paired proportion difference",
    side = side,
    data.name = paste0("b = ", b, ", c = ", c, ", n = ", n),
    null.value = c("proportion difference" = 0)
  )
  result$correct <- correct
  result
}

paired_ci_wang <- function(b, c, n, conf_level, precision = 0.00001,
                           grid_one = 30, grid_two = 20,
                           side = "two.sided") {
  result <- wang.paired.ci(
    n10 = b,
    t = n - b - c,
    n01 = c,
    conf_level = conf_level,
    CItype = switch(side, two.sided = "Two.sided",
                    lower = "Lower", upper = "Upper"),
    precision = precision,
    grid_one = grid_one,
    grid_two = grid_two
  )
  result$ExactCI
}

validate_paired_counts <- function(b, c, n) {
  vals <- c(b = b, c = c, n = n)
  if (any(lengths(list(b, c, n)) != 1L) ||
        any(!is.finite(vals)) || any(vals < 0) || any(vals != floor(vals))) {
    stop("'b', 'c', and 'n' must be single non-negative integer counts.")
  }
  if (n == 0) stop("'n' must be positive.")
  if (b + c > n)
    stop("'b + c' must not exceed 'n'.")
  vals <- as.integer(vals)
  names(vals) <- c("b", "c", "n")
  vals
}

paired_ci_wald <- function(b, c, n, conf_level, correct,
                           side = "two.sided") {
  alpha <- 1 - conf_level
  z <- stats::qnorm(ci_tail(conf_level, side), lower.tail = FALSE)
  estimate <- (b - c) / n
  se <- sqrt((b + c) - (b - c)^2 / n) / n
  correction <- if (correct) 1 / n else 0

  ci_bounds(truncate_unit(estimate + c(-1, 1) * (z * se + correction)),
            side, c(-1, 1))
}

paired_ci_agresti_min <- function(b, c, n, conf_level,
                                  side = "two.sided") {
  alpha <- 1 - conf_level
  z <- stats::qnorm(ci_tail(conf_level, side), lower.tail = FALSE)
  b_star <- b + 0.5
  c_star <- c + 0.5
  n_star <- n + 2
  estimate <- (b_star - c_star) / n_star
  se <- sqrt(n_star * (b_star + c_star) - (b_star - c_star)^2) /
    (n_star * sqrt(n_star))

  ci_bounds(truncate_unit(estimate + c(-1, 1) * z * se), side, c(-1, 1))
}

paired_ci_score <- function(b, c, n, conf_level, tol = 1e-8,
                            side = "two.sided", ...) {
  if (side != "two.sided") {
    estimate <- (b - c) / n
    z <- stats::qnorm(conf_level)
    signed <- function(delta) {
      sign(estimate - delta) * paired_score_stat(b, c, n, delta)
    }
    target <- if (side == "lower") z else -z
    objective <- function(delta) signed(delta) - target
    edges <- c(-1 + tol, 1 - tol)
    values <- vapply(edges, objective, numeric(1))
    bound <- if (values[1L] <= 0) -1 else if (values[2L] >= 0) 1 else {
      stats::uniroot(objective, edges, tol = tol)$root
    }
    return(if (side == "lower") c(bound, 1) else c(-1, bound))
  }
  estimate <- (b - c) / n
  alpha <- 1 - conf_level
  z <- stats::qnorm(ci_tail(conf_level, side), lower.tail = FALSE)
  statistic <- function(delta) paired_score_stat(b, c, n, delta)

  lower <- if (estimate <= -1) {
    -1
  } else {
    find_paired_score_limit(
      statistic = statistic,
      target = z,
      interval = c(-1 + tol, estimate),
      boundary = -1,
      tol = tol
    )
  }

  upper <- if (estimate >= 1) {
    1
  } else {
    find_paired_score_limit(
      statistic = statistic,
      target = z,
      interval = c(estimate, 1 - tol),
      boundary = 1,
      tol = tol
    )
  }

  c(lower, upper)
}

paired_score_stat <- function(b, c, n, delta) {
  difference <- abs((b - c) / n - delta)
  if (difference == 0) return(0)
  if (abs(delta) == 1) return(Inf)
  if (b == n || c == n) {
    return(difference / sqrt((1 - delta^2) / n))
  }
  p <- constrained_paired_mle(b, c, n, delta)
  variance <- (p[["p10"]] + p[["p01"]] - delta^2) / n
  if (variance <= 0)
    return(Inf)

  abs((b - c) / n - delta) / sqrt(variance)
}

constrained_paired_mle <- function(b, c, n, delta) {
  a <- n - b - c
  d <- 0
  q <- c(a = a, b = b, c = c, d = d)
  lower_x <- max(0, -delta)
  upper_x <- (1 - delta) / 2

  neg_loglik <- function(x) {
    p10 <- x + delta
    p01 <- x
    concordant <- 1 - p10 - p01
    if (concordant < 0)
      return(Inf)

    if (a == 0) {
      p11 <- 0
      p00 <- concordant
    } else if (d == 0) {
      p11 <- concordant
      p00 <- 0
    } else {
      p11 <- concordant * a / (a + d)
      p00 <- concordant * d / (a + d)
    }

    probs <- c(p11, p10, p01, p00)
    if (any(probs < 0) || any(q > 0 & probs <= 0))
      return(Inf)
    -sum(q[q > 0] * log(probs[q > 0]))
  }

  opt <- stats::optimize(neg_loglik, c(lower_x, upper_x))
  x <- opt$minimum
  p10 <- x + delta
  p01 <- x
  concordant <- 1 - p10 - p01

  c(p10 = p10, p01 = p01, p11 = concordant, p00 = 0)
}

find_paired_score_limit <- function(statistic, target, interval, boundary,
                                    tol) {
  objective <- function(delta) {
    vapply(delta, function(x) statistic(x) - target, numeric(1))
  }
  values <- objective(interval)

  if (any(!is.finite(values)) || prod(values) > 0)
    return(boundary)

  stats::uniroot(objective, interval = interval, tol = tol)$root
}

truncate_unit <- function(x) {
  pmax(-1, pmin(1, x))
}
