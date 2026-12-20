#' Confidence Intervals for a One-Sample Poisson Rate
#'
#' Computes confidence intervals for a Poisson rate parameter
#' \eqn{\lambda = x / T} using several methods.
#'
#' @param x Non-negative integer. Observed number of events.
#' @param exposure Positive numeric. Exposure time (or total time at risk).
#' @param side Interval form: \code{"two.sided"} (default),
#'   \code{"lower"}, or \code{"upper"}. An omitted (\code{NULL}) value
#'   selects two-sided limits. One-sided bounds use the full error probability.
#' @param alternative Compatibility alias: \code{"two.sided"},
#'   \code{"greater"} (lower bound), or \code{"less"} (upper bound).
#'   Conflicting \code{side} and \code{alternative} values are errors.
#' @param conf_level Confidence level. Default is 0.95.
#' @param method Method or methods for confidence interval. One or more of:
#'   \itemize{
#'     \item \code{"exact"}: Exact (Garwood) interval
#'     \item \code{"daly"}: Gamma-quantile interval with Daly's
#'       zero-count upper limit
#'     \item \code{"score"}: Score interval (inversion of score test)
#'     \item \code{"wilson-hilferty"}: Wilson-Hilferty interval
#'     \item \code{"wald"}: Wald interval (normal approximation)
#'     \item \code{"log"}: Log-transformed interval
#'   }
#' @param correct Logical. Apply continuity correction for
#'   \code{"score"}, \code{"wilson-hilferty"}, and \code{"wald"}
#'   methods. Default is TRUE.
#' @param ... Reserved for future extensions.
#'
#' @details
#' This function provides several confidence intervals for the Poisson
#' rate \eqn{\lambda=x/T}. Let \eqn{\alpha} be one minus \code{conf_level}.
#' The tail probability is \eqn{\alpha/2} for a two-sided interval and
#' \eqn{\alpha} for a one-sided bound. Write
#' \eqn{z=\Phi^{-1}(1-t)}, where \eqn{t} is the tail probability, for the
#' corresponding positive normal critical value.
#'
#' \strong{Exact (Garwood):}
#' Based on inversion of the Poisson test using chi-square quantiles:
#' \deqn{
#'   \left[
#'     \frac{1}{2T} \chi^2_{2x, \alpha/2},
#'     \frac{1}{2T} \chi^2_{2(x+1), 1-\alpha/2}
#'   \right].
#' }
#'
#' \strong{Daly:}
#' For \eqn{x>0}, the limits use the same gamma quantiles as the Garwood
#' interval. For \eqn{x=0}, the upper limit is
#' \eqn{-\log(\alpha)/T}, using the full error probability
#' because the lower limit is zero. At 95% confidence and unit exposure, this
#' gives 2.996 rather than the Garwood upper limit 3.689. This is the
#' zero-count convention described by Daly (1992) and used by
#' \code{epitools::pois.daly()}.
#'
#' \strong{Score:}
#' Inverts the Poisson score statistic. For a tail critical value \eqn{z},
#' let \eqn{x_L=\max(0,x-1/2)} and \eqn{x_U=x+1/2} when corrected, and
#' \eqn{x_L=x_U=x} otherwise. The limits are
#' \deqn{\frac{2x_L+z^2-z\sqrt{z^2+4x_L}}{2T},\qquad
#' \frac{2x_U+z^2+z\sqrt{z^2+4x_U}}{2T}.}
#' A one-sided interval reports only the relevant finite limit.
#'
#' \strong{Wilson-Hilferty:}
#' The Wilson–Hilferty (WH) interval is based on a cube-root transformation
#' of a chi-square approximation, which reduces skewness and yields an
#' approximately normal pivot, leading to the cubic form of the limits.
#' The lower limit is
#' \deqn{
#' \frac{x}{T}
#' \left(1 - \frac{1}{9x} + \frac{z_{\alpha/2}}{3\sqrt{x}}\right)^3
#' }
#' and the upper limit is
#' \deqn{
#' \frac{x + 1}{T}
#' \left(1 - \frac{1}{9(x + 1)} +
#' \frac{z_{1-\alpha/2}}{3\sqrt{x + 1}}\right)^3.
#' }
#'
#' \strong{Wald:}
#' For \eqn{x > 0},
#' \deqn{\hat{\lambda} \pm z \sqrt{\hat{\lambda}/T}.}
#' For \eqn{x = 0}, lower limit 0, upper limit \eqn{-\log(\alpha/2)/T}.
#'
#' \strong{Log:}
#' For \eqn{x>0}, the log-Wald interval is
#' \deqn{\frac{x}{T}\exp\left(\pm\frac{z}{\sqrt{x}}\right).}
#' For \eqn{x=0}, its lower limit is zero and its upper limit is
#' \eqn{-\log(\alpha/2)/T} for a two-sided interval; use the full tail
#' probability in a one-sided interval. The continuity-correction argument
#' does not change this method.
#'
#' When \code{correct = TRUE}, continuity correction is applied on the count
#' scale for methods that support it.
#' 
#' @param asym_check Logical; attach shared approximation diagnostics in
#'   \code{diagnostics}, default \code{FALSE}. See \code{\link{asym_check}}.
#' @return An object of class \code{"ibist_ci"} containing the common estimate
#'   and a confidence-limit matrix with one row per method. The retained
#'   \code{inputs} data frame and \code{correct} permit later post-checks.
#'   Checks follow the book's Chapter 21 observed-count guidance: Wald
#'   \eqn{x\ge50}, log-Wald and uncorrected score \eqn{x\ge10}. WH is
#'   recommended even for small counts; no binary cutoff is assigned to WH
#'   or corrected score. These guidelines are not coverage guarantees.
#'
#' @examples
#' rate_1s_ci(5, 10)
#' rate_1s_ci(5, 10, method = "score")
#' rate_1s_ci(5, 10, method = c("exact", "score", "log"))
#' rate_1s_ci(0, 1, method = c("exact", "daly"))
#'
#' @references
#' Daly, L. (1992). Simple SAS macros for the calculation of exact binomial
#' and Poisson confidence limits. \emph{Computers in Biology and Medicine},
#' 22(5), 351--361. \doi{10.1016/0010-4825(92)90023-G}
#'
#' @importFrom stats qchisq qgamma

#' @export
rate_1s_ci <- function(
  x, exposure = 1.0,
  conf_level = 0.95,
  method = c("exact", "daly", "score", "wilson-hilferty", "wald", "log"),
  correct = TRUE,
  side = NULL, alternative = NULL, ..., asym_check = FALSE
) {
  .asymcheck_flag(asym_check, "asym_check")
  orientation <- resolve_ci_side(side, alternative)
  side <- orientation$side

  if (length(x) != 1 || x < 0 || x != floor(x)) {
    stop("x must be a non-negative integer.")
  }

  if (length(exposure) != 1 || exposure <= 0) {
    stop("exposure must be positive.")
  }

  if (conf_level <= 0 || conf_level >= 1) {
    stop("conf_level must be in (0, 1).")
  }

  methods <- if (missing(method)) method[1L] else {
    match.arg(method, several.ok = TRUE)
  }

  ci_methods <- list(
    exact = ci_exact,
    daly = ci_daly,
    score = ci_score,
    wald  = ci_wald,
    log   = ci_log,
    `wilson-hilferty` = ci_wilson_hilferty
  )

  intervals <- lapply(
    methods,
    function(method) {
      ci_methods[[method]](x, exposure, conf_level, correct,
                           alternative = orientation$alternative, ...)
    }
  )

  result <- new_ibist_ci(
    method = methods,
    estimate = c(rate = x / exposure),
    intervals = intervals,
    conf_level = conf_level,
    side = side,
    parameter = "Poisson rate",
    data.name = paste0("x = ", x, ", exposure = ", exposure)
  )
  result$inputs <- data.frame(x = x, exposure = exposure)
  result$correct <- correct
  if (asym_check) result$diagnostics <- .asymcheck_rate(list(
    x = x, exposure = exposure, method = methods, conf_level = conf_level,
    correct = correct, side = side, alternative = NULL))
  result
}

ci_daly <- function(x, exposure, conf_level, correct = TRUE,
                    alternative = "two.sided", ...) {
  side <- resolve_ci_side(alternative = alternative)$side
  tail <- ci_tail(conf_level, side)
  if (x == 0) {
    alpha <- 1 - conf_level
    upper_tail <- if (side == "two.sided") alpha else tail
    return(ci_bounds(c(0, -log(upper_tail) / exposure), side))
  }
  lower <- stats::qgamma(tail, shape = x) / exposure
  upper <- stats::qgamma(1 - tail, shape = x + 1) / exposure
  ci_bounds(c(lower, upper), side)
}

ci_exact <- function(x, exposure, conf_level, correct = TRUE,
                     alternative = "two.sided", ...) {
  side <- resolve_ci_side(alternative = alternative)$side
  tail <- ci_tail(conf_level, side)
  lower <- if (x == 0) 0 else stats::qchisq(tail, 2 * x) /
    (2 * exposure)
  upper <- qchisq(1 - tail, 2 * (x + 1)) / (2 * exposure)
  ci_bounds(c(lower, upper), side)
}

ci_score <- function(x, exposure, conf_level, correct = TRUE,
                     alternative = "two.sided", ...) {
  alpha <- 1 - conf_level
  z <- qnorm(if (alternative == "two.sided") 1 - alpha / 2 else conf_level)

  if (correct) {
    ## optional: adjust x → x ± 0.5
    x_lower <- max(0, x - 0.5)
    x_upper <- x + 0.5
  } else {
    x_lower <- x_upper <- x
  }

  lower <- (2 * x_lower + z^2 -
            z * sqrt(z^2 + 4 * x_lower)) / (2 * exposure)

  upper <- (2 * x_upper + z^2 +
            z * sqrt(z^2 + 4 * x_upper)) / (2 * exposure)

  switch(alternative,
         two.sided = c(lower, upper),
         greater = c(max(0, lower), Inf),
         less = c(0, upper))
}

ci_wilson_hilferty <- function(x, exposure, conf_level, correct = TRUE,
                               alternative = "two.sided", ...) {
  side <- resolve_ci_side(alternative = alternative)$side
  tail <- ci_tail(conf_level, side)
  zL <- qnorm(tail)
  zU <- qnorm(1 - tail)

  if (correct) {
    lower_x <- upper_x <- x + 0.5
  } else {
    lower_x <- x
    upper_x <- x + 1
  }

  lower <- if (lower_x <= 0) {
    0
  } else {
    lower_x * (1 - 1 / (9 * lower_x) + zL / (3 * sqrt(lower_x)))^3
  }

  upper <- upper_x * (1 - 1 / (9 * upper_x) + zU / (3 * sqrt(upper_x)))^3

  ci_bounds(c(lower, upper) / exposure, side)
}

ci_wald <- function(x, exposure, conf_level, correct = TRUE,
                   alternative = "two.sided", ...) {
  side <- resolve_ci_side(alternative = alternative)$side
  tail <- ci_tail(conf_level, side)
  z <- qnorm(1 - tail)

  if (x == 0 && !correct) {
    return(ci_bounds(c(0, -log(tail) / exposure), side))
  }

  # continuity correction offset
  d <- if (correct) 0.5 else 0

  lower_x <- max(0, x - d)
  upper_x <- x + d

  lower <- max(0, (lower_x - z * sqrt(lower_x)) / exposure)
  upper <- max(0, (upper_x + z * sqrt(upper_x)) / exposure)

  ci_bounds(c(lower, upper), side)
}

ci_log <- function(x, exposure, conf_level, correct = TRUE,
                   alternative = "two.sided", ...) {
  side <- resolve_ci_side(alternative = alternative)$side
  tail <- ci_tail(conf_level, side)
  z <- qnorm(1 - tail)

  if (x == 0) return(ci_bounds(c(0, -log(tail) / exposure), side))

  rate <- x / exposure
  se <- 1 / sqrt(x)

  lower <- rate * exp(-z * se)
  upper <- rate * exp(z * se)

  ci_bounds(c(lower, upper), side)
}
