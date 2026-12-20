#' Confidence Intervals for a Difference of Independent Proportions
#'
#' Computes intervals for the first population proportion minus the second.
#'
#' @param x Numeric vector of two success counts, or a 2 x 2 table whose
#'   rows are independent samples and columns are successes and failures.
#' @param n Numeric vector of two positive sample sizes. Omit for a table.
#' @param side Interval form: \code{"two.sided"} (default),
#'   \code{"lower"}, or \code{"upper"}. An omitted (\code{NULL}) value
#'   selects two-sided limits. One-sided bounds use the full error probability.
#' @param alternative Compatibility alias: \code{"two.sided"},
#'   \code{"greater"} (lower bound), or \code{"less"} (upper bound).
#'   Conflicting \code{side} and \code{alternative} values are errors.
#' @param conf_level Confidence level, between 0 and 1.
#' @param method One or more of \code{"newcombe"} (default), \code{"wald"},
#'   \code{"miettinen-nurminen"}, \code{"mee"}, \code{"agresti-caffo"},
#'   \code{"brown-li"}, \code{"chan-zhang"}, or
#'   \code{"unconditional"}.
#' @param correct Logical. Apply continuity correction to Newcombe and Wald
#'   intervals. Other requested methods are unchanged.
#' @param tol Positive numerical tolerance for interval endpoints.
#' @param nuisance_tol Positive absolute probability tolerance for the
#'   Chan--Zhang nuisance maximization. Unresolved probabilities within this
#'   tolerance are treated as acceptance, giving conservative endpoints.
#' @param asym_check Logical. Attach the book's approximation checks under
#'   \code{diagnostics}; default \code{FALSE}. See \code{\link{asym_check}}.
#' @param tsmethod Two-sided ordering for \code{"unconditional"}:
#'   \code{"central"} or \code{"square"}.
#'
#' @details
#' Let \eqn{\hat p_i=x_i/n_i}, \eqn{\hat\Delta=\hat p_1-\hat p_2},
#' and \eqn{z=\Phi^{-1}(1-\alpha/2)} for a two-sided interval or
#' \eqn{z=\Phi^{-1}(1-\alpha)} for a one-sided bound. Here \eqn{\alpha} is
#' one minus \code{conf_level}. All limits are restricted to
#' \eqn{[-1,1]}.
#'
#' The \code{"wald"} interval is
#' \deqn{\hat\Delta\pm z
#' \sqrt{\hat p_1(1-\hat p_1)/n_1+
#' \hat p_2(1-\hat p_2)/n_2}.}
#' When corrected, \eqn{1/(2n_1)+1/(2n_2)} is added to the margin.
#' Newcombe's hybrid interval combines separate Wilson intervals
#' \eqn{[L_i,U_i]}:
#' \deqn{\left[
#' \hat\Delta-\sqrt{(\hat p_1-L_1)^2+(U_2-\hat p_2)^2},
#' \hat\Delta+\sqrt{(U_1-\hat p_1)^2+(\hat p_2-L_2)^2}
#' \right].}
#' The corrected option uses continuity-corrected Wilson limits. This is
#' not inversion of the pooled score test for equal proportions.
#'
#' Agresti--Caffo sets \eqn{n_i^*=n_i+2} and
#' \eqn{\hat p_i^*=(x_i+1)/n_i^*}, then uses
#' \deqn{\hat p_1^*-\hat p_2^*\pm z
#' \sqrt{\hat p_1^*(1-\hat p_1^*)/n_1^*
#' +\hat p_2^*(1-\hat p_2^*)/n_2^*}.}
#' For Miettinen--Nurminen and Mee, each candidate difference \eqn{\Delta}
#' constrains the binomial maximum likelihood estimates to
#' \eqn{\tilde p_1-\tilde p_2=\Delta}. The score statistic is
#' \deqn{Z(\Delta)=\frac{\hat\Delta-\Delta}
#' {\sqrt{v\left\{\tilde p_1(1-\tilde p_1)/n_1+
#' \tilde p_2(1-\tilde p_2)/n_2\right\}}},}
#' where \eqn{v=(n_1+n_2)/(n_1+n_2-1)} for Miettinen--Nurminen and
#' \eqn{v=1} for Mee. The limits solve \eqn{Z(\Delta)=\pm z}.
#'
#' Brown--Li's Jeffreys-based normal approximation uses
#' \eqn{\bar p_i=(x_i+1/2)/(n_i+1)} and the limits
#' \deqn{\bar p_1-\bar p_2 \mathbin{\pm} z
#'   \sqrt{\bar p_1(1-\bar p_1)/n_1+\bar p_2(1-\bar p_2)/n_2}.}
#' Here \eqn{z} is the standard-normal quantile corresponding to the requested
#' confidence level and alternative. The variance denominators are the
#' original sample sizes, not the adjusted sample sizes or posterior-variance
#' denominators. This approximate interval is not obtained from quantiles of
#' the posterior difference. As for Agresti--Caffo, the reported point estimate
#' remains the observed proportion difference, even though the interval uses
#' adjusted proportions internally.
#'
#' Chan--Zhang inverts two inclusive one-sided exact unconditional score
#' tests, each at half the error probability for a two-sided interval (at
#' the full error probability for a one-sided bound). For each hypothesized
#' difference, the tail probability is maximized over all feasible values
#' of the nuisance probability. Multiplying every score by the common
#' Miettinen--Nurminen variance factor does not change the ordering.
#' This is the tail/central construction, not the Agresti--Min inversion of
#' a single two-sided test. There is no mid-p or continuity correction.
#' The unconditional method selects the ordering explicitly: central tails
#' or squared-score ordering. It evaluates the nuisance risk on a 100-point
#' grid; enumeration is limited to one million tables.
#'
#' The exact p-value need not be continuous or monotone in the hypothesized
#' difference. The search encloses the outer accepted limits rather than
#' applying a root finder to a presumed monotone p-value. Interval bounds on
#' the constrained scores enclose all tail orderings within a search interval.
#' Nuisance maximization uses derivative-based bounds on the tail probability,
#' including all local maxima, rather than a fixed grid alone. Unresolved
#' probability differences within \code{nuisance_tol} are retained, and the
#' returned endpoint is rounded outward within the search tolerance
#' \code{tol}. Numerical tolerances can therefore widen the exact interval.
#' These are floating-point calculations, not symbolic probability bounds.
#' Computation enumerates \eqn{(n_1+1)(n_2+1)} tables and is intended for
#' small samples. Even moderate sample sizes can require tens of seconds:
#' the example with 7/84 versus 2/92 took about 35 seconds at default
#' tolerances on the development machine. Runtime depends on the counts,
#' sample sizes, numerical tolerances, and hardware.
#' More than 1,000,000 possible tables is an error; use an
#' approximate method for large samples. The Newcombe default is unchanged.
#'
#' @return An \code{ibist_ci} object with the observed named \code{estimate},
#'   a \code{conf.int} matrix with one row per method, \code{conf_level},
#'   \code{method}, \code{side}, and the two \code{sample.proportions}.
#'   Original counts and settings are retained for \code{asym_check(result)}.
#'   Diagnostics do not change intervals or select a different method.
#' @references
#' Agresti, A., and Caffo, B. (2000). Simple and effective confidence intervals
#' for proportions and differences of proportions result from adding two
#' successes and two failures. \emph{The American Statistician}, 54, 280--288.
#'
#' Brown, L., and Li, X. (2005). Confidence intervals for two sample binomial
#' distribution. \emph{Journal of Statistical Planning and Inference}, 130,
#' 359--375. \doi{10.1016/j.jspi.2003.09.039}
#'
#' Chan, I. S. F., and Zhang, Z. (1999). Test-based exact confidence intervals
#' for the difference of two binomial proportions. \emph{Biometrics}, 55,
#' 1202--1209. \doi{10.1111/j.0006-341X.1999.01202.x}
#'
#' Hawila, N., and Berg, A. (2023). Exact-corrected confidence interval for
#' risk difference in noninferiority binomial trials. \emph{Biometrics}, 79,
#' 1133--1144. \doi{10.1111/biom.13688}
#'
#' Mee, R. W. (1984). Confidence bounds for the difference between two
#' probabilities. \emph{Biometrics}, 40, 1175--1176.
#'
#' Miettinen, O., and Nurminen, M. (1985). Comparative analysis of two rates.
#' \emph{Statistics in Medicine}, 4, 213--226.
#'
#' Newcombe, R. G. (1998). Interval estimation for the difference between
#' independent proportions: comparison of eleven methods.
#' \emph{Statistics in Medicine}, 17, 873--890.
#' @examples
#' prop_2s_ci(c(1366, 383), c(15571, 5366))
#' prop_2s_ci(c(12, 4), c(40, 40), method = c("newcombe", "wald"))
#' prop_2s_ci(c(12, 4), c(40, 30),
#'             method = c("miettinen-nurminen", "mee"))
#' prop_2s_ci(c(9, 3), c(10, 10), method = c("newcombe", "brown-li"))
#' prop_2s_ci(c(9, 3), c(10, 10), method = "chan-zhang")
#' prop_2s_ci(c(12, 4), c(40, 40), side = "lower")
#' tab <- matrix(c(38, 62, 267, 717), nrow = 2, byrow = TRUE)
#' prop_2s_ci(tab)
#' @export
prop_2s_ci <- function(
  x, n = NULL, conf_level = 0.95,
  method = c("newcombe", "wald", "miettinen-nurminen", "mee",
             "agresti-caffo", "brown-li", "chan-zhang",
             "unconditional"),
  correct = FALSE, alternative = NULL,
  tol = 1e-8, nuisance_tol = 1e-10, side = NULL, asym_check = FALSE,
  tsmethod = c("central", "square")
) {
  validate_ci_flag(asym_check, "asym_check")
  counts <- independent_binomial_counts(x, n)
  orientation <- resolve_ci_side(side, alternative)
  alternative <- orientation$alternative
  settings <- validate_binomial_ci_settings(conf_level, alternative, tol)
  methods <- if (missing(method)) method[1L] else {
    match.arg(method, several.ok = TRUE)
  }
  tsmethod <- match.arg(tsmethod)
  if (!is.numeric(nuisance_tol) || length(nuisance_tol) != 1L ||
        !is.finite(nuisance_tol) || nuisance_tol <= 0 || nuisance_tol >= 1) {
    stop("'nuisance_tol' must be a number between 0 and 1.")
  }
  validate_ci_flag(correct, "correct")
  if (correct && !any(methods %in% c("wald", "newcombe"))) {
    stop("'correct' applies only to Wald and Newcombe intervals.")
  }
  p <- counts$x / counts$n
  z <- stats::qnorm(settings$tail, lower.tail = FALSE)
  intervals <- lapply(methods, function(method) {
    if (method == "newcombe") {
      one <- binomial_ci_limits(counts$x[1L], counts$n[1L], "wilson",
                                settings$tail, correct, FALSE, tol)
      two <- binomial_ci_limits(counts$x[2L], counts$n[2L], "wilson",
                                settings$tail, correct, FALSE, tol)
      limits <- p[1L] - p[2L] + c(-1, 1) * sign(z) *
        sqrt((one - p[1L])^2 + (rev(two) - p[2L])^2)
    } else if (method %in% c("miettinen-nurminen", "mee")) {
      variance.factor <- if (method == "miettinen-nurminen") {
        sum(counts$n) / (sum(counts$n) - 1)
      } else 1
      limits <- independent_score_limits(counts$x, counts$n, z, tol,
                                          variance.factor)
    } else if (method == "chan-zhang") {
      limits <- independent_exact_limits(counts$x, counts$n, settings$tail,
                                         settings$alternative, tol,
                                         nuisance_tol)
    } else if (method == "unconditional") {
      limits <- unconditional_score_ci(
        counts$x, counts$n, "difference", conf_level,
        settings$alternative, tsmethod = tsmethod, tol = tol
      )
    } else if (method == "brown-li") {
      adjusted <- (counts$x + 0.5) / (counts$n + 1)
      margin <- z * sqrt(sum(adjusted * (1 - adjusted) / counts$n))
      limits <- adjusted[1L] - adjusted[2L] + c(-1, 1) * margin
    } else {
      size <- counts$n + if (method == "agresti-caffo") 2 else 0
      center <- (counts$x + if (method == "agresti-caffo") 1 else 0) / size
      margin <- z * sqrt(sum(center * (1 - center) / size))
      if (correct && method == "wald") {
        margin <- margin + sum(0.5 / counts$n)
      }
      limits <- center[1L] - center[2L] + c(-1, 1) * margin
    }
    limits <- pmax(-1, pmin(1, limits))
    if (settings$alternative == "greater") limits[2L] <- 1
    if (settings$alternative == "less") limits[1L] <- -1
    limits
  })
  labels <- methods
  labels[methods == "unconditional"] <- paste0(
    "unconditional-", tsmethod
  )
  corrected <- correct & methods %in% c("wald", "newcombe")
  labels[corrected] <- paste0(labels[corrected], "-corrected")
  result <- new_ibist_ci(
    method = labels, estimate = c("proportion difference" = p[1L] - p[2L]),
    intervals = intervals, conf_level = conf_level,
    parameter = "difference of independent proportions",
    data.name = paste0("x = (", paste(counts$x, collapse = ", "),
                       "), n = (", paste(counts$n, collapse = ", "), ")"),
    null.value = c("proportion difference" = 0)
  )
  result$side <- orientation$side
  result$alternative <- settings$alternative
  result$correct <- correct
  result$sample.proportions <- stats::setNames(p, c("prop 1", "prop 2"))
  context <- list(family = "p2", x = counts$x, n = counts$n, method = methods,
    conf_level = conf_level, correct = correct, tol = tol,
    nuisance_tol = nuisance_tol, side = orientation$side, alternative = NULL)
  attr(result, "asym_check.context") <- context
  if (asym_check) result$diagnostics <- .asymcheck_book_ci(context)
  result
}

independent_binomial_counts <- function(x, n = NULL) {
  if (is.matrix(x) || inherits(x, "table")) {
    if (!is.null(n)) stop("Omit 'n' when 'x' is a 2 x 2 table.")
    tab <- as.matrix(x)
    if (!is.numeric(tab) || !identical(dim(tab), c(2L, 2L)) ||
          any(!is.finite(tab)) || any(tab < 0) || any(tab != floor(tab))) {
      stop("'x' must be a 2 x 2 table of non-negative integer counts.")
    }
    storage.mode(tab) <- "double"
    n <- rowSums(tab)
    x <- tab[, 1L]
  }
  if (length(x) != 2L || length(n) != 2L) {
    stop("'x' and 'n' must each contain two counts.")
  }
  validate_binomial_counts(x, n)
}

independent_score_limits <- function(x, n, z, tol, variance.factor) {
  estimate <- x[1L] / n[1L] - x[2L] / n[2L]
  score <- function(delta) {
    if (delta == -1) return(if (estimate == -1) 0 else Inf)
    if (delta == 1) return(if (estimate == 1) 0 else -Inf)
    range <- c(max(0, -delta), min(1, 1 - delta))
    derivative <- function(q) {
      p <- pmax(0, pmin(1, c(q + delta, q)))
      success <- x > 0
      failure <- x < n
      sum(x[success] / p[success]) -
        sum((n - x)[failure] / (1 - p[failure]))
    }
    q <- if (derivative(range[1L]) <= 0) range[1L] else {
      if (derivative(range[2L]) >= 0) range[2L] else {
        stats::uniroot(derivative, range, tol = tol / 100)$root
      }
    }
    p <- c(q + delta, q)
    variance <- sum(p * (1 - p) / n) * variance.factor
    if (variance <= 0) {
      return(if (estimate == delta) 0 else sign(estimate - delta) * Inf)
    }
    (estimate - delta) / sqrt(variance)
  }
  limit <- function(target) {
    if (score(-1) <= target) return(-1)
    if (score(1) >= target) return(1)
    stats::uniroot(function(d) score(d) - target, c(-1, 1), tol = tol)$root
  }
  c(limit(z), limit(-z))
}
