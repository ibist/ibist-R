#' Tests for Trend in Proportions
#'
#' Tests for a trend in event proportions across ordered groups.
#'
#' @param x An R-by-2 count table. Rows are ordered groups; the first column
#'   contains events. Counts and their total must not exceed \code{2^53-1}.
#' @param method The trend test to use. Currently, only
#'   \code{"cochran-armitage"} is supported.
#' @param scores Finite strictly increasing scores, one per original row.
#'   Defaults to row positions, retained when empty rows are removed.
#' @param alternative \code{"two.sided"} (default), \code{"greater"}
#'   (increasing event proportions), or \code{"less"}.
#' @param exact Logical; default \code{FALSE} uses a normal approximation.
#'   \code{TRUE} conditions on both margins using dynamic programming.
#'
#' @details
#' Exact tails include the observed score. The two-sided exact p-value is
#' twice the smaller tail, capped at one. Scores may be unequally spaced.
#' Both outcome columns and at least two rows must have positive totals.
#' The reported signed statistic uses the Cochran--Armitage asymptotic
#' variance, even when its p-value is computed conditionally. No estimate or
#' confidence interval is manufactured. The \code{method} argument allows
#' other trend tests to be added through this interface in the future.
#'
#' @return An \code{htest} with signed \code{statistic}, its square
#'   \code{chisq}, \code{score.statistic}, \code{p.value},
#'   \code{alternative}, \code{method}, and \code{data.name}.
#'
#' @references
#' Cochran, W. G. (1954). Some methods for strengthening the common
#' chi-squared tests. \emph{Biometrics}, 10(4), 417--451.
#' \doi{10.2307/3001616}
#'
#' Armitage, P. (1955). Tests for linear trends in proportions and
#' frequencies. \emph{Biometrics}, 11(3), 375--386.
#' \doi{10.2307/3001775}
#'
#' @seealso \code{\link{assoc_test}}
#' @examples
#' tab <- matrix(c(8, 12, 12, 8, 16, 4), 3, byrow = TRUE)
#' trend_test(tab, method = "cochran-armitage", scores = c(1, 2, 4),
#'            alternative = "greater")
#' trend_test(matrix(c(2, 0, 1, 1, 0, 2), 3, byrow = TRUE), exact = TRUE)
#' @export
trend_test <- function(x, method = "cochran-armitage", scores = NULL,
                       alternative = "two.sided", exact = FALSE) {
  method <- match.arg(method, "cochran-armitage")
  tab <- as.matrix(x)
  if (is.numeric(tab) && all(is.finite(tab)) &&
      (any(tab > 2^53 - 1) || sum(tab) > 2^53 - 1)) {
    stop("Counts and their total must not exceed 2^53 - 1.")
  }
  out <- switch(
    method,
    "cochran-armitage" = ca_trend_test(x, scores, alternative, exact)
  )
  out$data.name <- paste(deparse(substitute(x)), collapse = "\n")
  out
}
