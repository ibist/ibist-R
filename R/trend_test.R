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
#' Let \eqn{n_i} be the total in row \eqn{i}, \eqn{x_i} the count in its
#' first column, \eqn{s_i} its score, \eqn{N=\sum_i n_i}, and
#' \eqn{\bar p=\sum_i x_i/N}. The weighted mean score is
#' \eqn{\bar s=\sum_i n_i s_i/N}. The Cochran--Armitage score and its
#' asymptotic standardization are
#' \deqn{T=\sum_i s_i x_i,\qquad
#' Z=\frac{\sum_i s_i(x_i-n_i\bar p)}
#' {\sqrt{\bar p(1-\bar p)\sum_i n_i(s_i-\bar s)^2}}.}
#' The reported \code{chisq} is \eqn{Z^2}, with one degree of freedom.
#' Positive \eqn{Z} indicates an increasing event proportion over the scores.
#'
#' With \code{exact = TRUE}, inference conditions on all row totals and the
#' total number of events \eqn{M=\sum_i x_i}. Under the null, a feasible
#' vector \eqn{(X_1,\ldots,X_R)} has probability
#' \deqn{\Pr(X_1=x_1,\ldots,X_R=x_R\mid n_1,\ldots,n_R,M)
#' =\frac{\prod_i {n_i\choose x_i}}{{N\choose M}},\qquad
#' \sum_i x_i=M.}
#' The exact statistic is \eqn{\sum_i s_i X_i}; inclusive tails include the
#' observed score. The two-sided exact p-value is twice the smaller tail,
#' capped at one. Dynamic programming accumulates this distribution.
#' Scores may be unequally spaced. The returned signed \eqn{Z} remains the
#' asymptotic statistic even when the p-value is exact. Both outcome columns
#' and at least two rows must have positive totals. No estimate or confidence
#' interval is returned.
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
