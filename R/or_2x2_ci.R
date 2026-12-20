#' Confidence Intervals for a 2 x 2 Odds Ratio
#'
#' Computes confidence intervals for the odds ratio in a 2 x 2 table.
#'
#' @param x A 2 x 2 table of non-negative integer counts.
#' @param side Interval form: \code{"two.sided"} (default),
#'   \code{"lower"}, or \code{"upper"}. An omitted (\code{NULL}) value
#'   selects two-sided limits. One-sided bounds use the full error probability.
#' @param alternative Compatibility alias: \code{"two.sided"},
#'   \code{"greater"} (lower bound), or \code{"less"} (upper bound).
#'   Conflicting \code{side} and \code{alternative} values are errors.
#' @param conf_level Confidence level for the interval.
#' @param method Method or methods for confidence interval. One or more of
#'   \code{"wald"}, \code{"gart"}, \code{"cornfield"}, or
#'   \code{"baptista-pike"}, \code{"unconditional"}, or
#'   \code{"agresti-min"}.
#' @param midp Logical; should the conditional exact method be modified using
#'   mid-p probabilities? The default is \code{FALSE}.
#' @param ... Reserved for future extensions.
#' @param asym_check Logical. Attach the book's approximation checks under
#'   \code{diagnostics}; default \code{FALSE}. See \code{\link{asym_check}}.
#' @param tsmethod Two-sided ordering for \code{"unconditional"}:
#'   \code{"central"} or \code{"square"}.
#' @param inversion Numerical inversion for \code{"agresti-min"}:
#'   \code{"root"} (default) or \code{"grid"}.
#'
#' @details
#' For table entries \eqn{a=n_{11}}, \eqn{b=n_{12}}, \eqn{c=n_{21}}, and
#' \eqn{d=n_{22}}, the estimated odds ratio is \eqn{\hat\theta=ad/(bc)}.
#' Let \eqn{z=\Phi^{-1}(1-\alpha/2)} for a two-sided interval or
#' \eqn{z=\Phi^{-1}(1-\alpha)} for a one-sided bound. Here
#' \eqn{\alpha} is one minus \code{conf_level}.
#'
#' The \code{"wald"} interval is
#' \deqn{\exp\left\{\log(\hat\theta)\pm
#' z\sqrt{1/a+1/b+1/c+1/d}\right\}.}
#' The \code{"gart"} interval adds \eqn{1/2} to each cell before applying
#' this log-Wald formula. The half-count adjustment is the Haldane--Anscombe
#' correction, introduced independently by Haldane (1956) and Anscombe (1956).
#'
#' The conditional methods fix both margins. If \eqn{A} is the upper-left
#' count, with row totals \eqn{r_1,r_2} and first-column total \eqn{c_1},
#' its noncentral hypergeometric probability at odds ratio \eqn{\theta} is
#' \deqn{\Pr_\theta(A=k)=
#' \frac{{r_1\choose k}{r_2\choose c_1-k}\theta^k}
#' {\sum_{u\in\mathcal S}{r_1\choose u}{r_2\choose c_1-u}\theta^u},}
#' where \eqn{\mathcal S} is the feasible support. Cornfield limits invert
#' the one-sided conditional tails. The two-sided Baptista--Pike method
#' inverts a test that orders tables by their null probabilities. For
#' \code{side = "lower"} or \code{"upper"}, either method uses the
#' corresponding Cornfield one-sided tail. With \code{midp = TRUE}, half the
#' observed-table probability is subtracted from the relevant exact tail or
#' p-value. Exact intervals are conservative; mid-p intervals do not
#' guarantee nominal coverage.
#'
#' The unconditional method enumerates product-binomial tables and maximizes
#' the score-tail probability over the nuisance risk. The central ordering
#' uses twice the smaller one-sided tail; the square ordering compares
#' squared scores. The nuisance risk is evaluated on a 100-point grid. The
#' odds-ratio squared-score test is the Agresti--Min test. The
#' \code{"unconditional"} method retains the general parameter-grid
#' inversion for comparison with implementations such as exact2x2.
#' Enumeration is limited to one million possible tables.
#'
#' The \code{"agresti-min"} method uses the two-sided squared-score ordering
#' described by Agresti and Min (2002), with inclusive ties. By default,
#' \code{inversion = "root"} maximizes over a 1,000-point nuisance-risk grid,
#' brackets limits on the log odds-ratio scale, and uses bisection. The
#' alternative \code{inversion = "grid"} uses the general parameter-grid
#' inversion with its 100-point nuisance-risk grid. The root inversion
#' reproduces their Table 1 to the reported precision.
#' Since the exact P-value can be discontinuous, either numerical inversion
#' may miss disconnected parts of the accepted set.
#'
#' @return An object of class \code{"ibist_ci"} containing the common estimate
#'   and a confidence-limit matrix with one row per method.
#'   Original counts and settings are retained for \code{asym_check(result)}.
#'   Wald and Gart check \eqn{n_i\hat\pi_i(1-\hat\pi_i)\ge5} in each
#'   original sample, following the book's Chapter 15; Gart's pseudo-counts
#'   do not enter this check. Conditional exact and mid-p intervals need no
#'   asymptotic check. The guideline does not guarantee coverage and never
#'   changes the interval calculation. Diagnostic sample sizes must be
#'   positive; empty original rows cannot define sample proportions.
#'
#' @references
#' Anscombe, F. J. (1956). On estimating binomial response relations.
#' \emph{Biometrika}, 43(3--4), 461--464.
#' \doi{10.1093/biomet/43.3-4.461}
#'
#' Baptista, J., and Pike, M. C. (1977). Algorithm AS 115: Exact two-sided
#' confidence limits for the odds ratio in a 2 x 2 table.
#' \emph{Journal of the Royal Statistical Society. Series C}, 26(2), 214--220.
#'
#' Fagerland, M. W., Lydersen, S., and Laake, P. (2015). Recommended confidence
#' intervals for two independent binomial proportions.
#' \emph{Statistical Methods in Medical Research}, 24(2), 224--254.
#'
#' Agresti, A., and Min, Y. (2002). Unconditional small-sample confidence
#' intervals for the odds ratio. Biostatistics, 3(3), 379--386.
#' DOI: 10.1093/biostatistics/3.3.379.
#'
#' Gart, J. J. (1966). Alternative analyses of contingency tables.
#' \emph{Journal of the Royal Statistical Society: Series B}, 28(1), 164--179.
#'
#' Haldane, J. B. S. (1956). The estimation and significance of the logarithm
#' of a ratio of frequencies. \emph{Annals of Human Genetics}, 20(4), 309--311.
#' \doi{10.1111/j.1469-1809.1955.tb01285.x}
#'
#' @examples
#' tab <- matrix(c(7, 27, 1, 33), nrow = 2, byrow = TRUE)
#' or_2x2_ci(tab)
#' or_2x2_ci(tab, method = "gart")
#' or_2x2_ci(tab, method = "cornfield")
#' or_2x2_ci(tab, method = "baptista-pike", midp = TRUE)
#' am_tab <- matrix(c(2, 24, 1, 25), 2, byrow = TRUE)
#' or_2x2_ci(am_tab, method = "agresti-min")
#' or_2x2_ci(am_tab, method = "agresti-min", inversion = "grid")
#'
#' @importFrom stats qnorm
#' @export
or_2x2_ci <- function(
  x,
  conf_level = 0.95,
  method = c("wald", "gart", "cornfield", "baptista-pike",
             "unconditional", "agresti-min"),
  midp = FALSE,
  side = NULL, alternative = NULL, ..., asym_check = FALSE,
  tsmethod = c("central", "square"),
  inversion = c("root", "grid")
) {
  if (!is.logical(asym_check) || length(asym_check) != 1L ||
      is.na(asym_check)) {
    stop("'asym_check' must be TRUE or FALSE.")
  }
  orientation <- resolve_ci_side(side, alternative)
  side <- orientation$side
  tab <- validate_2x2_table(x)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
        !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single number between 0 and 1.")
  }

  methods <- if (missing(method)) method[1L] else {
    match.arg(method, several.ok = TRUE)
  }
  tsmethod <- match.arg(tsmethod)
  inversion <- match.arg(inversion)
  if ("agresti-min" %in% methods && side != "two.sided") {
    stop("'agresti-min' provides a two-sided confidence interval.")
  }
  if (!("agresti-min" %in% methods) && inversion != "root") {
    stop("'inversion' applies only to method = 'agresti-min'.")
  }

  if (!is.logical(midp) || length(midp) != 1L || is.na(midp)) {
    stop("'midp' must be TRUE or FALSE.")
  }

  ci_methods <- list(
    wald = or_ci_wald,
    gart = or_ci_gart
  )

  estimate <- odds_ratio_estimate(tab)
  intervals <- lapply(
    methods,
    function(method) {
      if (method %in% names(ci_methods)) {
        return(ci_methods[[method]](tab, conf_level, side = side, ...))
      }
      if (method %in% c("unconditional", "agresti-min")) {
        counts <- c(tab[1L, 1L], tab[2L, 1L])
        sizes <- rowSums(tab)
        if (any(sizes == 0)) {
          stop("Both sample sizes must be positive for this method.")
        }
        if (method == "agresti-min") {
          if (inversion == "root") {
            return(agresti_min_score_ci(
              counts, sizes, conf_level, nuisance_grid = 1000L
            ))
          }
          return(unconditional_score_ci(
            counts, sizes, "odds_ratio", conf_level, "two.sided",
            tsmethod = "square", nuisance_grid = 100L
          ))
        }
        return(unconditional_score_ci(
          counts, sizes, "odds_ratio", conf_level,
          orientation$alternative, tsmethod = tsmethod
        ))
      }
      if (method == "cornfield" || side != "two.sided") {
        return(or_ci_cornfield(tab, conf_level, midp = midp, side = side, ...))
      }
      or_ci_baptista_pike(tab, conf_level, midp = midp, ...)
    }
  )

  method_labels <- paste(
    methods,
    if (midp) "midp" else "exact",
    sep = "-"
  )
  method_labels[methods == "wald"] <- "wald"
  method_labels[methods == "gart"] <- "gart"
  method_labels[methods == "unconditional"] <- paste0(
    "unconditional-", tsmethod
  )
  method_labels[methods == "agresti-min"] <- paste0(
    "agresti-min:", inversion
  )

  result <- new_ibist_ci(
    method = method_labels,
    estimate = c("odds ratio" = estimate),
    intervals = intervals,
    conf_level = conf_level,
    parameter = "odds ratio",
    data.name = deparse(substitute(x)),
    side = side,
    null.value = c("odds ratio" = 1)
  )
  context <- list(family = "or", x = tab, method = methods,
    conf_level = conf_level, midp = midp, side = side, alternative = NULL)
  options <- list(...)
  if ("tol" %in% names(options)) context["tol"] <- options["tol"]
  attr(result, "asym_check.context") <- context
  if (asym_check) result$diagnostics <- .asymcheck_book_ci(context)
  result
}

validate_2x2_table <- function(x) {
  tab <- as.matrix(x)
  if (!is.numeric(tab) || !identical(dim(tab), c(2L, 2L))) {
    stop("'x' must be a 2 x 2 numeric table.")
  }
  if (any(!is.finite(tab)) || any(tab < 0) || any(tab != floor(tab))) {
    stop("'x' must contain non-negative integer counts.")
  }
  storage.mode(tab) <- "integer"
  tab
}

odds_ratio_estimate <- function(tab) {
  storage.mode(tab) <- "double"
  a <- tab[1L, 1L]
  b <- tab[1L, 2L]
  c <- tab[2L, 1L]
  d <- tab[2L, 2L]
  (a * d) / (b * c)
}

or_ci_wald <- function(tab, conf_level, side = "two.sided", ...) {
  if (any(tab == 0)) {
    stop("Wald confidence interval requires all cell counts to be positive.")
  }

  alpha <- 1 - conf_level
  z <- stats::qnorm(ci_tail(conf_level, side), lower.tail = FALSE)
  estimate <- odds_ratio_estimate(tab)
  se <- sqrt(sum(1 / tab))

  ci_bounds(exp(log(estimate) + c(-1, 1) * z * se), side)
}

or_ci_gart <- function(tab, conf_level, side = "two.sided", ...) {
  tab <- tab + 0.5
  alpha <- 1 - conf_level
  z <- stats::qnorm(ci_tail(conf_level, side), lower.tail = FALSE)
  estimate <- odds_ratio_estimate(tab)
  se <- sqrt(sum(1 / tab))

  ci_bounds(exp(log(estimate) + c(-1, 1) * z * se), side)
}

or_ci_cornfield <- function(tab, conf_level, midp, tol = 1e-8,
                            side = "two.sided", ...) {
  alpha <- 2 * ci_tail(conf_level, side)
  estimate <- odds_ratio_estimate(tab)

  lower <- if (side == "upper" || estimate == 0) {
    0
  } else {
    find_cornfield_limit(
      tab, alpha, lower = TRUE, estimate = estimate, midp = midp, tol = tol
    )
  }

  upper <- if (side == "lower" || is.infinite(estimate)) {
    Inf
  } else {
    find_cornfield_limit(
      tab, alpha, lower = FALSE, estimate = estimate, midp = midp, tol = tol
    )
  }

  c(lower, upper)
}

find_cornfield_limit <- function(tab, alpha, lower, estimate, midp, tol) {
  objective <- function(theta) {
    cornfield_tail(tab, theta, lower, midp) - alpha / 2
  }

  if (lower) {
    high <- if (is.finite(estimate)) max(estimate, .Machine$double.eps) else 1
    while (objective(high) < 0 && high < .Machine$double.xmax / 10) {
      high <- high * 10
    }
    low <- high
    while (objective(low) > 0 && low > .Machine$double.xmin * 10) {
      low <- low / 10
    }
    if (objective(low) > 0) {
      return(0)
    }
  } else {
    low <- if (is.finite(estimate)) max(estimate, .Machine$double.eps) else 1
    while (objective(low) < 0 && low > .Machine$double.xmin * 10) {
      low <- low / 10
    }
    high <- low
    while (objective(high) > 0 && high < .Machine$double.xmax / 10) {
      high <- high * 10
    }
    if (objective(high) > 0) {
      return(Inf)
    }
  }

  stats::uniroot(objective, interval = c(low, high), tol = tol)$root
}

cornfield_tail <- function(tab, theta, lower, midp) {
  x_obs <- tab[1L, 1L]
  row1 <- sum(tab[1L, ])
  row2 <- sum(tab[2L, ])
  col1 <- sum(tab[, 1L])
  support <- seq.int(max(0L, col1 - row2), min(row1, col1))
  prob <- noncentral_hypergeom_prob(support, row1, row2, col1, theta)
  prob_obs <- noncentral_hypergeom_prob(x_obs, row1, row2, col1, theta)

  tail <- if (lower) {
    sum(prob[support >= x_obs])
  } else {
    sum(prob[support <= x_obs])
  }
  if (midp) tail - 0.5 * prob_obs else tail
}

or_ci_baptista_pike <- function(tab, conf_level, midp, tol = 1e-8, ...) {
  alpha <- 1 - conf_level
  estimate <- odds_ratio_estimate(tab)

  lower <- if (estimate == 0) {
    0
  } else {
    find_baptista_pike_limit(
      tab, alpha, lower = TRUE, estimate = estimate, midp = midp, tol = tol
    )
  }

  upper <- if (is.infinite(estimate)) {
    Inf
  } else {
    find_baptista_pike_limit(
      tab, alpha, lower = FALSE, estimate = estimate, midp = midp, tol = tol
    )
  }

  c(lower, upper)
}

find_baptista_pike_limit <- function(tab, alpha, lower, estimate, midp, tol) {
  objective <- function(theta) {
    baptista_pike_value(tab, theta, midp = midp) - alpha
  }

  if (lower) {
    high <- if (is.finite(estimate)) max(estimate, .Machine$double.eps) else 1
    while (objective(high) < 0 && high < .Machine$double.xmax / 10) {
      high <- high * 10
    }
    if (objective(high) < 0) {
      return(0)
    }
    low <- high
    while (objective(low) > 0 && low > .Machine$double.xmin * 10) {
      low <- low / 10
    }
    if (objective(low) > 0)
      return(0)
    interval <- c(low, high)
  } else {
    low <- max(estimate, .Machine$double.eps)
    while (objective(low) < 0 && low > .Machine$double.xmin * 10) {
      low <- low / 10
    }
    high <- low
    while (objective(high) > 0 && high < .Machine$double.xmax / 10) {
      high <- high * 10
    }
    if (objective(high) > 0)
      return(Inf)
    interval <- c(low, high)
  }

  stats::uniroot(objective, interval = interval, tol = tol)$root
}

baptista_pike_value <- function(tab, theta, midp) {
  x_obs <- tab[1L, 1L]
  row1 <- sum(tab[1L, ])
  row2 <- sum(tab[2L, ])
  col1 <- sum(tab[, 1L])

  support <- seq.int(max(0L, col1 - row2), min(row1, col1))
  prob <- noncentral_hypergeom_prob(support, row1, row2, col1, theta)
  prob_obs <- noncentral_hypergeom_prob(x_obs, row1, row2, col1, theta)

  tolerance <- max(1e-14 * prob_obs, .Machine$double.eps)
  equal <- abs(prob - prob_obs) <= tolerance
  if (midp) {
    sum(prob[prob < prob_obs & !equal]) + 0.5 * sum(prob[equal])
  } else {
    sum(prob[prob < prob_obs & !equal]) + sum(prob[equal])
  }
}

noncentral_hypergeom_prob <- function(x, row1, row2, col1, theta) {
  support <- seq.int(max(0L, col1 - row2), min(row1, col1))

  log_weights <- lchoose(row1, support) +
    lchoose(row2, col1 - support) +
    support * log(theta)
  log_weights <- log_weights - max(log_weights)
  weights <- exp(log_weights)
  probs <- weights / sum(weights)

  probs[match(x, support)]
}
