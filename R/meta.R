#' Inverse-Variance Meta-Analysis
#'
#' Fit a common-effect or random-effects model to independent study estimates
#' and their sampling variances.
#'
#' @param yi Numeric vector of study effect estimates.
#' @param vi Numeric vector of corresponding positive sampling variances.
#' @param model \code{"common"} or \code{"random"}.
#' @param tau_method Estimator of between-study variance for a random-effects
#'   model: \code{"dersimonian-laird"}, \code{"hedges"},
#'   \code{"hunter-schmidt"}, \code{"sidik-jonkman"}, \code{"ml"},
#'   \code{"reml"}, or \code{"paule-mandel"}.
#' @param conf_level Confidence level for the summary-effect interval and
#'   prediction interval.
#'
#' @details
#' The function assumes independent normally distributed study estimates with
#' known sampling variances. For common effect, \eqn{w_i=1/v_i}; for random
#' effects, \eqn{w_i=1/(v_i+\hat\tau^2)}. In either model,
#' \eqn{\hat\mu=\sum_i w_i y_i/\sum_i w_i} and
#' \eqn{SE(\hat\mu)=1/\sqrt{\sum_i w_i}}. The Wald statistic is
#' \eqn{Z=\hat\mu/SE(\hat\mu)}; the interval and two-sided p-value use
#' standard normal quantiles. The prediction interval uses a \eqn{t_{k-2}}
#' critical value and standard error \eqn{\sqrt{SE(\hat\mu)^2+\hat\tau^2}};
#' it is unavailable with fewer than three studies.
#'
#' Cochran's \eqn{Q} is calculated from the common-effect weights. For a
#' common-effect model, \eqn{I^2=100\max(0,(Q-(k-1))/Q)} and
#' \eqn{H^2=Q/(k-1)}. For a random-effects model, let
#' \eqn{v_{typical}=(k-1)/C}; then \eqn{I^2=100\hat\tau^2/(v_{typical}+
#' \hat\tau^2)} and \eqn{H^2=1+\hat\tau^2/v_{typical}}. The random-effects
#' definitions use the selected tau-squared estimator and equal the Q-based
#' definitions for DerSimonian--Laird. These summaries are descriptive and
#' do not determine which model is appropriate.
#'
#' For all variance estimators, a negative estimate is set to zero. Let
#' \eqn{a_i=1/v_i}, \eqn{\hat\mu_0=\sum_i a_i y_i/\sum_i a_i},
#' \eqn{Q=\sum_i a_i(y_i-\hat\mu_0)^2}, and
#' \eqn{C=\sum_i a_i-\sum_i a_i^2/\sum_i a_i}. DerSimonian--Laird uses
#' \eqn{\hat\tau^2=\max(0,(Q-k+1)/C)}. Hedges uses
#' \eqn{\max(0,[\sum_i(y_i-\bar y)^2-\sum_i v_i+\bar v]/(k-1))}.
#' Hunter--Schmidt uses \eqn{\max(0,(Q-k)/\sum_i a_i)}. For Sidik--Jonkman,
#' \eqn{\tau_0^2=\sum_i(y_i-\bar y)^2/k},
#' \eqn{b_i=1/(v_i+\tau_0^2)},
#' \eqn{\hat\mu_{\tau_0}=\sum_i b_i y_i/\sum_i b_i}, and
#' \eqn{\hat\tau^2=\tau_0^2\sum_i b_i(y_i-\hat\mu_{\tau_0})^2/(k-1)}.
#' ML solves \eqn{\sum_iw_i^2(y_i-\hat\mu)^2=\sum_iw_i}; REML solves
#' \eqn{\sum_iw_i^2(y_i-\hat\mu)^2=\sum_iw_i-\sum_iw_i^2/\sum_iw_i},
#' with \eqn{w_i=1/(v_i+\tau^2)}. Paule--Mandel solves
#' \eqn{Q(\tau^2)=k-1}. ML, REML, and Paule--Mandel estimates are zero when
#' their estimating equations do not have a positive solution.
#'
#' @return An \code{"ibist_meta"} list containing the pooled
#'   \code{estimate}, \code{std.error}, \code{conf.int}, \code{statistic},
#'   and \code{p.value}, model and estimator labels, \code{tau2}, study
#'   \code{weights}, and heterogeneity
#'   summaries \code{k}, \code{Q}, \code{Q_p.value}, \code{I2}, and
#'   \code{H2}.
#'   Random-effects results also contain \code{prediction.interval}.
#'   \code{as.data.frame()} returns the study estimates and weights.
#'
#' @references
#' DerSimonian, R., and Laird, N. (1986). Meta-analysis in clinical trials.
#' \emph{Controlled Clinical Trials}, 7, 177--188.
#'
#' Hedges, L. V. (1983). A random effects model for effect sizes.
#' \emph{Psychological Bulletin}, 93, 388--395.
#'
#' Hunter, J. E., and Schmidt, F. L. (1990). \emph{Methods of Meta-Analysis}.
#' Sage.
#'
#' Sidik, K., and Jonkman, J. N. (2005). Simple heterogeneity variance
#' estimation for meta-analysis. \emph{Journal of the Royal Statistical
#' Society: Series C}, 54, 367--384.
#'
#' Hardy, R. J., and Thompson, S. G. (1996). A likelihood approach to
#' meta-analysis with random effects. \emph{Statistics in Medicine}, 15,
#' 619--629.
#'
#' Viechtbauer, W. (2005). Bias and efficiency of meta-analytic variance
#' estimators in the random-effects model. \emph{Journal of Educational and
#' Behavioral Statistics}, 30, 261--293.
#'
#' Paule, R. C., and Mandel, J. (1982). Consensus values and weighting factors.
#' \emph{Journal of Research of the National Bureau of Standards}, 87,
#' 377--385.
#'
#' Higgins, J. P. T., Thompson, S. G., and Spiegelhalter, D. J. (2009). A
#' re-evaluation of random-effects meta-analysis. \emph{Journal of the Royal
#' Statistical Society: Series A}, 172, 137--159.
#'
#' @examples
#' effects <- c(0.18, 0.41, 0.26, 0.52, 0.33)
#' variances <- c(0.04, 0.09, 0.05, 0.12, 0.06)
#' meta(effects, variances, model = "random",
#'               tau_method = "paule-mandel")
#' @export
meta <- function(
  yi, vi, model = c("random", "common"),
  tau_method = c("reml", "dersimonian-laird", "hedges",
                 "hunter-schmidt", "sidik-jonkman", "ml", "paule-mandel"),
  conf_level = 0.95
) {
  model <- match.arg(model)
  tau_method <- match.arg(tau_method)
  if (!is.numeric(yi) || !is.numeric(vi) || length(yi) != length(vi) ||
      length(yi) < 2L || any(!is.finite(yi)) || any(!is.finite(vi)) ||
      any(vi <= 0)) {
    stop("'yi' and 'vi' must be equal-length finite numeric vectors, ",
         "with at least two studies and strictly positive variances.")
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single number between 0 and 1.")
  }
  yi <- as.double(yi)
  vi <- as.double(vi)
  k <- length(yi)
  common_weights <- 1 / vi
  common_estimate <- sum(common_weights * yi) / sum(common_weights)
  common_residuals <- yi - common_estimate
  Q <- sum(common_weights * common_residuals^2)
  df <- k - 1L
  Q_p.value <- stats::pchisq(Q, df = df, lower.tail = FALSE)
  if (model == "common") {
    tau2 <- 0
    weights <- common_weights
    estimate <- common_estimate
    I2 <- if (Q > 0) max(0, (Q - df) / Q) * 100 else 0
    H2 <- Q / df
  } else {
    tau2 <- meta_tau2(yi, vi, tau_method, Q, common_weights)
    weights <- 1 / (vi + tau2)
    estimate <- sum(weights * yi) / sum(weights)
    coefficient <- sum(common_weights) -
      sum(common_weights^2) / sum(common_weights)
    typical_variance <- df / coefficient
    I2 <- 100 * tau2 / (typical_variance + tau2)
    H2 <- 1 + tau2 / typical_variance
  }
  std.error <- sqrt(1 / sum(weights))
  critical <- stats::qnorm((1 + conf_level) / 2)
  conf.int <- c(estimate - critical * std.error,
                estimate + critical * std.error)
  names(conf.int) <- c("lower", "upper")
  statistic <- estimate / std.error
  p.value <- 2 * stats::pnorm(-abs(statistic))
  prediction.interval <- NULL
  if (model == "random" && k >= 3L) {
    critical.t <- stats::qt((1 + conf_level) / 2, df = k - 2L)
    prediction.se <- sqrt(std.error^2 + tau2)
    prediction.interval <- c(estimate - critical.t * prediction.se,
                             estimate + critical.t * prediction.se)
    names(prediction.interval) <- c("lower", "upper")
  }
  out <- list(
    estimate = estimate, std.error = std.error, conf.int = conf.int,
    statistic = statistic, p.value = p.value,
    model = model,
    tau_method = if (model == "random") tau_method else NA_character_,
    tau2 = tau2, weights = weights, Q = Q, df = df,
    k = k, Q_p.value = Q_p.value, I2 = I2, H2 = H2,
    prediction.interval = prediction.interval, yi = yi, vi = vi,
    conf.level = conf_level
  )
  class(out) <- "ibist_meta"
  out
}

meta_tau2 <- function(yi, vi, method, Q, common_weights) {
  k <- length(yi)
  df <- k - 1L
  switch(method,
    "dersimonian-laird" = max(0, (Q - df) /
                                (sum(common_weights) -
                                   sum(common_weights^2) /
                                   sum(common_weights))),
    hedges = max(0, (sum((yi - mean(yi))^2) -
                       sum(vi) + mean(vi)) / df),
    "hunter-schmidt" = max(0, (Q - k) / sum(common_weights)),
    "sidik-jonkman" = {
      tau0 <- sum((yi - mean(yi))^2) / k
      if (tau0 == 0) 0 else {
        initial_weights <- 1 / (vi + tau0)
        initial_mean <- sum(initial_weights * yi) / sum(initial_weights)
        tau0 * sum(initial_weights * (yi - initial_mean)^2) / df
      }
    },
    ml = meta_tau2_root(yi, vi, "ml"),
    reml = meta_tau2_root(yi, vi, "reml"),
    "paule-mandel" = {
      q_at <- function(tau2) {
        weights <- 1 / (vi + tau2)
        mean <- sum(weights * yi) / sum(weights)
        sum(weights * (yi - mean)^2)
      }
      if (q_at(0) <= df) 0 else {
        upper <- max(stats::var(yi), max(vi), .Machine$double.eps)
        while (q_at(upper) > df && upper < .Machine$double.xmax / 4) {
          upper <- upper * 2
        }
        stats::uniroot(function(z) q_at(z) - df,
                       interval = c(0, upper), tol = 1e-10)$root
      }
    }
  )
}

meta_tau2_root <- function(yi, vi, method) {
  score <- function(tau2) {
    weights <- 1 / (vi + tau2)
    mean <- sum(weights * yi) / sum(weights)
    residuals <- yi - mean
    value <- sum(weights^2 * residuals^2) - sum(weights)
    if (method == "reml") value <- value + sum(weights^2) / sum(weights)
    value
  }
  if (score(0) <= 0) return(0)
  upper <- max(stats::var(yi), max(vi), .Machine$double.eps)
  while (score(upper) > 0 && upper < .Machine$double.xmax / 4) {
    upper <- upper * 2
  }
  if (score(upper) > 0) {
    stop("Could not bracket the ", toupper(method), " estimate of tau^2.")
  }
  stats::uniroot(score, interval = c(0, upper), tol = 1e-10)$root
}

#' @export
print.ibist_meta <- function(x, ...) {
  cat("Inverse-variance meta-analysis (", x$model, " effects)\n", sep = "")
  cat("Studies: ", x$k, "\n", sep = "")
  if (x$model == "random") {
    cat("Tau-squared method: ", x$tau_method, "\n", sep = "")
  }
  cat("Estimate: ", format(x$estimate), "\n", sep = "")
  cat("Standard error: ", format(x$std.error), "\n", sep = "")
  cat("Z: ", format(x$statistic), ", p = ",
      format.pval(x$p.value), "\n", sep = "")
  cat("Confidence interval: (", format(x$conf.int[1]), ", ",
      format(x$conf.int[2]), ")\n", sep = "")
  if (x$model == "random") {
    cat("Tau-squared: ", format(x$tau2), "\n", sep = "")
    if (!is.null(x$prediction.interval)) {
      cat("Prediction interval: (", format(x$prediction.interval[1]), ", ",
          format(x$prediction.interval[2]), ")\n", sep = "")
    }
  }
  cat("Q(", x$df, ") = ", format(x$Q), ", p = ",
      format.pval(x$Q_p.value), "; I-squared = ", format(x$I2),
      "%; H-squared = ", format(x$H2), "\n", sep = "")
  invisible(x)
}

#' @export
as.data.frame.ibist_meta <- function(x, row.names = NULL,
                                              optional = FALSE, ...) {
  data.frame(yi = x$yi, vi = x$vi, weight = x$weights,
             row.names = row.names, check.names = FALSE)
}
