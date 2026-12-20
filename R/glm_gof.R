#' Goodness-of-Fit Tests for Generalized Linear Models
#'
#' Tests binomial and Poisson GLMs using methods appropriate to their family
#' and link. The fitted model is the first argument; it is never refitted.
#'
#' @param fit A converged, unpenalized \code{glm} object. Supported families
#'   are binomial and Poisson with fixed dispersion one. Prior weights must
#'   represent integer trial counts or integer frequencies, not survey weights.
#'   Retain y=TRUE and either model=TRUE or x=TRUE when fitting.
#' @param method One or more of \code{"pearson"} (default),
#'   \code{"deviance"}, \code{"hosmer-lemeshow"}, \code{"osius-rojek"}, or
#'   \code{"stukel"}. The last three require a binomial logit model.
#'   Order and repetitions are retained; p-values are unadjusted.
#' @param n_groups Requested number of Hosmer-Lemeshow risk groups,
#'   integer >= 3.
#'   Tied fitted probabilities are kept together; actual groups can be fewer.
#'   SAS grouping identifies ties at 14 significant digits for stability.
#' @param grouping Hosmer-Lemeshow grouping rule, \code{"target"} (default)
#'   or \code{"quantile"}. Quantile grouping uses type-7 sample quantiles
#'   (Hyndman and Fan, 1996). Both rules retain ties.
#' @param pool Logical; pool adjacent covariate-pattern groups for Pearson and
#'   deviance tests until the count thresholds are met. Default \code{FALSE}.
#'   With multiple methods, pooling applies only to Pearson and deviance.
#' @param min_n Minimum total count for each pooled group. Default 5.
#' @param min_expected Minimum expected event count for each pooled group.
#'   Default 5. Pooling proceeds in fitted-mean order and merges any remainder
#'   into the preceding group.
#' @param asym_check Logical; attach approximation diagnostics under
#'   \code{diagnostics}. Default \code{FALSE}. Standalone checks are also
#'   available through \code{asym_check(glm_gof, fit = fit, ...)} and
#'   \code{asym_check(result)} without computing a test in the pre-check.
#'
#' @details
#' Pearson and deviance aggregate identical model-matrix rows AND offsets.
#' Binomial responses may be numeric binary outcomes, two-level factors,
#' weighted proportions, or success/failure matrices. For a factor response,
#' \code{stats::glm()} treats the first level as failure and the second as
#' success.
#' Groups have observed events \eqn{O}, expected events \eqn{E}, trial totals
#' \eqn{n} (or Poisson frequency totals), and model rank \eqn{r}; df is
#' \eqn{J-r}. Optional pooling merges adjacent covariate-pattern groups in
#' fitted-mean order for
#' Pearson and deviance tests. It does not apply to the other methods. Small
#' expected counts can invalidate the chi-square
#' reference. Poisson aggregation assesses grouped means, not all aspects of
#' individual-count dispersion. Offsets and exposure offsets are retained.
#' When pooling is used, returned groups and degrees of freedom reflect the
#' pooled groups.
#'
#' For grouped binomial data, the Pearson statistic is
#' \deqn{X_P^2=\sum_g
#' \frac{(O_g-E_g)^2}{E_g(1-E_g/n_g)},}
#' and the deviance is
#' \deqn{D=2\sum_g\left[
#' O_g\log\left(\frac{O_g}{E_g}\right)
#' +(n_g-O_g)\log\left(\frac{n_g-O_g}{n_g-E_g}\right)\right].}
#' Terms with zero observed count contribute zero. For Poisson data, the
#' Pearson denominator is \eqn{E_g}, and
#' \deqn{D=2\sum_g\left[
#' O_g\log\left(\frac{O_g}{E_g}\right)-(O_g-E_g)\right].}
#' The Pearson or deviance statistic uses the upper tail of
#' \eqn{\chi^2_{J-r}}.
#'
#' Hosmer-Lemeshow defaults to SAS's target-frequency grouping rule.
#' With \code{grouping = "quantile"}, unique type-7 sample quantiles define
#' right-closed risk groups, including the lowest fitted probability.
#' A quantile inside a tied mass places the whole mass in the group ending
#' at that fitted probability. Group sizes can therefore differ substantially.
#' Integer trial/frequency weights count as repeated subjects when finding
#' quantiles. Empty groups are dropped. Both rules retain probability ties
#' and use actual group count minus two df. An intercept must be in the model.
#' If \eqn{O_h}, \eqn{E_h}, and \eqn{n_h} are the events, expected events,
#' and trials in risk group \eqn{h}, its statistic is
#' \deqn{C_{HL}=\sum_h
#' \frac{(O_h-E_h)^2}{E_h(1-E_h/n_h)},}
#' compared with \eqn{\chi^2_{H-2}}.
#'
#' Osius-Rojek follows the SAS normal standardization: center the profile
#' Pearson statistic at \eqn{J}, not \eqn{J-r}. For profile trial totals
#' \eqn{n_i} and probabilities \eqn{p_i}, its variance is
#' \eqn{2\sum_i(1-1/n_i)} plus the squared norm of the residuals from
#' projecting \eqn{(1-2p_i)/\sqrt{n_i p_i(1-p_i)}} onto the weighted model
#' space. The reported statistic is the squared standardized statistic, with
#' one df. This gives
#' a two-sided normal-test p-value. Hosmer et al. (1997), pp. 978-979, also
#' describes conditional-moment corrections and scaled chi-square calibration
#' for small samples; those refinements are not implemented here.
#'
#' Stukel uses a score test of \eqn{\eta^2 I(\eta\ge0)} and
#' \eqn{\eta^2 I(\eta<0)}, where \eqn{\eta} includes offsets. Weighted
#' projection removes nuisance model terms. Degrees of freedom equal the
#' estimable increment, which can be one instead of two.
#' No augmented model is fitted. Singular or zero-variance tests are errors.
#' Stable projections use column-scaled SVD with relative tolerance
#' \eqn{10^{-10}}. Projection noise below
#' \eqn{10^{-10}\max(c_j,1)} is discarded, where \eqn{c_j} is the original
#' norm of a column.
#' Standardizing variances \eqn{\le10^{-12}} are treated as numerically
#' degenerate.
#'
#' All five methods are asymptotic. Binomial Pearson/deviance checks apply
#' Chapter 11's \eqn{n_g\hat\pi_g(1-\hat\pi_g)\ge5} guideline within each
#' covariate-pattern group to operationalize Chapter 16's requirement for
#' large groups. Hosmer-Lemeshow applies it within risk groups and also checks
#' actual group count \eqn{H\ge6}, after retaining ties. This application of
#' Chapter 11 is explicit; Chapter 16 does not prescribe that numeric cutoff.
#' Pattern sizes and \eqn{G/n} are reported without inventing a cutoff for
#' Chapter 16's requirement that \eqn{G} be much smaller than \eqn{n}.
#'
#' Poisson Pearson/deviance checks use all fitted expected counts >= 5 as a
#' conservative Chapter 23 screen. The number below 2 and fraction below 5
#' are reported, without inventing a percentage cutoff for ``many'' counts.
#' These guidelines do not certify finite-sample accuracy. Pooling is applied
#' only when requested with \code{pool = TRUE}.
#'
#' Osius-Rojek and Stukel adequacy is unassessed (\code{condition.met = NA}):
#' no finite-sample adequacy cutoff is established by the reviewed sources.
#' Osius-Rojek's increasing-group theory permits groups of size one and
#' requires regular information, probability bounds, variance growth, and
#' group-size conditions (pp. 1147-1151). These asymptotic conditions cannot
#' be verified by a minimum expected count or positive fitted variance.
#' Hosmer et al.'s Stukel simulations do not establish a sample-size cutoff.
#' Both methods remain applicable asymptotic procedures. Positive df, usable
#' standardizing variance, and
#' estimable added terms are recorded separately under
#' \code{details$computability}; they do not establish approximation adequacy.
#' Pre-checks retain this information even for uncomputable tests; inference
#' rejects those tests as before. Passing a count guideline does not bypass
#' the separate computability requirements.
#'
#' For multiple methods, the combined criterion is FALSE if any assessed
#' method fails, NA if none fails but any method is unassessed, and TRUE only
#' if all methods pass their criteria. Per-method results remain available.
#' Quasi, estimated-dispersion, constrained, and penalized fits are outside
#' The former logistic goodness-of-fit interface is included here.
#'
#' @return One method returns an htest with statistic, parameter (df), p.value,
#'   test.method, family, link, and groups. Multiple methods return an ordered
#'   \code{ibist_glm_gof_tests} list of these objects, with a combined summary.
#'   Hosmer-Lemeshow results also retain \code{grouping} and print its rule;
#'   Pearson/deviance results record whether pooling was used.
#'   Inputs needed for diagnostic post-checks are retained independently of
#'   the asym_check option. No model fit is stored in the result.
#' @references SAS Institute. SAS/STAT User's Guide, LOGISTIC Procedure,
#'   Goodness-of-Fit Tests (pp. 6050-6053, chapter 79).
#'   \url{https://support.sas.com/documentation/}.
#'   Hosmer and Lemeshow (1980), Communications in Statistics A9, 1043-1069.
#'   Osius and Rojek (1992), Normal Goodness-of-Fit Tests for Multinomial
#'   Models with Large Degrees of Freedom. JASA 87, 1145-1152.
#'   \doi{10.1080/01621459.1992.10476271}.
#'   Hosmer, Hosmer, le Cessie, and Lemeshow (1997), A comparison of
#'   goodness-of-fit tests for the logistic regression model.
#'   Statistics in Medicine 16, 965-980.
#'   Hyndman, R. J., and Fan, Y. (1996). Sample quantiles in statistical
#'   packages. The American Statistician 50(4), 361-365.
#'   \doi{10.1080/00031305.1996.10473566}.
#'   Stukel (1988), JASA 83, 426-431.
#'
#'   Companion textbook, Chapter 11 (binomial approximation guideline),
#'   Chapter 16, Calibration (grouped logistic and Hosmer-Lemeshow tests),
#'   and Chapter 23, Goodness of Fit (Poisson expected-count guidance).
#' @seealso \code{\link{asym_check}}
#' @examples
#' d <- data.frame(age = seq(25, 75, 10), y = c(0, 0, 0, 7, 6, 17),
#'                 n = c(14, 20, 19, 18, 12, 17))
#' fit <- glm(cbind(y, n-y) ~ age, data = d, family = binomial())
#' glm_gof(fit, method = c("pearson", "deviance"), asym_check = TRUE)
#' @export
glm_gof <- function(fit, method = "pearson", n_groups = 10,
                    grouping = "target", pool = FALSE,
                    min_n = 5, min_expected = 5, asym_check = FALSE) {
  .asymcheck_flag(asym_check, "asym_check")
  data <- .glm_gof_data(fit)
  method <- .glm_gof_methods(method, n_groups, data, grouping, pool,
                              min_n, min_expected)
  results <- lapply(method, function(name) {
    parts <- .glm_gof_parts(
      data, name, n_groups, grouping = grouping,
      pool = pool && name %in% c("pearson", "deviance"),
      min_n = min_n, min_expected = min_expected)
    check <- .glm_gof_check(data, name, parts)
    if (identical(check$condition.met, FALSE)) {
      warning(name, ": approximation criterion not met; inspect diagnostics",
              call. = FALSE)
    }
    statistic <- .glm_gof_stat(data, name, parts)
    out <- structure(list(statistic = c(`X-squared` = statistic),
      parameter = c(df = parts$df),
      p.value = stats::pchisq(statistic, parts$df, lower.tail = FALSE),
      method = paste("GLM", name, "goodness-of-fit test"),
      test.method = name, family = data$family, link = data$link,
      data.name = paste(deparse(stats::formula(fit)), collapse = " "),
      groups = parts$groups), class = "htest")
    if (name == "hosmer-lemeshow") {
      out$grouping <- grouping
      out$method <- paste(out$method, paste0("(", grouping, " grouping)"))
    }
    attr(out, "gof.diagnostics") <- check
    if (asym_check) out$diagnostics <- check
    out
  })
  if (length(results) == 1L) return(results[[1L]])
  structure(stats::setNames(results, method),
            class = c("ibist_glm_gof_tests", "list"))
}

.glm_gof_basis <- function(x) {
  if (!ncol(x)) return(matrix(0, nrow(x), 0))
  scale <- sqrt(colSums(x^2))
  x <- x[, scale > 0, drop = FALSE]
  if (!ncol(x)) return(matrix(0, nrow(x), 0))
  x <- sweep(x, 2L, scale[scale > 0], "/")
  s <- svd(x, nv = 0L)
  s$u[, s$d > 1e-10 * max(s$d), drop = FALSE]
}

.glm_gof_data <- function(fit) {
  if (!inherits(fit, "glm") || !isTRUE(fit$converged)) {
    stop("fit must be a converged glm object")
  }
  family <- fit$family$family
  if (!family %in% c("binomial", "poisson")) {
    stop("only binomial and Poisson GLMs with dispersion one are supported")
  }
  mu <- fit$fitted.values
  design <- fit[["x", exact = TRUE]]
  if (is.null(design) && is.null(fit[["model", exact = TRUE]])) {
    stop("fit must retain the model frame or design matrix")
  }
  x <- if (!is.null(design)) design else stats::model.matrix(fit)
  n <- fit$prior.weights
  y <- fit$y
  if (is.null(y)) stop("fit must retain the response (y = TRUE)")
  offset <- fit$offset
  if (is.null(offset)) offset <- rep(0, length(y))
  active.mu <- mu[n > 0]
  if (any(!is.finite(c(x, y, n, active.mu, offset))) || any(n < 0) ||
      any(active.mu <= 0) ||
      (family == "binomial" && any(active.mu >= 1))) {
    stop("invalid retained inputs or boundary fitted means")
  }
  observed <- y * n
  counts <- if (family == "binomial") c(n, observed, n-observed) else
    c(y, n)
  if (any(counts < 0) || any(abs(counts - round(counts)) > 1e-7) ||
      sum(n) > 2^53 - 1 || sum(observed) > 2^53 - 1) {
    stop("weights must encode integer counts/frequencies, not analytic weights")
  }
  keep <- n > 0
  x <- x[keep, , drop = FALSE]
  offset <- offset[keep]
  n <- n[keep]
  observed <- observed[keep]
  expected <- n * mu[keep]
  if (!length(n)) stop("no positive-weight observations")
  key <- apply(cbind(x, offset), 1L, function(z)
    paste(formatC(z, digits = 17, format = "g"), collapse = ":"))
  id <- match(key, unique(key))
  aggregate <- function(z) as.vector(rowsum(z, id, reorder = FALSE))
  first <- !duplicated(key)
  out <- list(family = family, link = fit$family$link,
    x = x[first, , drop = FALSE], observed = aggregate(observed),
    expected = aggregate(expected), n = aggregate(n))
  out$mu <- out$expected / out$n
  out$variance <- if (family == "binomial")
    out$n * out$mu * (1-out$mu) else out$expected
  out$q <- .glm_gof_basis(sqrt(out$variance) * out$x)
  out$rank <- ncol(out$q)
  if (out$rank != fit$rank) {
    stop("numerical model rank differs from fitted rank")
  }
  out
}

.glm_gof_methods <- function(method, n_groups, data, grouping, pool,
                             min_n, min_expected) {
  allowed <- c("pearson", "deviance", "hosmer-lemeshow", "osius-rojek",
               "stukel")
  if (!is.character(method) || !length(method) || anyNA(method) ||
      any(!method %in% allowed)) stop("unsupported GOF method")
  if (!is.numeric(n_groups) || length(n_groups) != 1L ||
      !is.finite(n_groups) || n_groups < 3 || n_groups != floor(n_groups)) {
    stop("n_groups must be an integer >= 3")
  }
  if (n_groups != 10 && !"hosmer-lemeshow" %in% method) {
    stop("n_groups applies only to Hosmer-Lemeshow")
  }
  if (!is.character(grouping) || length(grouping) != 1L ||
      is.na(grouping) || !grouping %in% c("target", "quantile")) {
    stop("grouping must be 'target' or 'quantile'")
  }
  if (grouping != "target" && !"hosmer-lemeshow" %in% method) {
    stop("grouping applies only to Hosmer-Lemeshow")
  }
  if (!is.logical(pool) || length(pool) != 1L || is.na(pool)) {
    stop("pool must be TRUE or FALSE")
  }
  if (pool && !any(method %in% c("pearson", "deviance"))) {
    stop("pool applies only to Pearson and deviance")
  }
  if (!is.numeric(min_n) || length(min_n) != 1L || !is.finite(min_n) ||
      min_n <= 0) {
    stop("min_n must be a single positive number")
  }
  if (!is.numeric(min_expected) || length(min_expected) != 1L ||
      !is.finite(min_expected) || min_expected < 0) {
    stop("min_expected must be a non-negative number")
  }
  if (any(!method %in% c("pearson", "deviance")) &&
      (data$family != "binomial" || data$link != "logit")) {
    stop("requested method requires a binomial logit model")
  }
  method
}

.glm_gof_hl <- function(data, n_groups, grouping) {
  # Projecting a constant checks for an intercept despite aliased columns.
  q <- .glm_gof_basis(data$x)
  if (max(abs(1 - q %*% colSums(q))) > 1e-7) {
    stop("Hosmer-Lemeshow requires an intercept")
  }
  if (grouping == "quantile") {
    return(.glm_gof_hl_quantile(data, n_groups))
  }
  order <- order(data$mu)
  p <- signif(data$mu[order], 14)
  id <- match(p, unique(p))
  agg <- function(z) as.vector(rowsum(z[order], id, reorder = FALSE))
  blocks <- data.frame(observed = agg(data$observed),
                       expected = agg(data$expected), n = agg(data$n))
  target <- floor(sum(blocks$n) / n_groups + 0.5)
  group <- integer(nrow(blocks))
  current <- 1L
  size <- 0
  for (i in seq_len(nrow(blocks))) {
    f <- blocks$n[i]
    if (i > 1L && current < n_groups &&
        !(size < target && size + floor(f/2) <= target)) {
      current <- current + 1L
      size <- 0
    }
    group[i] <- current
    size <- size + f
  }
  if (current > 1L && size < sum(blocks$n)/(2*n_groups)) {
    group[group == current] <- current - 1L
  }
  as.data.frame(rowsum(as.matrix(blocks), group, reorder = FALSE))
}

.glm_gof_hl_quantile <- function(data, n_groups) {
  order <- order(data$mu)
  probabilities <- data$mu[order]
  cumulative <- cumsum(data$n[order])
  # Type-7 order statistics for the expanded sample, without expanding it.
  h <- 1 + (sum(data$n)-1) * seq(0, 1, by = 1/n_groups)
  index <- floor(h)
  lower <- findInterval(index-1, cumulative) + 1L
  upper <- findInterval(ceiling(h)-1, cumulative) + 1L
  breaks <- probabilities[lower]
  interpolate <- which(h > index & probabilities[upper] != breaks)
  fraction <- h[interpolate] - index[interpolate]
  breaks[interpolate] <- (1-fraction)*breaks[interpolate] +
    fraction*probabilities[upper[interpolate]]
  breaks <- unique(breaks)
  group <- if (length(breaks) < 2L) rep(1L, length(data$mu)) else
    cut(data$mu, breaks, include.lowest = TRUE, labels = FALSE)
  tab <- cbind(observed = data$observed, expected = data$expected, n = data$n)
  as.data.frame(rowsum(tab, group, reorder = TRUE))
}

.glm_gof_parts <- function(data, method, n_groups, validate = TRUE,
                           grouping = "target", pool = FALSE,
                           min_n = 5, min_expected = 5) {
  groups <- data.frame(observed = data$observed, expected = data$expected,
                        n = data$n)
  pooling <- FALSE
  if (pool && method %in% c("pearson", "deviance")) {
    groups <- .glm_gof_pool(groups, min_n, min_expected)
    pooling <- TRUE
  }
  parts <- list(groups = groups, df = nrow(groups) - data$rank)
  if (method == "hosmer-lemeshow") {
    parts$groups <- .glm_gof_hl(data, n_groups, grouping)
    parts$df <- nrow(parts$groups) - 2L
    parts$requested.groups <- n_groups
    parts$grouping <- grouping
  }
  if (method %in% c("pearson", "deviance")) {
    parts$pooling <- pooling
    parts$min_n <- min_n
    parts$min_expected <- min_expected
  }
  if (method == "osius-rojek") {
    v <- (1-2*data$mu) / sqrt(data$variance)
    residual <- v - data$q %*% crossprod(data$q, v)
    parts$variance <- 2*sum(1-1/data$n) + sum(residual^2)
    if (validate &&
        (!is.finite(parts$variance) || parts$variance <= 1e-12)) {
      stop("Osius-Rojek standardizing variance is zero or unstable")
    }
    parts$df <- 1L
  }
  if (method == "stukel") {
    eta <- stats::qlogis(data$mu)
    z <- cbind(eta^2 * (eta >= 0), eta^2 * (eta < 0))
    a <- sqrt(data$variance) * z
    a <- a - data$q %*% crossprod(data$q, a)
    # Discard numerical projection noise before column scaling.
    original <- sqrt(colSums((sqrt(data$variance) * z)^2))
    small <- sqrt(colSums(a^2)) <= 1e-10 * pmax(original, 1)
    a[, small] <- 0
    parts$q <- .glm_gof_basis(a)
    parts$df <- ncol(parts$q)
  }
  if (validate && parts$df <= 0) {
    stop("no positive residual or added-term degrees of freedom")
  }
  parts
}

.glm_gof_pool <- function(groups, min_n, min_expected) {
  groups <- groups[order(groups$expected / groups$n), , drop = FALSE]
  pooled <- list()
  observed <- 0
  expected <- 0
  n <- 0
  for (i in seq_len(nrow(groups))) {
    observed <- observed + groups$observed[i]
    expected <- expected + groups$expected[i]
    n <- n + groups$n[i]
    if (n >= min_n && expected >= min_expected) {
      pooled[[length(pooled) + 1L]] <-
        data.frame(observed = observed, expected = expected, n = n)
      observed <- 0
      expected <- 0
      n <- 0
    }
  }
  if (n > 0) {
    remainder <- data.frame(observed = observed, expected = expected, n = n)
    if (!length(pooled)) {
      pooled[[1L]] <- remainder
    } else {
      last <- pooled[[length(pooled)]]
      pooled[[length(pooled)]] <- data.frame(
        observed = last$observed + remainder$observed,
        expected = last$expected + remainder$expected,
        n = last$n + remainder$n)
    }
  }
  do.call(rbind, pooled)
}

.glm_gof_stat <- function(data, method, parts) {
  tab <- parts$groups
  if (method == "stukel") {
    residual <- (data$observed-data$expected) / sqrt(data$variance)
    return(sum(crossprod(parts$q, residual)^2))
  }
  variance <- if (data$family == "binomial")
    tab$expected * (1-tab$expected/tab$n) else tab$expected
  pearson <- sum((tab$observed-tab$expected)^2 / variance)
  if (method == "osius-rojek") {
    return((pearson-nrow(tab))^2 / parts$variance)
  }
  if (method != "deviance") return(pearson)
  contribution <- function(o, e) {
    positive <- o > 0
    sum(o[positive] * log(o[positive]/e[positive]))
  }
  value <- contribution(tab$observed, tab$expected)
  value <- value + if (data$family == "binomial") {
    contribution(tab$n-tab$observed, tab$n-tab$expected)
  } else -sum(tab$observed-tab$expected)
  max(0, 2*value)
}

.glm_gof_check <- function(data, method, parts) {
  tab <- parts$groups
  computability <- list(df = parts$df, positive.df = parts$df > 0,
                         ok = parts$df > 0)
  if (method == "osius-rojek") {
    computability$standardizing.variance <- parts$variance
    computability$variance.tolerance <- 1e-12
    computability$variance.usable <- is.finite(parts$variance) &&
      parts$variance > 1e-12
    computability$ok <- computability$ok && computability$variance.usable
  }
  if (method == "stukel") computability$estimable.added.terms <- parts$df
  details <- list(family = data$family, link = data$link, rank = data$rank,
    converged = TRUE, boundary.fitted = FALSE, groups = tab,
    computability = computability, n = sum(data$n),
    n.patterns = nrow(data$x), pattern.fraction = nrow(data$x)/sum(data$n),
    minimum.fitted.margin = min(if (data$family == "binomial")
      pmin(data$mu, 1-data$mu) else data$mu))
  if (!is.null(parts$pooling)) {
    details$pooling <- parts$pooling
    details$min_n <- parts$min_n
    details$min_expected <- parts$min_expected
  }
  notes <- c("Book guidelines are not guarantees of approximation accuracy.",
    "Computability is separate; see details$computability.")
  if (method %in% c("osius-rojek", "stukel")) {
    rows <- .asymcheck_rows(method, "asymptotic adequacy", NA_real_)
    notes <- c(notes,
      "No finite-sample adequacy cutoff is established by reviewed sources.",
      "Adequacy is unassessed; computability does not establish accuracy.")
  } else if (data$family == "binomial") {
    variance <- tab$expected*(1-tab$expected/tab$n)
    details$binomial.variance <- variance
    rows <- .asymcheck_rows(method,
      "minimum n_g * p.hat_g * (1-p.hat_g)", min(variance), 5, ">=",
      min(variance) >= 5)
    notes <- c(notes,
      "Ch. 11's binomial guideline operationalizes Ch. 16's large groups.",
      "It is applied within each covariate-pattern or HL risk group.")
    if (method == "hosmer-lemeshow") {
      details$requested.groups <- parts$requested.groups
      details$actual.groups <- nrow(tab)
      details$grouping <- parts$grouping
      rows <- rbind(.asymcheck_rows(method, "actual risk groups", nrow(tab),
        6, ">=", nrow(tab) >= 6), rows)
      notes <- c(notes,
        "Book Ch. 16 requires actual H >= 6, after retaining ties.",
        "Risk grouping and probability ties affect Hosmer-Lemeshow results.")
    } else notes <- c(notes,
      "Ch. 16 requires replication and G much smaller than n.",
      "Pattern sizes and G/n are reported without an invented ratio cutoff.")
    if (!is.null(parts$pooling)) {
      notes <- c(notes,
        if (isTRUE(parts$pooling)) "Adjacent groups were pooled."
        else "Groups were not pooled.")
    }
  } else {
    expected <- tab$expected
    details$expected.below.two <- sum(expected < 2)
    details$expected.below.five <- sum(expected < 5)
    details$fraction.expected.below.five <- mean(expected < 5)
    rows <- .asymcheck_rows(method,
      c("minimum expected events", "number expected < 2",
        "fraction expected < 5"),
      c(min(expected), sum(expected < 2), mean(expected < 5)),
      c(5, NA, NA), c(">=", NA, NA), c(min(expected) >= 5, NA, NA))
    notes <- c(notes,
      "Ch. 23: all expected counts >= 5 is a conservative screen.",
      "Any expected count < 2 or many < 5 merit attention.",
      if (isTRUE(parts$pooling)) "Adjacent groups were pooled."
      else "Groups were not pooled.",
      "No percentage cutoff is invented for 'many'.")
  }
  if (!computability$ok) notes <- c(notes,
    "Computability failed; inference rejects this test.")
  if (method == "stukel" && parts$df == 1) notes <- c(notes,
    "Only one Stukel direction is estimable.")
  .asymcheck_new("GLM goodness of fit", method, TRUE, rows,
    details, notes)
}

.glm_gof_precheck <- function(fit, method = "pearson", n_groups = 10,
                              grouping = "target", pool = FALSE,
                              min_n = 5, min_expected = 5,
                              asym_check = FALSE) {
  .asymcheck_flag(asym_check, "asym_check")
  data <- .glm_gof_data(fit)
  methods <- .glm_gof_methods(method, n_groups, data, grouping, pool,
                              min_n, min_expected)
  checks <- lapply(methods, function(name)
    .glm_gof_check(data, name, .glm_gof_parts(
      data, name, n_groups, validate = FALSE, grouping = grouping,
      pool = pool && name %in% c("pearson", "deviance"),
      min_n = min_n, min_expected = min_expected)))
  .glm_gof_combine(checks)
}

.glm_gof_combine <- function(checks) {
  checks <- unname(checks)
  if (length(checks) == 1L) return(checks[[1L]])
  methods <- vapply(checks, `[[`, character(1), "method")
  notes <- setdiff(unique(unlist(lapply(checks, `[[`, "notes"))),
                   "Criteria do not verify all sampling assumptions.")
  rows <- do.call(rbind, lapply(checks, `[[`, "checks"))
  rownames(rows) <- NULL
  result <- .asymcheck_new("GLM goodness of fit", methods, TRUE, rows,
    list(methods = stats::setNames(lapply(checks, `[[`, "details"), methods)),
    notes)
  status <- vapply(checks, `[[`, logical(1), "condition.met")
  result$condition.met <- if (any(!status, na.rm = TRUE)) FALSE else
    if (anyNA(status)) NA else TRUE
  result
}

#' @rdname glm_gof
#' @param x An ordered collection of GLM goodness-of-fit tests.
#' @param ... Reserved for future extensions.
#' @export
as.data.frame.ibist_glm_gof_tests <- function(x, ...) {
  data.frame(method = names(x),
    statistic = vapply(x, function(z) unname(z$statistic), numeric(1)),
    df = vapply(x, function(z) unname(z$parameter), numeric(1)),
    p.value = vapply(x, `[[`, numeric(1), "p.value"), row.names = NULL)
}

#' @rdname glm_gof
#' @export
print.ibist_glm_gof_tests <- function(x, ...) {
  print(as.data.frame(x), row.names = FALSE)
  cat("Tests use the same fit; p-values are unadjusted.\n")
  invisible(x)
}
