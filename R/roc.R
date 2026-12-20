#' Construct an empirical ROC curve
#'
#' @param response Binary response vector.
#' @param predictor Numeric marker or score vector.
#' @param event Value of `response` denoting a case.
#' @param direction Whether larger or smaller predictor values indicate cases.
#' @return An `ibist_roc` object with coordinates, thresholds, AUC, and the
#'   retained row indices. Missing response/predictor pairs are removed.
#' @export
roc_curve <- function(response, predictor, event, direction = "auto") {
  if (length(response) != length(predictor) || !length(response)) {
    stop("'response' and 'predictor' must have the same positive length.")
  }
  if (length(event) != 1L || is.na(event)) stop("'event' must be one value.")
  keep <- !is.na(response) & !is.na(predictor)
  response <- response[keep]
  predictor <- predictor[keep]
  if (!is.numeric(predictor) || any(!is.finite(predictor))) {
    stop("'predictor' must contain finite numeric values.")
  }
  labels <- unique(response)
  if (length(labels) != 2L || !any(response == event)) {
    stop("'response' must have exactly two observed classes, including ",
         "'event'.")
  }
  if (length(direction) != 1L || is.na(direction) ||
      !direction %in% c("auto", "higher", "lower")) {
    stop("'direction' must be 'auto', 'higher', or 'lower'.")
  }
  is_case <- response == event
  cases <- predictor[is_case]
  controls <- predictor[!is_case]
  if (direction == "auto") {
    direction <- if (stats::median(cases) >= stats::median(controls)) {
      "higher"
    } else {
      "lower"
    }
  }
  score <- if (direction == "higher") predictor else -predictor
  score_levels <- sort(unique(score), decreasing = TRUE)
  case_counts <- tabulate(match(cases, score_levels),
                          nbins = length(score_levels))
  control_counts <- tabulate(match(controls, score_levels),
                             nbins = length(score_levels))
  thresholds <- c(Inf, score_levels, -Inf)
  tpr <- c(0, cumsum(case_counts) / length(cases), 1)
  fpr <- c(0, cumsum(control_counts) / length(controls), 1)
  auc <- sum(diff(fpr) * (utils::head(tpr, -1L) +
                            utils::tail(tpr, -1L)) / 2)
  structure(list(
    response = response, predictor = predictor, event = event,
    direction = direction, fpr = fpr, tpr = tpr,
    thresholds = if (direction == "higher") thresholds else -thresholds,
    auc = auc, n_case = sum(is_case), n_control = sum(!is_case),
    row_index = which(keep)
  ), class = "ibist_roc")
}

#' @export
print.ibist_roc <- function(x, ...) {
  cat("Empirical ROC curve\n")
  cat("direction: ", x$direction, "\n", sep = "")
  cat("cases: ", x$n_case, "; controls: ", x$n_control, "\n", sep = "")
  cat("AUC: ", format(x$auc), "\n", sep = "")
  invisible(x)
}

#' Plot an empirical ROC curve
#'
#' @param x An `ibist_roc` object.
#' @param add Add the curve to an existing ROC plot.
#' @param xlim,ylim Axis limits, each a pair in `[0, 1]`.
#' @param xlab,ylab Axis labels.
#' @param ... Further arguments passed to the base graphics plotting functions.
#' @return The ROC object, invisibly.
#' @export
plot.ibist_roc <- function(
  x, add = FALSE, xlim = c(0, 1), ylim = c(0, 1),
  xlab = "False positive rate", ylab = "True positive rate", ...
) {
  if (!inherits(x, "ibist_roc")) stop("'x' must be an ibist_roc object.")
  if (!is.logical(add) || length(add) != 1L || is.na(add)) {
    stop("'add' must be TRUE or FALSE.")
  }
  if (add) {
    graphics::lines(x$fpr, x$tpr, type = "S", ...)
  } else {
    graphics::plot(
      x$fpr, x$tpr, type = "S", xlim = xlim, ylim = ylim,
      xlab = xlab, ylab = ylab, ...
    )
    graphics::abline(0, 1, lty = 2, col = "gray")
  }
  invisible(x)
}

#' Compute area under an ROC curve in a specified region
#'
#' @param roc An `ibist_roc` object.
#' @param fpr_lim,tpr_lim Numeric lower and upper limits in `[0, 1]`.
#' @return The area under the curve inside the specified ROC rectangle.
#'   Portions above `tpr_lim[2]` are capped at that bound, and the area below
#'   `tpr_lim[1]` is excluded.
#' @details
#' The area is
#' \eqn{\int_{a}^{b}\max\{0,\min[R(u),d]-c\}\,du}, where
#' \eqn{[a,b]} is `fpr_lim`, \eqn{[c,d]} is `tpr_lim`, and \eqn{R(u)}
#' is the empirical ROC curve. Full limits give the usual AUC.
#' @examples
#' curve <- roc_curve(c(1, 1, 0, 0), c(3, 1, 2, 0), event = 1)
#' roc_auc(curve)
#' roc_auc_ci(curve)
#' roc_auc(curve, fpr_lim = c(0, 0.1), tpr_lim = c(0.8, 1))
#' @export
roc_auc <- function(roc, fpr_lim = c(0, 1), tpr_lim = c(0, 1)) {
  if (!inherits(roc, "ibist_roc")) stop("'roc' must be an ibist_roc object.")
  validate_roc_limits(fpr_lim, "fpr_lim")
  validate_roc_limits(tpr_lim, "tpr_lim")
  if (all(fpr_lim == c(0, 1)) && all(tpr_lim == c(0, 1))) {
    return(roc$auc)
  }
  x <- roc$fpr
  y <- roc$tpr
  area <- 0
  for (i in seq_len(length(x) - 1L)) {
    dx <- x[i + 1L] - x[i]
    if (dx <= 0) next
    left <- max(x[i], fpr_lim[1L])
    right <- min(x[i + 1L], fpr_lim[2L])
    if (right <= left) next
    slope <- (y[i + 1L] - y[i]) / dx
    ya <- y[i] + slope * (left - x[i])
    yb <- y[i] + slope * (right - x[i])
    if (slope == 0) {
      height <- max(0, min(ya, tpr_lim[2L]) - tpr_lim[1L])
      area <- area + (right - left) * height
    } else {
      low <- left + (tpr_lim[1L] - ya) / slope
      high <- left + (tpr_lim[2L] - ya) / slope
      lo <- max(left, min(low, high))
      hi <- min(right, max(low, high))
      if (hi > lo) {
        ylo <- y[i] + slope * (lo - x[i])
        yhi <- y[i] + slope * (hi - x[i])
        area <- area + (hi - lo) * (ylo + yhi) / 2 -
          (hi - lo) * tpr_lim[1L]
      }
    }
  }
  unname(area)
}

#' Confidence intervals for ROC areas
#'
#' @param roc An `ibist_roc` object.
#' @param fpr_lim,tpr_lim Numeric lower and upper limits in `[0, 1]`.
#' @param method One or more of `"delong"` and `"bootstrap"`.
#' @param n_resamples Number of stratified bootstrap resamples, at least 99.
#' @param conf_level Confidence level, strictly between zero and one.
#' @param side Interval form: `"two.sided"`, `"lower"`, or `"upper"`.
#' @param alternative Compatibility alias: `"two.sided"`, `"less"`, or
#'   `"greater"`.
#' @param seed Optional non-negative integer for reproducible bootstrapping.
#' @return An `ibist_ci` object with one interval per requested method.
#' @details
#' DeLong intervals use the case and control placement variance and are
#' available only for the full AUC. Bootstrap intervals resample cases and
#' controls separately and use percentile limits. Restricted area intervals
#' therefore require `method = "bootstrap"`.
#' @references DeLong, E. R., DeLong, D. M., and Clarke-Pearson, D. L. (1988).
#' Comparing the areas under two or more correlated receiver operating
#' characteristic curves: a nonparametric approach. *Biometrics*, 44, 837-845.
#' @examples
#' curve <- roc_curve(c(1, 1, 0, 0), c(3, 1, 2, 0), event = 1)
#' roc_auc_ci(curve)
#' roc_auc_ci(curve, method = "bootstrap", n_resamples = 999, seed = 10)
#' @export
roc_auc_ci <- function(
  roc, fpr_lim = c(0, 1), tpr_lim = c(0, 1), method = "delong",
  n_resamples = 2000L, conf_level = 0.95, side = NULL,
  alternative = NULL, seed = NULL
) {
  if (!inherits(roc, "ibist_roc")) stop("'roc' must be an ibist_roc object.")
  validate_roc_limits(fpr_lim, "fpr_lim")
  validate_roc_limits(tpr_lim, "tpr_lim")
  if (!is.character(method) || !length(method) || anyNA(method) ||
      any(!method %in% c("delong", "bootstrap"))) {
    stop("'method' must contain 'delong' or 'bootstrap'.")
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be strictly between zero and one.")
  }
  orientation <- resolve_ci_side(side, alternative)
  side <- orientation$side
  validate_roc_seed(seed)
  restricted <- any(fpr_lim != c(0, 1)) || any(tpr_lim != c(0, 1))
  if (restricted && "delong" %in% method) {
    stop("DeLong intervals are implemented only for full AUC.")
  }
  if ("bootstrap" %in% method &&
      (!is.numeric(n_resamples) || length(n_resamples) != 1L ||
       !is.finite(n_resamples) || n_resamples < 99 ||
       n_resamples != as.integer(n_resamples))) {
    stop("'n_resamples' must be an integer of at least 99.")
  }
  if ("delong" %in% method && min(roc$n_case, roc$n_control) < 2L) {
    stop("DeLong intervals require at least two cases and controls.")
  }
  estimate <- roc_auc(roc, fpr_lim, tpr_lim)
  tail <- ci_tail(conf_level, side)
  intervals <- lapply(method, function(name) {
    if (name == "delong") {
      placements <- roc_auc_placements(roc)
      se <- sqrt(stats::var(placements$case) / roc$n_case +
                   stats::var(placements$control) / roc$n_control)
      limits <- estimate + c(-1, 1) * stats::qnorm(1 - tail) * se
      limits <- pmin(1, pmax(0, limits))
    } else {
      boot <- with_roc_seed(seed, roc_auc_bootstrap_one(
        roc, fpr_lim, tpr_lim, as.integer(n_resamples)
      ))
      limits <- stats::quantile(boot, c(tail, 1 - tail), names = FALSE)
    }
    ci_bounds(limits, side, domain = c(0, 1))
  })
  new_ibist_ci(
    method = method, estimate = estimate, intervals = intervals,
    conf_level = conf_level, parameter = "ROC area",
    data.name = deparse(substitute(roc)), side = side
  )
}

roc_auc_placements <- function(roc) {
  case <- roc$response == roc$event
  score <- if (roc$direction == "higher") roc$predictor else -roc$predictor
  cases <- score[case]
  controls <- score[!case]
  sorted_controls <- sort(controls)
  control_le <- findInterval(cases, sorted_controls)
  control_lt <- findInterval(cases, sorted_controls, left.open = TRUE)
  case_placement <- (control_lt + 0.5 * (control_le - control_lt)) /
    length(controls)
  sorted_cases <- sort(cases)
  case_le <- findInterval(controls, sorted_cases)
  case_lt <- findInterval(controls, sorted_cases, left.open = TRUE)
  control_placement <- (length(cases) - case_le +
                          0.5 * (case_le - case_lt)) / length(cases)
  list(case = case_placement, control = control_placement)
}

roc_auc_bootstrap_one <- function(roc, fpr_lim, tpr_lim, n) {
  cases <- roc$predictor[roc$response == roc$event]
  controls <- roc$predictor[roc$response != roc$event]
  vapply(seq_len(n), function(i) {
    control_sample <- sample(controls, length(controls), replace = TRUE)
    case_sample <- sample(cases, length(cases), replace = TRUE)
    response <- c(rep(roc$event, length(case_sample)),
                  rep(if (is.logical(roc$event)) !roc$event else
                    setdiff(unique(roc$response), roc$event)[1L],
                    length(control_sample)))
    boot_roc <- roc_curve(response, c(case_sample, control_sample),
                          roc$event, roc$direction)
    roc_auc(boot_roc, fpr_lim, tpr_lim)
  }, numeric(1))
}

validate_roc_limits <- function(x, name) {
  if (!is.numeric(x) || length(x) != 2L || anyNA(x) || any(!is.finite(x)) ||
      x[1L] < 0 || x[2L] > 1 || x[1L] >= x[2L]) {
    stop("'", name, "' must be two increasing finite values in [0, 1].")
  }
}

#' Compare areas under two ROC curves
#'
#' @param roc1,roc2 `ibist_roc` objects from the same or independent subjects.
#' @param fpr_lim,tpr_lim Numeric lower and upper limits in `[0, 1]`.
#' @param paired Whether the predictors were measured on the same subjects.
#' @param method Use DeLong's variance estimate for full AUCs or stratified
#'   bootstrap inference for restricted areas.
#' @param n_resamples Number of bootstrap resamples when `method = "bootstrap"`.
#' @param conf_level Confidence level for the difference interval.
#' @param alternative Alternative hypothesis: `"two.sided"`, `"less"`, or
#'   `"greater"`.
#' @param seed Optional non-negative integer for reproducible resampling.
#' @return An object of class `"htest"` with the area difference and interval.
#' @details
#' `paired = TRUE` requires identical responses and retained row indices.
#' DeLong inference uses case and control placements and requires at least two
#' cases and two controls in each curve. For each marker, it estimates the
#' variance as the case-placement variance divided by the number of cases plus
#' the control-placement variance divided by the number of controls. Paired
#' inference applies this calculation to within-subject placement differences
#' and uses a normal reference distribution. Unpaired inference uses a Welch
#' t reference distribution. The bootstrap resamples cases and controls
#' separately; its p-value uses centered bootstrap differences.
#' @references DeLong, E. R., DeLong, D. M., and Clarke-Pearson, D. L. (1988).
#' Comparing the areas under two or more correlated receiver operating
#' characteristic curves: a nonparametric approach. *Biometrics*, 44, 837-845.
#' @examples
#' y <- c(1, 1, 0, 0)
#' first <- roc_curve(y, c(3, 1, 2, 0), event = 1)
#' second <- roc_curve(y, c(2, 0, 3, 1), event = 1)
#' roc_auc_test(first, second, paired = TRUE)
#' @export
roc_auc_test <- function(
  roc1, roc2, fpr_lim = c(0, 1), tpr_lim = c(0, 1), paired = TRUE,
  method = c("delong", "bootstrap"), n_resamples = 2000L,
  conf_level = 0.95, alternative = c("two.sided", "less", "greater"),
  seed = NULL
) {
  validate_roc_pair(roc1, roc2, paired)
  validate_roc_limits(fpr_lim, "fpr_lim")
  validate_roc_limits(tpr_lim, "tpr_lim")
  method <- match.arg(method)
  alternative <- match.arg(alternative)
  validate_roc_seed(seed)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be strictly between zero and one.")
  }
  if (method == "delong" &&
      (any(fpr_lim != c(0, 1)) || any(tpr_lim != c(0, 1)))) {
    stop("DeLong inference is implemented only for the full AUC.")
  }
  estimate1 <- roc_auc(roc1, fpr_lim, tpr_lim)
  estimate2 <- roc_auc(roc2, fpr_lim, tpr_lim)
  difference <- estimate1 - estimate2
  if (method == "delong") {
    if (min(roc1$n_case, roc1$n_control, roc2$n_case,
            roc2$n_control) < 2L) {
      stop("DeLong inference requires at least two cases and controls in ",
           "each ROC curve.")
    }
    influence <- roc_auc_influence(roc1, roc2, paired)
    variance <- influence$variance
    if (!is.finite(variance) || variance < 0 ||
        (variance == 0 && difference != 0)) {
      stop("The estimated DeLong variance is not positive.")
    }
    se <- sqrt(variance)
    statistic <- if (se == 0) 0 else difference / se
    if (is.null(influence$df)) {
      p.value <- switch(alternative,
        two.sided = 2 * stats::pnorm(-abs(statistic)),
        less = stats::pnorm(statistic), greater = stats::pnorm(-statistic)
      )
      critical <- stats::qnorm(
        1 - (1 - conf_level) / if (alternative == "two.sided") 2 else 1
      )
      stat_name <- "z"
    } else {
      p.value <- switch(alternative,
        two.sided = 2 * stats::pt(-abs(statistic), influence$df),
        less = stats::pt(statistic, influence$df),
        greater = stats::pt(-statistic, influence$df)
      )
      critical <- stats::qt(
        1 - (1 - conf_level) / if (alternative == "two.sided") 2 else 1,
        influence$df
      )
      stat_name <- "t"
    }
    interval <- switch(alternative,
      two.sided = c(difference - critical * se, difference + critical * se),
      less = c(-Inf, difference + critical * se),
      greater = c(difference - critical * se, Inf)
    )
    df <- influence$df
  } else {
    if (!is.numeric(n_resamples) || length(n_resamples) != 1L ||
        !is.finite(n_resamples) || n_resamples < 99 ||
        n_resamples != as.integer(n_resamples)) {
      stop("'n_resamples' must be an integer of at least 99.")
    }
    boot <- with_roc_seed(seed, roc_auc_bootstrap(
      roc1, roc2, paired, fpr_lim, tpr_lim, as.integer(n_resamples)
    ))
    se <- stats::sd(boot)
    centered <- boot - difference
    p.value <- switch(alternative,
      two.sided = (1 + sum(abs(centered) >= abs(difference))) /
        (length(boot) + 1),
      less = (1 + sum(centered <= difference)) / (length(boot) + 1),
      greater = (1 + sum(centered >= difference)) / (length(boot) + 1)
    )
    tail <- (1 - conf_level) / if (alternative == "two.sided") 2 else 1
    interval <- if (alternative == "two.sided") {
      stats::quantile(boot, c(tail, 1 - tail), names = FALSE, type = 6)
    } else if (alternative == "less") {
      c(-Inf, stats::quantile(boot, 1 - tail, names = FALSE, type = 6))
    } else {
      c(stats::quantile(boot, tail, names = FALSE, type = 6), Inf)
    }
    statistic <- if (se == 0) 0 else difference / se
    stat_name <- "z"
    df <- NULL
  }
  result <- list(
    statistic = stats::setNames(statistic, stat_name),
    parameter = if (is.null(df)) NULL else c(df = df), p.value = p.value,
    conf.int = structure(interval, conf.level = conf_level),
    estimate = c(`area 1` = estimate1, `area 2` = estimate2,
                 difference = difference),
    null.value = c(`area difference` = 0), alternative = alternative,
    method = if (method == "delong") "DeLong test for ROC areas" else
      "Stratified bootstrap test for ROC areas",
    data.name = paste(deparse(substitute(roc1)), "and",
                      deparse(substitute(roc2)))
  )
  class(result) <- "htest"
  result
}

validate_roc_pair <- function(roc1, roc2, paired) {
  if (!inherits(roc1, "ibist_roc") || !inherits(roc2, "ibist_roc")) {
    stop("'roc1' and 'roc2' must be ibist_roc objects.")
  }
  if (!is.logical(paired) || length(paired) != 1L || is.na(paired)) {
    stop("'paired' must be TRUE or FALSE.")
  }
  if (!identical(roc1$event, roc2$event)) {
    stop("Both ROC curves must use the same event value.")
  }
  if (paired && !identical(roc1$response, roc2$response)) {
    stop("Paired ROC curves must have identical response vectors.")
  }
  if (paired && !identical(roc1$row_index, roc2$row_index)) {
    stop("Paired ROC curves must retain the same original rows.")
  }
}

roc_auc_influence <- function(roc1, roc2, paired) {
  scores <- function(x) if (x$direction == "higher") x$predictor else
    -x$predictor
  influence <- function(x) {
    case <- x$response == x$event
    a <- scores(x)[case]
    b <- scores(x)[!case]
    sorted_b <- sort(b)
    b_le <- findInterval(a, sorted_b)
    b_lt <- findInterval(a, sorted_b, left.open = TRUE)
    case <- (b_lt + 0.5 * (b_le - b_lt)) / length(b)
    sorted_a <- sort(a)
    a_le <- findInterval(b, sorted_a)
    a_lt <- findInterval(b, sorted_a, left.open = TRUE)
    control <- (length(a) - a_le + 0.5 * (a_le - a_lt)) / length(a)
    list(case = case, control = control)
  }
  one <- influence(roc1)
  two <- influence(roc2)
  if (paired) {
    components <- c(
      stats::var(one$case - two$case) / length(one$case),
      stats::var(one$control - two$control) / length(one$control)
    )
    df <- NULL
  } else {
    components <- c(
      stats::var(one$case) / length(one$case),
      stats::var(one$control) / length(one$control),
      stats::var(two$case) / length(two$case),
      stats::var(two$control) / length(two$control)
    )
    variance1 <- sum(components[1:2])
    variance2 <- sum(components[3:4])
    df <- if (sum(components) == 0) {
      Inf
    } else {
      sum(components)^2 /
        (variance1^2 / (roc1$n_case + roc1$n_control - 1) +
           variance2^2 / (roc2$n_case + roc2$n_control - 1))
    }
  }
  list(variance = sum(components), df = df)
}

roc_auc_bootstrap <- function(roc1, roc2, paired, fpr_lim, tpr_lim, n) {
  case1 <- which(roc1$response == roc1$event)
  control1 <- which(roc1$response != roc1$event)
  case2 <- which(roc2$response == roc2$event)
  control2 <- which(roc2$response != roc2$event)
  vapply(seq_len(n), function(i) {
    if (paired) {
      ci <- sample(case1, length(case1), replace = TRUE)
      ni <- sample(control1, length(control1), replace = TRUE)
      ids1 <- c(ci, ni)
      ids2 <- ids1
    } else {
      ids1 <- c(sample(case1, length(case1), replace = TRUE),
                sample(control1, length(control1), replace = TRUE))
      ids2 <- c(sample(case2, length(case2), replace = TRUE),
                sample(control2, length(control2), replace = TRUE))
    }
    y1 <- roc1$response[ids1]
    y2 <- roc2$response[ids2]
    a <- roc_curve(y1, roc1$predictor[ids1], roc1$event, roc1$direction)
    b <- roc_curve(y2, roc2$predictor[ids2], roc2$event, roc2$direction)
    roc_auc(a, fpr_lim, tpr_lim) - roc_auc(b, fpr_lim, tpr_lim)
  }, numeric(1))
}

validate_roc_seed <- function(seed) {
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L ||
                         !is.finite(seed) || seed < 0 ||
                         seed != as.integer(seed))) {
    stop("'seed' must be NULL or a non-negative integer.")
  }
}

with_roc_seed <- function(seed, expr) {
  if (is.null(seed)) return(force(expr))
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(seed)
  force(expr)
}

#' Compare the shapes of two ROC curves
#'
#' The statistic is computed on the two curves clipped to the specified TPR
#' limits and over the specified FPR range. Inference uses a centered
#' case-control bootstrap, preserving paired observations when requested.
#'
#' @param roc1,roc2 `ibist_roc` objects from the same or independent subjects.
#' @param fpr_lim,tpr_lim Numeric lower and upper limits in `[0, 1]`.
#' @param paired Whether the predictors were measured on the same subjects.
#' @param statistic `"ks"` for the maximum vertical distance, `"l1"` for
#'   integrated absolute distance, or `"l2"` for integrated squared distance.
#' @param n_resamples Number of bootstrap resamples, at least 99.
#' @param seed Optional non-negative integer for reproducible resampling.
#' @return An object of class `"htest"` with the distance statistic and
#'   bootstrap p-value.
#' @details
#' The null hypothesis is equality of the two ROC functions over the requested
#' FPR range, after clipping both curves to the TPR limits. The p-value uses
#' the centered bootstrap distribution of the selected distance. Paired
#' resampling samples cases and controls separately but keeps both marker
#' values for each sampled subject together. Independent resampling samples
#' each curve separately within case and control groups.
#' @references Martínez-Camblor, P., Carleos, C., and Corral, N. (2013).
#' General nonparametric ROC curve comparison. *Journal of the Korean
#' Statistical Society*, 42, 71-81. \doi{10.1016/j.jkss.2012.05.002}.
#' Martínez-Camblor, P., and Corral, N. (2012). A general bootstrap algorithm
#' for hypothesis testing. *Journal of Statistical Planning and Inference*,
#' 142, 589-600. \doi{10.1016/j.jspi.2011.09.003}.
#' @examples
#' y <- c(1, 1, 0, 0)
#' first <- roc_curve(y, c(3, 1, 2, 0), event = 1)
#' second <- roc_curve(y, c(2, 0, 3, 1), event = 1)
#' roc_curve_test(first, second, paired = TRUE, seed = 10)
#' @export
roc_curve_test <- function(
  roc1, roc2, fpr_lim = c(0, 1), tpr_lim = c(0, 1), paired = TRUE,
  statistic = c("ks", "l1", "l2"), n_resamples = 999L, seed = NULL
) {
  validate_roc_pair(roc1, roc2, paired)
  validate_roc_limits(fpr_lim, "fpr_lim")
  validate_roc_limits(tpr_lim, "tpr_lim")
  statistic <- match.arg(statistic)
  validate_roc_seed(seed)
  if (!is.numeric(n_resamples) || length(n_resamples) != 1L ||
      !is.finite(n_resamples) || n_resamples < 99 ||
      n_resamples != as.integer(n_resamples)) {
    stop("'n_resamples' must be an integer of at least 99.")
  }
  grid <- seq(fpr_lim[1L], fpr_lim[2L], length.out = 1001L)
  observed_delta <- roc_curve_delta(roc1, roc2, grid, tpr_lim)
  observed <- roc_curve_distance(observed_delta, grid, statistic)
  boot <- with_roc_seed(seed, replicate(as.integer(n_resamples), {
    pair <- bootstrap_roc_pair(roc1, roc2, paired)
    roc_curve_delta(pair[[1L]], pair[[2L]], grid, tpr_lim) - observed_delta
  }))
  boot_stat <- apply(boot, 2L, roc_curve_distance, grid = grid,
                     statistic = statistic)
  p.value <- (1 + sum(boot_stat >= observed)) / (length(boot_stat) + 1)
  result <- list(
    statistic = stats::setNames(observed, statistic), parameter = NULL,
    p.value = p.value, estimate = c(distance = observed),
    null.value = c(distance = 0), alternative = "two.sided",
    method = paste("Centered bootstrap test of ROC curve shape (",
                   statistic, ")", sep = ""),
    data.name = paste(deparse(substitute(roc1)), "and",
                      deparse(substitute(roc2)))
  )
  class(result) <- "htest"
  result
}

roc_curve_delta <- function(roc1, roc2, grid, tpr_lim) {
  curve_values <- function(roc) {
    xy <- roc_unique_xy(roc)
    values <- stats::approx(xy$x, xy$y, xout = grid, rule = 2)$y
    pmin(tpr_lim[2L], pmax(tpr_lim[1L], values))
  }
  curve_values(roc1) - curve_values(roc2)
}

roc_curve_distance <- function(delta, grid, statistic) {
  if (statistic == "ks") return(max(abs(delta)))
  widths <- diff(grid)
  if (statistic == "l1") {
    return(sum(widths * (abs(utils::head(delta, -1L)) +
                           abs(utils::tail(delta, -1L))) / 2))
  }
  sum(widths * (utils::head(delta, -1L)^2 +
                  utils::head(delta, -1L) * utils::tail(delta, -1L) +
                  utils::tail(delta, -1L)^2) / 3)
}

bootstrap_roc_pair <- function(roc1, roc2, paired) {
  case1 <- which(roc1$response == roc1$event)
  control1 <- which(roc1$response != roc1$event)
  if (paired) {
    cases <- sample(case1, length(case1), replace = TRUE)
    controls <- sample(control1, length(control1), replace = TRUE)
    ids1 <- ids2 <- c(cases, controls)
  } else {
    ids1 <- c(sample(case1, length(case1), replace = TRUE),
              sample(control1, length(control1), replace = TRUE))
    case2 <- which(roc2$response == roc2$event)
    control2 <- which(roc2$response != roc2$event)
    ids2 <- c(sample(case2, length(case2), replace = TRUE),
              sample(control2, length(control2), replace = TRUE))
  }
  list(
    roc_curve(roc1$response[ids1], roc1$predictor[ids1], roc1$event,
              roc1$direction),
    roc_curve(roc2$response[ids2], roc2$predictor[ids2], roc2$event,
              roc2$direction)
  )
}

roc_unique_xy <- function(roc) {
  top <- tapply(roc$tpr, roc$fpr, max)
  list(x = as.numeric(names(top)), y = as.numeric(top))
}
