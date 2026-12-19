exact_unconditional_score <- function(
  x, n, parameter, null_value, alternative = "two.sided",
  tsmethod = "central", tol = 1e-8
) {
  if (prod(n + 1) > 1e6) {
    stop("Exact unconditional enumeration requires at most 1,000,000 ",
         "possible tables.")
  }
  outcomes <- expand.grid(x1 = 0:n[1L], x2 = 0:n[2L])
  score <- unconditional_score_stat(
    outcomes$x1, outcomes$x2, n, parameter, null_value
  )
  observed <- unconditional_score_stat(
    x[1L], x[2L], n, parameter, null_value
  )
  upper_included <- score >= observed
  lower_included <- score <= observed
  informative <- rep(TRUE, nrow(outcomes))
  if (parameter %in% c("ratio", "odds_ratio")) {
    informative <- !(outcomes$x1 == 0 & outcomes$x2 == 0)
  }
  if (parameter == "odds_ratio") {
    informative <- informative &
      !(outcomes$x1 == n[1L] & outcomes$x2 == n[2L])
  }
  upper_included <- upper_included & informative
  lower_included <- lower_included & informative
  if (alternative == "greater") {
    return(unconditional_tail_max(
      outcomes, upper_included, n, parameter, null_value, tol
    ))
  }
  if (alternative == "less") {
    return(unconditional_tail_max(
      outcomes, lower_included, n, parameter, null_value, tol
    ))
  }
  if (tsmethod == "square") {
    return(unconditional_tail_max(
      outcomes, score^2 >= observed^2 & informative,
      n, parameter, null_value,
      tol
    ))
  }
  min(1, 2 * min(
    unconditional_tail_max(
      outcomes, upper_included, n, parameter, null_value, tol
    ),
    unconditional_tail_max(
      outcomes, lower_included, n, parameter, null_value, tol
    )
  ))
}

unconditional_score_ci <- function(
  x, n, parameter, conf_level, alternative, tsmethod = "central",
  tol = 1e-6
) {
  alpha <- 1 - conf_level
  if (parameter == "difference") {
    grid <- seq(-1, 1, length.out = 101L)
  } else {
    grid <- exp(seq(-24, 24, length.out = 101L))
  }
  test_alternative <- if (alternative == "two.sided") {
    rep("two.sided", length(grid))
  } else {
    rep(alternative, length(grid))
  }
  p_values <- vapply(seq_along(grid), function(index) {
    exact_unconditional_score(
      x, n, parameter, grid[index], test_alternative[index],
      tsmethod = tsmethod, tol = tol
    )
  }, numeric(1))
  accepted <- p_values >= alpha
  positions <- which(accepted)
  if (!length(positions)) {
    return(if (parameter == "difference") c(NA_real_, NA_real_) else
      c(NA_real_, NA_real_))
  }
  lower_index <- min(positions)
  upper_index <- max(positions)
  lower <- if (parameter == "difference") -1 else 0
  upper <- if (parameter == "difference") 1 else Inf
  if (alternative == "less") {
    lower <- if (parameter == "difference") -1 else 0
  } else if (lower_index > 1L) {
    lower <- unconditional_ci_boundary(
      grid[lower_index - 1L], grid[lower_index], x, n, parameter,
      alpha, alternative, tsmethod, tol, lower = TRUE
    )
  }
  if (alternative == "greater") {
    upper <- if (parameter == "difference") 1 else Inf
  } else if (upper_index < length(grid)) {
    upper <- unconditional_ci_boundary(
      grid[upper_index], grid[upper_index + 1L], x, n, parameter,
      alpha, alternative, tsmethod, tol, lower = FALSE
    )
  }
  c(lower, upper)
}

unconditional_ci_boundary <- function(
  left, right, x, n, parameter, alpha, alternative, tsmethod, tol, lower
) {
  while (right - left > tol * max(1, abs(left), abs(right))) {
    middle <- if (parameter == "difference") (left + right) / 2 else {
      exp((log(left) + log(right)) / 2)
    }
    p_value <- exact_unconditional_score(
      x, n, parameter, middle, alternative,
      tsmethod = tsmethod, tol = tol
    )
    if (lower) {
      if (p_value >= alpha) right <- middle else left <- middle
    } else if (p_value >= alpha) {
      left <- middle
    } else {
      right <- middle
    }
  }
  if (lower) right else left
}

unconditional_tail_max <- function(
  outcomes, included, n, parameter, null_value, tol
) {
  limits <- unconditional_nuisance_limits(parameter, null_value)
  probability <- function(q) {
    probs <- switch(parameter,
      difference = c(q + null_value, q),
      ratio = c(null_value * q, q),
      odds_ratio = c(null_value * q / (1 - q + null_value * q), q)
    )
    masses <- outer(
      stats::dbinom(0:n[1L], n[1L], probs[1L]),
      stats::dbinom(0:n[2L], n[2L], probs[2L])
    )
    sum(masses[which(included)])
  }
  unconditional_maximize(probability, limits, tol)
}

unconditional_nuisance_limits <- function(parameter, null_value) {
  switch(parameter,
    difference = c(max(0, -null_value), min(1, 1 - null_value)),
    ratio = c(0, min(1, 1 / null_value)),
    odds_ratio = c(0, 1)
  )
}

unconditional_maximize <- function(probability, limits, tol) {
  if (limits[1L] == limits[2L]) return(probability(limits[1L]))
  # exact2x2's default ucControl() uses nPgrid = 100. Match that grid so
  # exact-method results agree with the package used for validation.
  grid <- seq(limits[1L], limits[2L], length.out = 100L)
  values <- vapply(grid, probability, numeric(1))
  if (max(values) - min(values) <= tol) return(max(values))
  min(1, max(values))
}

unconditional_score_stat <- function(x1, x2, n, parameter, null_value) {
  x1 <- as.numeric(x1)
  x2 <- as.numeric(x2)
  n1 <- n[1L]
  n2 <- n[2L]
  if (parameter == "difference") {
    lower <- max(0, -null_value)
    upper <- min(1, 1 - null_value)
    if (lower == upper) {
      q <- rep(lower, length(x1))
    } else {
      left <- rep(lower, length(x1))
      right <- rep(upper, length(x1))
      for (iteration in seq_len(60L)) {
        q <- (left + right) / 2
        p1 <- q + null_value
        p2 <- q
        derivative <- binomial_likelihood_slope(x1, n1, p1) +
          binomial_likelihood_slope(x2, n2, p2)
        move_left <- derivative > 0
        move_left[is.na(move_left)] <- FALSE
        left[move_left] <- q[move_left]
        right[!move_left] <- q[!move_left]
      }
      q <- (left + right) / 2
    }
    p1 <- q + null_value
    p2 <- q
    numerator <- x1 / n1 - x2 / n2 - null_value
    variance <- p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2
    numerator <- round(numerator, 10L)
    standard_error <- round(sqrt(variance), 10L)
    result <- numerator / standard_error
    result[numerator == 0 & standard_error == 0] <- 0
    return(result)
  } else if (parameter == "ratio") {
    theta <- null_value
    total <- x1 + x2
    b <- theta * (n1 + x2) + n2 + x1
    discriminant <- pmax(0, b^2 - 4 * theta * (n1 + n2) * total)
    q <- ifelse(total == 0, 0,
                2 * total / (b + sqrt(discriminant)))
    p1 <- theta * q
    p2 <- q
    numerator <- x1 / n1 - theta * x2 / n2
    variance <- p1 * (1 - p1) / n1 +
      theta^2 * p2 * (1 - p2) / n2
  } else {
    theta <- null_value
    total <- x1 + x2
    left <- rep(-40, length(x1))
    right <- rep(40, length(x1))
    for (iteration in seq_len(60L)) {
      eta <- (left + right) / 2
      p2 <- stats::plogis(eta)
      p1 <- stats::plogis(eta + log(theta))
      derivative <- total - n1 * p1 - n2 * p2
      move_left <- derivative > 0
      left[move_left] <- eta[move_left]
      right[!move_left] <- eta[!move_left]
    }
    eta <- (left + right) / 2
    p2 <- stats::plogis(eta)
    p1 <- stats::plogis(eta + log(theta))
    all_zero <- total == 0
    all_success <- total == n1 + n2
    p1[all_zero] <- 0
    p2[all_zero] <- 0
    p1[all_success] <- 1
    p2[all_success] <- 1
    v1 <- n1 * p1 * (1 - p1)
    v2 <- n2 * p2 * (1 - p2)
    numerator <- x1 - n1 * p1
    variance <- ifelse(v1 + v2 == 0, 0, v1 * v2 / (v1 + v2))
  }
  numerator <- as.numeric(numerator)
  standard_error <- sqrt(pmax(variance, 0))
  result <- numerator / standard_error
  result[numerator == 0 & standard_error == 0] <- 0
  result
}

binomial_likelihood_slope <- function(x, n, p) {
  success <- numeric(length(x))
  failure <- numeric(length(x))
  positive <- x > 0
  incomplete <- x < n
  success[positive] <- x[positive] / p[positive]
  failure[incomplete] <- -(n - x[incomplete]) / (1 - p[incomplete])
  success + failure
}
