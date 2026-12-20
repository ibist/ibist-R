exact_unconditional_score <- function(
  x, n, parameter, null_value, alternative = "two.sided",
  tsmethod = "central", tol = 1e-8, nuisance_grid = 100L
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
  tie_tol <- if (is.finite(observed)) {
    64 * .Machine$double.eps * max(1, abs(observed))
  } else {
    0
  }
  upper_included <- score >= observed - tie_tol
  lower_included <- score <= observed + tie_tol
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
      outcomes, upper_included, n, parameter, null_value, tol, nuisance_grid
    ))
  }
  if (alternative == "less") {
    return(unconditional_tail_max(
      outcomes, lower_included, n, parameter, null_value, tol, nuisance_grid
    ))
  }
  if (tsmethod == "square") {
    square_tol <- if (is.finite(observed)) {
      64 * .Machine$double.eps * max(1, observed^2)
    } else {
      0
    }
    return(unconditional_tail_max(
      outcomes, score^2 >= observed^2 - square_tol & informative,
      n, parameter, null_value,
      tol, nuisance_grid
    ))
  }
  min(1, 2 * min(
    unconditional_tail_max(
      outcomes, upper_included, n, parameter, null_value, tol, nuisance_grid
    ),
    unconditional_tail_max(
      outcomes, lower_included, n, parameter, null_value, tol, nuisance_grid
    )
  ))
}

unconditional_score_ci <- function(
  x, n, parameter, conf_level, alternative, tsmethod = "central",
  tol = 1e-6, nuisance_grid = 100L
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
      tsmethod = tsmethod, tol = tol, nuisance_grid = nuisance_grid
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
      alpha, alternative, tsmethod, tol, nuisance_grid, lower = TRUE
    )
  }
  if (alternative == "greater") {
    upper <- if (parameter == "difference") 1 else Inf
  } else if (upper_index < length(grid)) {
    upper <- unconditional_ci_boundary(
      grid[upper_index], grid[upper_index + 1L], x, n, parameter,
      alpha, alternative, tsmethod, tol, nuisance_grid, lower = FALSE
    )
  }
  c(lower, upper)
}

agresti_min_score_ci <- function(x, n, conf_level, nuisance_grid = 1000L,
                                tol = 1e-6) {
  alpha <- 1 - conf_level
  sample_or <- x[1L] * (n[2L] - x[2L]) /
    ((n[1L] - x[1L]) * x[2L])
  if (!is.finite(sample_or) || sample_or <= 0) {
    sample_or <- (x[1L] + 0.5) * (n[2L] - x[2L] + 0.5) /
      ((n[1L] - x[1L] + 0.5) * (x[2L] + 0.5))
  }
  center <- log(sample_or)
  p_minus_alpha <- function(log_or) {
    exact_unconditional_score(
      x, n, "odds_ratio", exp(log_or), "two.sided", "square",
      nuisance_grid = nuisance_grid
    ) - alpha
  }
  bisect <- function(left, right) {
    f_left <- p_minus_alpha(left)
    f_right <- p_minus_alpha(right)
    if (f_left == 0) return(left)
    if (f_right == 0) return(right)
    if (sign(f_left) == sign(f_right)) {
      stop("Could not bracket an Agresti-Min interval limit.")
    }
    for (iteration in seq_len(100L)) {
      middle <- (left + right) / 2
      f_middle <- p_minus_alpha(middle)
      if (f_middle == 0) return(middle)
      if (sign(f_middle) == sign(f_left)) {
        left <- middle
        f_left <- f_middle
      } else {
        right <- middle
      }
      if (right - left <= tol) break
    }
    (left + right) / 2
  }
  lower <- bisect(center - 20, center)
  upper <- bisect(center, center + 20)
  exp(c(lower, upper))
}

unconditional_ci_boundary <- function(
  left, right, x, n, parameter, alpha, alternative, tsmethod, tol,
  nuisance_grid, lower
) {
  while (right - left > tol * max(1, abs(left), abs(right))) {
    middle <- if (parameter == "difference") (left + right) / 2 else {
      exp((log(left) + log(right)) / 2)
    }
    p_value <- exact_unconditional_score(
      x, n, parameter, middle, alternative,
      tsmethod = tsmethod, tol = tol, nuisance_grid = nuisance_grid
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
  outcomes, included, n, parameter, null_value, tol, nuisance_grid = 100L
) {
  # The default nuisance grid matches exact2x2's ucControl(nPgrid=100).
  limits <- unconditional_nuisance_limits(parameter, null_value)
  if (limits[1L] == limits[2L]) {
    q <- limits[1L]
  } else {
    q <- seq(limits[1L], limits[2L], length.out = nuisance_grid)
  }
  probs <- switch(parameter,
    difference = rbind(q + null_value, q),
    ratio = rbind(null_value * q, q),
    odds_ratio = rbind(null_value * q / (1 - q + null_value * q), q)
  )
  n1 <- n[1L]
  n2 <- n[2L]
  mass1 <- matrix(
    stats::dbinom(rep(0:n1, length(q)), n1,
                  rep(probs[1L, ], each = n1 + 1L)),
    nrow = n1 + 1L
  )
  mass2 <- matrix(
    stats::dbinom(rep(0:n2, length(q)), n2,
                  rep(probs[2L, ], each = n2 + 1L)),
    nrow = n2 + 1L
  )
  included_matrix <- matrix(included, nrow = n1 + 1L)
  values <- colSums(mass1 * (included_matrix %*% mass2))
  if (max(values) - min(values) <= tol) return(max(values))
  min(1, max(values))
}

unconditional_nuisance_limits <- function(parameter, null_value) {
  switch(parameter,
    difference = c(max(0, -null_value), min(1, 1 - null_value)),
    ratio = c(0, min(1, 1 / null_value)),
    odds_ratio = c(0, 1)
  )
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
