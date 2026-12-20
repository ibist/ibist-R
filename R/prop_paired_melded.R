paired_ci_melded <- function(b, c, n, conf_level, side) {
  tail <- ci_tail(conf_level, side)
  lower <- if (side == "upper") -1 else paired_melded_lower(b, c, n, tail)
  upper <- if (side == "lower") 1 else -paired_melded_lower(c, b, n, tail)
  c(lower, upper)
}

paired_melded_lower <- function(b, c, n, tail) {
  m <- b + c
  # Fay and Lumbard, equations (8) and (9). B_L is Beta(b, c + 1),
  # including the point mass at zero when b = 0.
  at_zero <- if (b == 0) 1 else stats::pbeta(0.5, b, c + 1)
  if (at_zero == tail) return(0)
  positive <- at_zero < tail
  # The lower bound uses T_L on the positive side and T_U on the negative
  # side. Swapping b and c gives the upper bound by reflection.
  a <- if (positive) m else m + 1
  d <- if (positive) n - m + 1 else n - m
  if (d == 0) return(2 * stats::qbeta(tail, b, c + 1) - 1)
  if (b == 0) {
    return(-stats::qbeta(tail, a, d, lower.tail = FALSE))
  }

  # Integrate P(B_L <= (1 + delta / T) / 2) over T. Use the uniform
  # probability transform of T to avoid integrating a narrow beta density.
  # At T <= |delta| the integrand is constant, so handle that mass directly.
  cdf <- function(delta) {
    if (delta == 0) return(at_zero)
    cutoff <- stats::pbeta(abs(delta), a, d)
    constant <- if (positive) cutoff else 0
    if (cutoff == 1) return(constant)
    integrand <- function(u) {
      t <- stats::qbeta(u, a, d)
      stats::pbeta((1 + delta / t) / 2, b, c + 1)
    }
    constant + stats::integrate(integrand, cutoff, 1, rel.tol = 1e-9,
                                abs.tol = tail * 1e-9,
                                subdivisions = 300L)$value
  }
  bounds <- if (positive) c(0, 1) else c(-1, 0)
  stats::uniroot(function(delta) cdf(delta) - tail, bounds,
                 tol = 1e-12)$root
}
