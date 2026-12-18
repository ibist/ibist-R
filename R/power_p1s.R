#' One-sample proportion power and sample size calculation
#'
#' Computes power, sample size, or detectable effect size for a
#' one-sample binomial test. The interface mirrors
#' \code{stats::power.prop.test()}, but for the one-sample setting.
#'
#' Power can be computed using a normal approximation or exact binomial
#' methods. When \code{exact = TRUE}, the exact test is determined by
#' \code{exact_method}.
#'
#' For \code{exact_method = "quantile"}, the one-sided critical boundary is
#' the most extreme binomial quantile whose null tail probability does not
#' exceed \code{sig_level}. For a two-sided test, up to half of
#' \code{sig_level} is allocated to each tail.
#'
#' For \code{exact_method = "midp"}, the lower and upper mid-p tails at an
#' observed count \eqn{x} are, respectively,
#' \deqn{P_0(X < x) + \tfrac{1}{2}P_0(X = x)}
#' and
#' \deqn{P_0(X > x) + \tfrac{1}{2}P_0(X = x).}
#' A one-sided test rejects when the applicable mid-p tail is no greater than
#' \code{sig_level}. The central two-sided test implemented here rejects when
#' twice the smaller mid-p tail is no greater than \code{sig_level}. Other
#' two-sided mid-p tests may use different orderings of the sample space. Power
#' and
#' \code{achieved.sig.level} are the full probabilities of this deterministic
#' rejection region under \eqn{p_1} and \eqn{p_0}, respectively. Unlike the
#' other deterministic exact methods, a mid-p test need not control its actual
#' size at the nominal level for every \eqn{p_0}.
#'
#' For \code{exact_method = "midp-rand"}, the quantile method's critical
#' boundaries are retained, but an observation on either boundary is assigned
#' rejection probability one-half. Thus, each reported probability consists
#' of the probability strictly beyond the boundaries plus one-half of the
#' boundary mass. This randomized construction explains its connection to
#' mid-p tail probabilities.
#'
#' For \code{exact_method = "clopper-pearson"}, rejection is determined by
#' the one-sided exact binomial p-value or, for a two-sided test, twice the
#' smaller exact tail probability. This is equivalent to inversion of the
#' corresponding Clopper--Pearson acceptance region and controls size at
#' \code{sig_level}.
#'
#' @details
#' For the normal approximation, let
#' \eqn{s_0=\sqrt{p_0(1-p_0)/n}},
#' \eqn{s_1=\sqrt{p_1(1-p_1)/n}}, and
#' \eqn{c=1/(2n)} when \code{correct = TRUE}, or zero otherwise.
#' A \code{"greater"} test has power
#' \deqn{1-\Phi\left(\frac{p_0+z_{1-\alpha}s_0+c-p_1}{s_1}\right),}
#' and a \code{"less"} test has power
#' \deqn{\Phi\left(\frac{p_0-z_{1-\alpha}s_0-c-p_1}{s_1}\right).}
#' For a two-sided test, set \eqn{z=z_{1-\alpha/2}}. The lower- and
#' upper-tail powers are
#' \deqn{\Phi\left(\frac{p_0-zs_0-c-p_1}{s_1}\right)
#' \quad\text{and}\quad
#' 1-\Phi\left(\frac{p_0+zs_0+c-p_1}{s_1}\right).}
#' \code{strict = TRUE} adds both tails; otherwise, only the tail in the
#' direction of \eqn{p_1-p_0} is used.
#'
#' Exactly one of \code{n}, \code{p0}, \code{p1}, \code{power}, or
#' \code{sig_level} must be \code{NULL}; the missing quantity is solved
#' numerically.
#'
#' @param n Sample size for the single group.
#' @param p0 Null hypothesis proportion.
#' @param p1 Alternative hypothesis proportion.
#' @param power Desired power.
#' @param sig_level Significance level.
#' @param alternative Character string specifying the alternative
#'   hypothesis; one of \code{"two.sided"}, \code{"less"}, or
#'   \code{"greater"}.
#' @param correct Logical; if \code{TRUE}, apply continuity correction in the
#'   normal approximation. The default is \code{FALSE}, matching the
#'   uncorrected normal approximation in \code{stats::power.prop.test()}.
#' @param exact Logical; if \code{TRUE}, use an exact binomial method.
#' @param exact_method Method used for exact binomial power calculation.
#'   \code{"quantile"} uses fixed binomial rejection regions for stable
#'   power and sample-size inversion; \code{"midp"} uses a deterministic
#'   rejection region defined by one-sided or central two-sided mid-p values;
#'   \code{"midp-rand"} uses the
#'   quantile rejection boundaries and assigns rejection probability one-half
#'   at each boundary; \code{"clopper-pearson"} uses Clopper--Pearson
#'   acceptance regions and guarantees size not exceeding \code{sig_level}.
#' @param strict Logical; if \code{TRUE} and \code{alternative = "two.sided"},
#'   computes power accounting for both tails explicitly. Otherwise uses
#'   the standard one-sided approximation. The default is \code{FALSE},
#'   matching \code{stats::power.prop.test()}.
#' @param tol Numerical tolerance used in root finding.
#' @param max_n Maximum sample size for exact designs. For normal designs,
#'   this is the initial upper root bracket, which may be extended, matching
#'   the existing normal-solver behavior.
#' @param size_rule Character string specifying the rule used to select
#'   the sample size when \code{exact = TRUE}. Must be one of
#'   \code{"close"} (default) or \code{"minimal"}.
#'
#'   \code{"close"} selects the smallest sample size \eqn{n} such that
#'   the achieved significance level satisfies
#'   \eqn{\alpha_{\mathrm{act}} \le \alpha}, the power meets the target,
#'   and the achieved level is not too far below the nominal level:
#'   \deqn{\alpha_{\mathrm{act}} \ge c \alpha,}
#'   where \eqn{c =} \code{alpha_min_frac}. This rule avoids overly
#'   conservative designs and makes more efficient use of the type I
#'   error budget.
#'
#'   \code{"minimal"} selects the smallest sample size \eqn{n} such that
#'   the achieved significance level satisfies
#'   \eqn{\alpha_{\mathrm{act}} \le \alpha} and the power is at least the
#'   target value. This is the classical exact test design but may be
#'   conservative, with \eqn{\alpha_{\mathrm{act}} \ll \alpha}.
#' @param alpha_min_frac Numeric value in (0, 1) specifying the minimum
#'   fraction of the nominal significance level required for the achieved
#'   level when \code{size_rule = "close"}.
#'
#'   The achieved significance level must satisfy
#'   \deqn{\alpha_{\mathrm{act}} \ge
#'   \text{alpha_min_frac} \times \alpha.}
#'
#'   The default value \code{0.9} requires the achieved level to be at
#'   least 90\% of the nominal level. Smaller values allow more
#'   conservative designs, while larger values enforce closer agreement
#'   with the nominal level.
#' 
#'   See also \code{achieved.sig.level} in the returned value.
#'   For \code{exact_method = "midp-rand"}, this component is the randomized
#'   null rejection probability, including one-half of the mass at each
#'   rejection boundary.
#' 
#'
#' @return An object of class \code{"power.htest"} containing the computed
#'   quantity and test specifications. For exact calculations,
#'   \code{achieved.sig.level} is the null rejection probability. With
#'   \code{exact_method = "midp-rand"}, it includes the one-half randomized
#'   contribution at each boundary.
#'
#' @examples
#' ## Normal approximation (default)
#' power_p1s_test(n = 50, p0 = 0.1, p1 = 0.25)
#'
#' ## Exact binomial power (quantile-based, default exact method)
#' power_p1s_test(n = 50, p0 = 0.1, p1 = 0.25, exact = TRUE)
#'
#' ## Exact power for the deterministic mid-p test
#' power_p1s_test(
#'   n = 50, p0 = 0.1, p1 = 0.25,
#'   exact = TRUE, exact_method = "midp"
#' )
#'
#' ## Randomized mid-p power at the quantile rejection boundaries
#' power_p1s_test(
#'   n = 50, p0 = 0.1, p1 = 0.25,
#'   exact = TRUE, exact_method = "midp-rand"
#' )
#'
#' ## Exact Clopper--Pearson power (guaranteed size control)
#' power_p1s_test(
#'   n = 50, p0 = 0.1, p1 = 0.25,
#'   exact = TRUE, exact_method = "clopper-pearson"
#' )
#'
#' @importFrom stats dbinom pbinom qbinom
#' @importFrom stats dnorm pnorm qnorm
#' @importFrom stats uniroot density
#
#' @export
power_p1s_test <- function(
  n = NULL,
  p0 = NULL,
  p1 = NULL,
  power = NULL,
  sig_level = 0.05,
  alternative = c("two.sided", "less", "greater"),
  correct = FALSE,
  exact = FALSE,
  exact_method = c("quantile", "midp", "midp-rand", "clopper-pearson"),
  strict = FALSE,
  tol = .Machine$double.eps^0.5,
  max_n = 1e7,
  size_rule = c("close", "minimal"),
  alpha_min_frac = 0.9
) {
  alternative <- match.arg(alternative)
  exact_method <- match.arg(exact_method)
  size_rule <- match.arg(size_rule)

  ## ---- argument geometry ----
  is_null <- c(is.null(n), is.null(p0), is.null(p1),
               is.null(power), is.null(sig_level))
  if (sum(is_null) != 1L)
    stop("Exactly one of 'n', 'p0', 'p1', 'power', 'sig_level' must be NULL",
         call. = FALSE)

  ## ---- basic validation ----
  if (!is.null(n)) {
    if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n <= 0)
      stop("'n' must be a single positive number", call. = FALSE)
    n <- as.integer(ceiling(n))
  }
  if (!is.null(p0) && (!is.numeric(p0) || length(p0) != 1L ||
      !is.finite(p0) || p0 <= 0 || p0 >= 1))
    stop("'p0' must be a single number in (0,1)", call. = FALSE)
  if (!is.null(p1) && (!is.numeric(p1) || length(p1) != 1L ||
      !is.finite(p1) || p1 <= 0 || p1 >= 1))
    stop("'p1' must be a single number in (0,1)", call. = FALSE)
  if (!is.null(sig_level) && (!is.numeric(sig_level) ||
      length(sig_level) != 1L || !is.finite(sig_level) ||
      sig_level <= 0 || sig_level >= 1))
    stop("'sig_level' must be a single number in (0,1)", call. = FALSE)
  if (!is.null(power) && (!is.numeric(power) || length(power) != 1L ||
      !is.finite(power) || power <= 0 || power >= 1))
    stop("'power' must be a single number in (0,1)", call. = FALSE)
  if (!is.logical(correct) || length(correct) != 1L || is.na(correct))
    stop("'correct' must be TRUE or FALSE", call. = FALSE)
  if (!is.logical(exact) || length(exact) != 1L || is.na(exact))
    stop("'exact' must be TRUE or FALSE", call. = FALSE)
  if (!is.logical(strict) || length(strict) != 1L || is.na(strict))
    stop("'strict' must be TRUE or FALSE", call. = FALSE)
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
    stop("'tol' must be positive", call. = FALSE)
  if (!is.numeric(max_n) || length(max_n) != 1L ||
      !is.finite(max_n) || max_n < 1)
    stop("'max_n' must be at least 1", call. = FALSE)
  max_n <- as.integer(floor(max_n))
  if (!is.numeric(alpha_min_frac) || length(alpha_min_frac) != 1L ||
      !is.finite(alpha_min_frac) ||
      alpha_min_frac <= 0 || alpha_min_frac >= 1) {
    stop("'alpha_min_frac' must be in (0,1)", call. = FALSE)
  }

  if (!exact && exact_method != "quantile") {
    warning(
      "'exact_method' ignored when exact = FALSE",
      call. = FALSE
    )
  }

  ## ---- exact quantile rejection region cache ----
  rr_cache <- new.env(parent = emptyenv())

  get_rr <- function(n, p0, sig_level) {
    key <- paste(n, p0, sig_level, alternative, sep = "|")
    if (exists(key, envir = rr_cache, inherits = FALSE))
      return(get(key, envir = rr_cache, inherits = FALSE))

    if (alternative == "greater") {
      rr <- list(type = "greater",
                 k = qbinom(1 - sig_level, n, p0) + 1L)
    } else if (alternative == "less") {
      rr <- list(type = "less",
                 k = qbinom(sig_level, n, p0) - 1L)
    } else {
      rr <- list(
        type = "two.sided",
        k_lo = qbinom(sig_level / 2, n, p0) - 1L,
        k_hi = qbinom(1 - sig_level / 2, n, p0) + 1L
      )
    }

    assign(key, rr, envir = rr_cache)
    rr
  }

  ## ---- power bodies ----

  approx_power_body <- quote({
    se0 <- sqrt(p0 * (1 - p0) / n)
    se1 <- sqrt(p1 * (1 - p1) / n)
    delta <- if (correct) 0.5 / n else 0

    if (alternative == "greater") {
      z <- qnorm(1 - sig_level)
      1 - pnorm((p0 + z * se0 + delta - p1) / se1)
    } else if (alternative == "less") {
      z <- qnorm(1 - sig_level)
      pnorm((p0 - z * se0 - delta - p1) / se1)
    } else {
      z <- qnorm(1 - sig_level / 2)
      lower_tail <- pnorm((p0 - z * se0 - delta - p1) / se1)
      upper_tail <- 1 - pnorm((p0 + z * se0 + delta - p1) / se1)
      if (strict) {
        lower_tail + upper_tail
      } else {
        dominant_upper <- p1 >= p0
        if (dominant_upper) upper_tail else lower_tail
      }
    }
  })

  exact_quantile_power_body <- quote({
    rr <- get_rr(n, p0, sig_level)

    if (rr$type == "greater") {
      k <- rr$k
      if (exact_method == "midp-rand")
        pbinom(k, n, p1, lower.tail = FALSE) +
          0.5 * dbinom(k, n, p1)
      else
        pbinom(k - 1, n, p1, lower.tail = FALSE)
    } else if (rr$type == "less") {
      k <- rr$k
      if (exact_method == "midp-rand")
        pbinom(k - 1, n, p1) + 0.5 * dbinom(k, n, p1)
      else
        pbinom(k, n, p1)
    } else {
      k_lo <- rr$k_lo
      k_hi <- rr$k_hi
      if (exact_method == "midp-rand") {
        pbinom(k_lo - 1, n, p1) +
          0.5 * dbinom(k_lo, n, p1) +
          pbinom(k_hi, n, p1, lower.tail = FALSE) +
          0.5 * dbinom(k_hi, n, p1)
      } else {
        pbinom(k_lo, n, p1) +
          pbinom(k_hi - 1, n, p1, lower.tail = FALSE)
      }
    }
  })

  midp_power_body <- quote({
    x <- 0:n
    lower_midp <- pbinom(x - 1, n, p0) + 0.5 * dbinom(x, n, p0)
    upper_midp <- pbinom(x, n, p0, lower.tail = FALSE) +
      0.5 * dbinom(x, n, p0)
    midp_value <- if (alternative == "greater") {
      upper_midp
    } else if (alternative == "less") {
      lower_midp
    } else {
      pmin(1, 2 * pmin(lower_midp, upper_midp))
    }
    sum(dbinom(x[midp_value <= sig_level], n, p1))
  })

  clopper_pearson_power_body <- quote({
    x <- 0:n
    reject <- if (alternative == "greater") {
      pbinom(x - 1, n, p0, lower.tail = FALSE) <= sig_level
    } else if (alternative == "less") {
      pbinom(x, n, p0) <= sig_level
    } else {
      2 * pmin(
        pbinom(x, n, p0),
        pbinom(x - 1, n, p0, lower.tail = FALSE)
      ) <= sig_level
    }
    sum(dbinom(x[reject], n, p1))
  })

  ## ---- dispatch ----
  if (!exact) {
    power_body <- approx_power_body
  } else if (exact_method == "clopper-pearson") {
    power_body <- clopper_pearson_power_body
  } else if (exact_method == "midp") {
    power_body <- midp_power_body
  } else {
    power_body <- exact_quantile_power_body
  }

  find_root <- function(f, intervals, label) {
      if (is.numeric(intervals) && length(intervals) == 2L) {
          intervals <- list(intervals)
      }
      for (interval in intervals) {
          lower <- interval[1]
          upper <- interval[2]
          if (!is.finite(lower) || !is.finite(upper) || lower >= upper)
              next
          out <- try(stats::uniroot(f, c(lower, upper), tol = tol)$root,
                     silent = TRUE)
          if (!inherits(out, "try-error"))
              return(out)
      }
      stop("Could not solve for '", label, "' with the supplied parameters",
           call. = FALSE)
  }

  ## ---- solve for missing parameter ----
  if (is.null(power)) {
    power <- eval(power_body)
  }

  if (is.null(n)) {
      if (!exact) {
          n <- uniroot(function(n) eval(power_body) - power,
                       c(1, max_n), tol = tol,
                       extendInt = "upX")$root
      } else {
          power_at_n <- function(nn) {
              n <- as.integer(nn)
              eval(power_body)
          }
          
          alpha_at_n <- function(nn) {
              n <- as.integer(nn)
              p1 <- p0
              eval(power_body)
          }
          
          feasible <- function(nn) {
              a <- alpha_at_n(nn)
              pw <- power_at_n(nn)
              if (size_rule == "minimal") {
                  (a <= sig_level) && (pw >= power)
              } else {
                  (a <= sig_level) &&
                      (a >= alpha_min_frac * sig_level) &&
                      (pw >= power)
              }
          }
          
          # Exact power and achieved size are not monotone in n.
          # Scan in order to honor both minimality and the max_n bound.
          impossible <- p1 == p0 ||
              (alternative == "greater" && p1 < p0) ||
              (alternative == "less" && p1 > p0)
          if (impossible && power > sig_level) {
              stop("Target power is unattainable in the specified direction",
                   call. = FALSE)
          }
          found <- FALSE
          for (nn in seq_len(max_n)) {
              if (feasible(nn)) {
                  n <- nn
                  power <- power_at_n(n)
                  found <- TRUE
                  break
              }
          }
          if (!found) {
              stop("No feasible n up to 'max_n'; consider size_rule = ",
                   "'minimal' or a smaller alpha_min_frac", call. = FALSE)
          }
      }
  }

  
  if (is.null(p1)) {
      intervals <- switch(
          alternative,
          greater = list(c(p0 + tol, 1 - tol)),
          less = list(c(tol, p0 - tol)),
          two.sided = list(c(p0 + tol, 1 - tol), c(tol, p0 - tol))
      )
      p1 <- find_root(function(p1) eval(power_body) - power,
                      intervals, "p1")
  }

  if (is.null(p0)) {
      intervals <- switch(
          alternative,
          greater = list(c(tol, p1 - tol)),
          less = list(c(p1 + tol, 1 - tol)),
          two.sided = list(c(tol, p1 - tol), c(p1 + tol, 1 - tol))
      )
      p0 <- find_root(function(p0) eval(power_body) - power,
                      intervals, "p0")
  }
  
  if (is.null(sig_level)) {
      sig_level <- find_root(function(sig_level) eval(power_body) - power,
                             c(tol, 1 - tol), "sig_level")
  }

  achieved.sig.level <- if (exact) {
                            p1_save <- p1
                            p1 <- p0
                            out <- eval(power_body)
                            p1 <- p1_save
                            out
                        } else {
                            sig_level
                        }
  ## ---- return object ----
  method <- if (!exact)
    "One-sample proportion power calculation (normal approximation)"
  else if (exact_method == "clopper-pearson")
    "One-sample proportion power calculation (exact Clopper--Pearson)"
  else if (exact_method == "midp")
    "One-sample proportion power calculation (deterministic mid-p test)"
  else if (exact_method == "midp-rand")
    paste("One-sample proportion power calculation",
          "(randomized mid-p boundaries)")
  else
      "One-sample proportion power calculation (exact binomial)"
  
  out <- list(
      n = n,
      p0 = p0,
      p1 = p1,
      sig.level = sig_level,
      power = power,
      alternative = alternative,
      method = method
  )
  
  if (exact)
      out <- append(out,
                    list(achieved.sig.level = achieved.sig.level),
                    after = match("sig.level", names(out)))

  structure(out, class = "power.htest")
}



## Two cautions
## First, if you adopt the “close” rule, there may be cases where no
## sample size in a modest range satisfies both the power target and the
## closeness requirement. In that case, you should either keep searching or
## fall back to "minimal" with a warning.
## Second, for exact_method = "midp", your current use of
## alpha_at_n(nn) <= sig_level treats the mid-plevel as if it were a
## strict size bound. That is a design choice, but mid-p p is usually
## motivated precisely because it relaxes conservativeness. So you should
## decide explicitly whether you want "midp" to be planned under nominal
## mid-p level or under conservative actual size.
