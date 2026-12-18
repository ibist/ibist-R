#' Power Calculation for Two-Sample Proportion Test with Unequal Group Sizes
#'
#' Computes power, sample size, detectable proportions, or significance
#' level for a two-sample test comparing proportions, allowing unequal
#' group sizes through a user-specified allocation ratio.
#'
#' Exactly one of \code{n}, \code{p1}, \code{p2}, \code{power}, or
#' \code{sig_level} must be \code{NULL}, and that parameter is solved
#' from the others.
#'
#' @param n Sample size in the first group. The second group size is
#'   \code{n * group_rate}.
#' @param p1 Proportion in the first group.
#' @param p2 Proportion in the second group.
#' @param sig_level Significance level (type I error rate), must be in
#'   \code{[0, 1]}.
#' @param power Target power of the test.
#' @param group_rate Ratio of sample sizes between the second and first
#'   groups, defined as \eqn{n_2 / n_1}. Defaults to 1 (equal group sizes).
#' @param alternative Character string specifying the alternative
#'   hypothesis, either \code{"two.sided"} or \code{"one.sided"}.
#' @param correct Logical; if \code{TRUE}, apply continuity correction in the
#'   normal approximation. The default is \code{FALSE}, matching the
#'   uncorrected normal approximation in \code{stats::power.prop.test()}.
#' @param strict Logical; if \code{TRUE} and \code{alternative = "two.sided"},
#'   computes power accounting for both tails explicitly. Otherwise uses
#'   the standard one-sided approximation. The default is \code{FALSE},
#'   matching \code{stats::power.prop.test()}.
#' @param tol Tolerance for numerical root-finding when solving for an
#'   unknown parameter.
#'
#' @details
#' The calculation uses the normal approximation to the binomial
#' distribution. Let \eqn{n_1=n} and \eqn{n_2=n r_g}, where \eqn{r_g}
#' denotes \code{group_rate}. Define \eqn{d=|p_1-p_2|} and
#' \eqn{\bar p=(n_1p_1+n_2p_2)/(n_1+n_2)}. The null and alternative
#' standard errors are
#' \deqn{s_0=\sqrt{\bar p(1-\bar p)(1/n_1+1/n_2)},\qquad
#' s_1=\sqrt{p_1(1-p_1)/n_1+p_2(1-p_2)/n_2}.}
#' For a one-sided calculation, \eqn{z=z_{1-\alpha}}; for a two-sided
#' calculation, \eqn{z=z_{1-\alpha/2}}. Here \eqn{\alpha} is
#' \code{sig_level}.
#' The continuity correction is
#' \eqn{c=(1/2)(1/n_1+1/n_2)} when \code{correct = TRUE}, and zero otherwise.
#' The default dominant-tail power is
#' \deqn{\Phi\left(\frac{d-zs_0-c}{s_1}\right).}
#' With \code{strict = TRUE} for a two-sided test, add the opposite-tail
#' probability:
#' \deqn{\Phi\left(\frac{-d-zs_0-c}{s_1}\right).}
#' Unknown design quantities are solved numerically from these equations.
#'
#' The code is adapted from stats::power.power.test() by allowing different
#' group sizes and continuity correction.
#'
#' @return
#' An object of class \code{"power.htest"} with components:
#' \item{n}{Sample size in the first group.}
#' \item{p1}{Proportion in the first group.}
#' \item{p2}{Proportion in the second group.}
#' \item{sig.level}{Significance level.}
#' \item{power}{Power of the test.}
#' \item{alternative}{Type of alternative hypothesis.}
#' \item{note}{Clarifies that \code{n} refers to the first group size and
#'   states whether continuity correction was applied.}
#' \item{method}{Description of the method.}
#'
#' @note
#' This function generalizes \code{stats::power.prop.test()} by allowing
#' unequal group sizes through \code{group_rate}. When
#' \code{group_rate = 1}, the two functions are equivalent.
#'
#' @examples
#' # Power with unequal group sizes (n2 = 2 * n1)
#' power_p2s_test(n = 100, p1 = 0.3, p2 = 0.5, group_rate = 2)
#'
#' # Required sample size in group 1
#' power_p2s_test(p1 = 0.3, p2 = 0.5, power = 0.8, group_rate = 1.5)
#'
#' @export
power_p2s_test <- function(n = NULL, p1 = NULL, p2 = NULL,
                           sig_level = 0.05, power = NULL,
                           group_rate = 1,
                           alternative = c("two.sided", "one.sided"),
                           correct = FALSE,
                           strict = FALSE, 
                           tol = .Machine$double.eps^0.25) {
    if (sum(sapply(list(n, p1, p2, power, sig_level), is.null)) != 1)
        stop("exactly one of 'n', 'p1', 'p2', 'power', and 'sig_level' must be NULL")
    if (!is.null(n) && (!is.numeric(n) || length(n) != 1L ||
        !is.finite(n) || n <= 0))
        stop("'n' must be a single positive number")
    if (!is.null(p1) && (!is.numeric(p1) || length(p1) != 1L ||
        !is.finite(p1) || p1 <= 0 || p1 >= 1))
        stop("'p1' must be a single number in (0, 1)")
    if (!is.null(p2) && (!is.numeric(p2) || length(p2) != 1L ||
        !is.finite(p2) || p2 <= 0 || p2 >= 1))
        stop("'p2' must be a single number in (0, 1)")
    if (!is.null(power) && (!is.numeric(power) || length(power) != 1L ||
        !is.finite(power) || power <= 0 || power >= 1))
        stop("'power' must be a single number in (0, 1)")
    if (!is.null(sig_level) && (!is.numeric(sig_level) ||
        length(sig_level) != 1L || !is.finite(sig_level) ||
        sig_level <= 0 || sig_level >= 1))
        stop("'sig_level' must be a single number in (0, 1)")
    if (!is.numeric(group_rate) || length(group_rate) != 1L ||
        !is.finite(group_rate) || group_rate <= 0)
        stop("'group_rate' must be a single positive number")
    if (!is.logical(correct) || length(correct) != 1L || is.na(correct))
        stop("'correct' must be TRUE or FALSE")
    if (!is.logical(strict) || length(strict) != 1L || is.na(strict))
        stop("'strict' must be TRUE or FALSE")
    if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
        stop("'tol' must be positive")
    alternative <- match.arg(alternative)
    tside <- switch(alternative, one.sided = 1, two.sided = 2)
    p.body <- if (strict && tside == 2) quote({
        n1 <- n; n2 <- n * group_rate
        qu <- qnorm(sig_level/tside, lower.tail = FALSE)
        d <- abs(p1 - p2)
        delta  <- if (correct) 0.5 * (1 / n1 + 1 / n2) else 0
        q1 <- 1 - p1; q2 <- 1 - p2
        pbar <- (n1 * p1 + n2 * p2) / (n1 + n2)
        qbar <- 1 - pbar
        se.num <- sqrt(pbar * qbar * (1 / n1 + 1 / n2))
        se.den <- sqrt(p1 * q1 / n1 + p2 * q2 / n2)
        pnorm( (d - qu * se.num - delta) / se.den ) +
            pnorm((d + qu * se.num + delta) / se.den, lower.tail=FALSE) 
    }) else quote({
        n1 <- n; n2 <- n * group_rate
        qu <- qnorm(sig_level/tside, lower.tail = FALSE)
        d <- abs(p1 - p2)
        delta  <- if (correct) 0.5 * (1 / n1 + 1 / n2) else 0
        q1 <- 1 - p1; q2 <- 1 - p2
        pbar <- (n1 * p1 + n2 * p2) / (n1 + n2)
        qbar <- 1 - pbar
        se.num <- sqrt(pbar * qbar * (1 / n1 + 1 / n2))
        se.den <- sqrt(p1 * q1 / n1 + p2 * q2 / n2)
        pnorm( (d - qu * se.num - delta) / se.den )
    })
    if (is.null(power)) 
        power <- eval(p.body)
    else if (is.null(n)) 
        n <- uniroot(function(n) eval(p.body) - power, c(1, 1e+07), 
            tol = tol, extendInt = "upX")$root
    else if (is.null(p1)) {
        p1 <- uniroot(function(p1) eval(p.body) - power, c(0, 
            p2), tol = tol, extendInt = "yes")$root
        if (p1 < 0) 
            warning("No p1 in [0, p2] can be found to achieve the desired power")
    }
    else if (is.null(p2)) {
        p2 <- uniroot(function(p2) eval(p.body) - power, c(p1, 
            1), tol = tol, extendInt = "yes")$root
        if (p2 > 1) 
            warning("No p2 in [p1, 1] can be found to achieve the desired power")
    }
    else if (is.null(sig_level)) {
        sig_level <- uniroot(function(sig_level) eval(p.body) -
            power, c(1e-10, 1 - 1e-10), tol = tol, extendInt = "upX")$root
        if (sig_level < 0 || sig_level > 1)
            warning("No significance level [0, 1] can be found to achieve the desired power")
    }
    else stop("internal error", domain = NA)
    method <- "Two-sample proportions power calculation"
    note <- paste(
        "n is number in the 1st group;",
        if (correct) "continuity correction applied" else "no continuity correction"
    )
    structure(list(n = n, p1 = p1, p2 = p2, sig.level = sig_level,
                   power = power, alternative = alternative,
                   note = note,
                   method = method),
              class = "power.htest")
}
