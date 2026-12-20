% Generated from R/ordinal_assoc.R: do not edit by hand
\name{ordinal_assoc}
\alias{ordinal_assoc}
\alias{print.ibist_ordinal_assoc}
\title{Ordinal Association Measures with Asymptotic Confidence Intervals and Tests}
\usage{
ordinal_assoc(
  x,
  measure = c(
    "gamma", "tau-b", "tau-c", "somers-c|r", "somers-r|c",
    "pearson", "spearman"
  ),
  conf_level = 0.95,
  alternative = c("two.sided", "greater", "less"),
  row_scores = NULL,
  col_scores = NULL
)
}
\arguments{
\item{x}{A two-dimensional matrix or table of non-negative integer counts.
Rows and columns must be ordered from the lowest to highest category.}

\item{measure}{One or more measures: \code{"gamma"}, \code{"tau-b"},
\code{"tau-c"}, \code{"somers-c|r"}, \code{"somers-r|c"},
\code{"pearson"}, and \code{"spearman"}. By default, all seven are
computed.}

\item{conf_level}{Confidence level for the asymptotic confidence
intervals.}

\item{alternative}{Alternative hypothesis for the tests:
\code{"two.sided"}, \code{"greater"}, or \code{"less"}. Positive
association means that higher row categories tend to occur with higher
column categories. Also determines the direction of the confidence
intervals.}

\item{row_scores, col_scores}{Optional numeric scores for row and column
categories when computing Pearson correlation. By default, numeric
category labels are used; otherwise, category order numbers are used.
Spearman correlation always uses marginal midrank scores.}
}
\value{
An object of class \code{"ibist_ordinal_assoc"} containing:
\describe{
  \item{estimate}{Named vector of selected association estimates.}
  \item{std.error}{Named vector of asymptotic standard errors.}
  \item{conf.int}{Matrix of lower and upper confidence limits.}
  \item{statistic}{Named asymptotic test statistics, one per selected
  measure.}
  \item{p.value}{Named p-values, one per selected measure.}
  \item{S, var.S}{The observed concordance contrast and its null variance.}
  \item{concordant, discordant}{Concordant and discordant pair counts.}
}
}
\description{
Computes ordinal association measures and their asymptotic confidence
intervals from an RxC table. It also tests the null hypothesis that each
association measure is zero.
}
\details{
The procedure computes the concordant and discordant pair counts, n_C and
n_D, and sets S = n_C - n_D. Its null variance is
\deqn{\mathrm{Var}_0(S) = \sum_{ij} n_{ij}(A_{ij}-D_{ij})^2 - 4S^2/n,}
where A_ij and D_ij are the concordant and discordant contributions for cell
(i,j). The test statistic is Z = S/sqrt(Var_0(S)).

Write \eqn{N_R={n\choose2}-\sum_i{n_{i+}\choose2}} and
\eqn{N_C={n\choose2}-\sum_j{n_{+j}\choose2}} for the numbers of
pairs not tied on the row and column variables. The measures are
\deqn{\gamma=\frac{S}{n_C+n_D},\qquad
\tau_b=\frac{S}{\sqrt{N_RN_C}},\qquad
\tau_c=\frac{2dS}{n^2(d-1)},}
where \eqn{d=\min(R,C)}. Somers' directional measures are
\eqn{\Delta(C|R)=S/N_R} and \eqn{\Delta(R|C)=S/N_C}.
Given row scores \eqn{u_i} and column scores \eqn{v_j}, Pearson correlation
is
\deqn{r=\frac{\sum_{ij}n_{ij}(u_i-\bar u)(v_j-\bar v)}
{\sqrt{\left\{\sum_i n_{i+}(u_i-\bar u)^2\right\}
\left\{\sum_j n_{+j}(v_j-\bar v)^2\right\}}},}
where \eqn{\bar u=\sum_i n_{i+}u_i/n} and
\eqn{\bar v=\sum_j n_{+j}v_j/n}. Spearman correlation uses marginal
midranks as the scores. Thus Pearson estimates depend on supplied scores,
but Spearman estimates do not.

The concordance-based measures share a test statistic, but Pearson and
Spearman correlations use their own multinomial null variances. Standard
errors and confidence intervals are computed separately for each measure.
Every interval is a Wald interval,
\eqn{\hat\theta\pm z\,\mathrm{SE}(\hat\theta)}, using the multinomial
estimation variance. Concordance-based tests use
\eqn{Z=S/\sqrt{\mathrm{Var}_0(S)}}; Pearson and Spearman tests use their
measure-specific multinomial null variances. These intervals need not invert
the corresponding tests.
For \code{alternative = "two.sided"}, intervals are untruncated Wald
intervals using \eqn{z_{1-\alpha/2}}. For \code{"greater"} or \code{"less"},
the finite bound uses \eqn{z_{1-\alpha}}, with the other endpoint at 1 or
-1, respectively; the finite bound is restricted to \eqn{[-1,1]}.
Here \eqn{\alpha} is one minus \code{conf_level}. Intervals use estimation
variances rather than null variances, so they need not agree exactly with
decisions from the corresponding tests.
Rows and columns with zero marginal totals are dropped before computation.

The \code{"somers-c|r"} measure is Somers' Delta(C|R), treating the row
variable as explanatory; \code{"somers-r|c"} is Delta(R|C), treating the
column variable as explanatory.

Pearson correlation uses the supplied category scores or the default
category scores described above (numeric labels such as 1, 2, and 10 are
used as-is). Spearman correlation uses marginal
midranks, so observations tied within a category receive the same rank.
The correlation standard errors and null variances use multinomial
contingency-table formulas. The confidence intervals are Wald intervals.
}
\examples{
tab <- matrix(c(12, 3, 1, 4, 9, 2, 1, 5, 13), nrow = 3, byrow = TRUE)
ordinal_assoc(tab)
ordinal_assoc(
  tab,
  measure = c("tau-b", "somers-c|r", "pearson", "spearman")
)
}
\references{
Brown, M. B., and Benedetti, J. K. (1977). Sampling behavior of tests for
correlation in two-way contingency tables. \emph{Journal of the American
Statistical Association}, 72(358), 309--315.

Goodman, L. A., and Kruskal, W. H. (1954). Measures of association for
cross classifications. \emph{Journal of the American Statistical
Association}, 49(268), 732--764.

Kendall, M. G. (1970). \emph{Rank Correlation Methods} (4th ed.). Griffin.

Somers, R. H. (1962). A new asymmetric measure of association for ordinal
variables. \emph{American Sociological Review}, 27(6), 799--811.

Stuart, A. (1953). The estimation and comparison of strengths of association
in contingency tables. \emph{Biometrika}, 40(1--2), 105--110.
}
\keyword{htest}
