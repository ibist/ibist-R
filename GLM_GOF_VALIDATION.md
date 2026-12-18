# GLM goodness-of-fit specification and validation

R uses `glm_gof(fit, method="pearson", n_groups=10, grouping="target",
pool=FALSE, asym_check=FALSE)`. Python uses the same grouping and pooling
argument names, with `asymcheck` in place of R's `asym_check`. Both take the
fitted model first.
One method returns htest/TestResult. Multiple methods return an ordered
collection, preserving repetitions, with unadjusted p-values.

## Statistical scope

Pearson and deviance support binomial and Poisson GLMs with fixed
dispersion one. Aggregate identical design rows and offsets, using
integer trial/frequency weights. Retain expected totals and use $J-r$ df.
Zero-weight observations are excluded. Optional adjacent-pattern pooling
applies only to Pearson and deviance. It is disabled by default and uses
`min_n=5` and `min_expected=5`; asymptotic checks inspect the resulting
groups when pooling is enabled.
Logistic regression goodness-of-fit tests are provided through `glm_gof()`.

Hosmer-Lemeshow, Osius-Rojek, and Stukel require binomial logit models.
Hosmer-Lemeshow defaults to SAS target-frequency grouping with probability
ties at 14 significant digits and actual groups minus two df
(grouping="target"). R also offers
`grouping="quantile"`, using unique type-7 sample quantiles as right-closed
cutpoints. A cutpoint within a tied mass assigns the whole mass to the group
ending at that probability. Integer weights count as repeated subjects for
quantiles, computed without expanding the observations. Empty groups are
dropped before computing the statistic and df. Osius-Rojek
uses SAS's profile-count centering, $J$ rather than $J-r$, and reports
squared standardized $Z$ with one df. Stukel is an efficient score test
with nuisance projection, not a likelihood-ratio refit. Its df reflects
the estimable increment (one or two). Formula details are in function help.

## Published numerical benchmarks

For the book's NRS examples, weighted type-7 quantile grouping gives the
following results. The categorical-age model gives $X^2=2.6926104$,
$df=8$, $p=0.9521439$. The numeric-age model gives $X^2=7.0602359$,
$df=8$, $p=0.5301479$. SAS grouping gives respectively
$X^2=3.5468807$, $df=7$, $p=0.8302353$ and $X^2=6.8012604$, $df=8$,
$p=0.5582193$.
This is a grouping choice; the comparison establishes numerical agreement
for these examples without establishing comparative size or power.
Group sizes and observed event counts agree exactly. Aggregating fitted
expectations introduces floating-point differences up to 5.9e-10 in group
expected counts, 1.1e-11 in chi-square statistics, and 5.4e-13 in p-values.
Direct checks use absolute tolerances 1e-8, 1e-9, and 1e-12, respectively.

Quantile grouping uses type-7 cutpoints (Hyndman and Fan, 1996). Integer
frequency weights represent repeated observations without expanding the
data. Ties remain together, and empty groups are omitted. Focused checks
compare weighted quantiles with explicit expansion, including tied masses
and empty intervals. They also verify weighted/individual agreement,
retained grouping, pre/post diagnostics, invalid settings, and constant
predictions.

SAS LOGISTIC Example 79.19 reports these results for its training sample:

| Method | Published statistic | df | Published p-value |
| --- | --- | --- | --- |
| Pearson | 538.4877 | 544 | .5586 |
| Deviance | 606.5035 | 544 | .0324 |
| Hosmer-Lemeshow | 13.2967 | 8 | .1020 |
| Osius-Rojek | .8412 | 1 | .3590 |
| Stukel | 2.2581 | 2 | .3233 |

Both packages reproduce these to the reported precision. Source:
[SAS LOGISTIC manual][s], Example 79.19, Outputs 79.19.1 and 79.19.3.
The [SAS example program](
https://support.sas.com/documentation/onlinedoc/stat/ex_code/151/logiex19.html
) supplies the data definitions and training split.

Two additional published examples check grouped responses and offsets:
LOGISTIC Example 60.7 gives Pearson 6.6020 and deviance 7.7756, both
with four df. GENMOD's introductory insurance Poisson example gives
Pearson 2.8416 and deviance 2.8207, both with two df and a log-exposure
offset. Both packages reproduce these statistics. Tolerance is half a
unit in the last published decimal, with 1e-6 fitting allowance.

## Reproducible data and independent checks

`data-raw/export-python-glm-gof-reference.R` uses the public Wooldridge
Mroz data, reproduces SAS's RANUNI(3939) split with exact modular
arithmetic, and retains 552 training rows. Income is rounded to seven
significant digits as in the SAS listing. The generated CSV is shared by
both packages. Its response is nonparticipation (1-inlf), matching SAS's
default event. The CSV hash is recorded with eight R reference cases.
The exporter needs jsonlite and wooldridge; neither is a runtime dependency
for these GOF methods. Python fitting uses statsmodels (>=0.14).

Independent checks compare Poisson statistics with native GLM residuals
and deviance, Stukel with statsmodels' score test, and Osius-Rojek with
the direct information-matrix formula. Further checks cover offsets,
probit links, aliasing, repeated requests, frequency weights, zero-weight
boundary predictions, singular tests, and pre/attached/post diagnostics.
R/Python comparisons use 1e-12 fitting tolerances, 2e-7 relative and 1e-9
absolute tolerance for statistics/groups, and 1e-10 absolute for p-values.

## Book-based approximation diagnostics

The 2026-11-09 audit corrects R diagnostics first. Python translation and
shared-reference updates are deferred until R stabilizes; Python currently
reports GLM approximation adequacy as unassessed. Elizabeth's editorial
review of the proposed cross-chapter binomial guideline is pending in the
book's Calibration section. Numerical tests and grouping algorithms are
unchanged. All methods remain asymptotic; published agreement does not
establish finite-sample calibration.

- Binomial Pearson/deviance use each covariate-pattern group's fitted
  $n_g\hat p_g(1-\hat p_g)\ge5$. HL uses the same screen within risk groups
  and actual $H\ge6$, after ties. Applying Chapter 11's binomial guideline
  operationalizes Chapter 16's qualitative large-group requirement; the
  numerical variance cutoff is not explicitly stated in Chapter 16.
- Group sizes, total binomial trials, pattern count, and $G/n$ are retained.
  No ratio cutoff is invented for ``G much smaller than n.'' Unreplicated
  Bernoulli groups necessarily fail the binomial variance screen.
- Poisson Pearson/deviance use all fitted expected counts of at least 5 as a
  conservative Chapter 23 screen. Number below 2 and fraction below 5 are
  also reported, with no invented percentage for ``many.''
- Osius–Rojek/Stukel adequacy is unassessed (`condition.met = NA`). The book
  gives no criterion, and the reviewed papers establish no finite-sample
  cutoff. Degrees of freedom, standardizing variance, and estimable added
  terms are computability information, never
  approximation passes. Existing inference errors remain in place.
- A multiple-method summary cannot hide an unassessed method behind a
  passing one: any failure gives FALSE; otherwise any unassessed method
  gives NA; all passes give TRUE.

The book's NRS categorical-age example was checked using 90,122 observations,
32 covariate patterns, and model rank 8 (24 GOF df). Its minimum fitted
binomial variance is approximately 31.85, satisfying the proposed screen.
Focused regression cases include expected successes/failures 6/18 but
variance 4.5 (fail), the binomial threshold 5 (pass), five actual HL groups
despite ten requested (fail), and six adequate HL groups (pass). Poisson
small-count summaries use fitted means directly. Published SAS statistics
remain unchanged, and pre/attached/post diagnostics agree without running
test statistics during pre-checks.

Other R packages can use different risk grouping or Osius-Rojek variants.
Thorough package checks remain deferred until before a push.

## Reference audit, 2026-11-09

The supplied full PDFs of Osius and Rojek (1992) and Hosmer et al. (1997)
were reviewed, including the original limit conditions and variance
formulas. Stukel's original full paper remains unreviewed.

- Osius–Rojek, pp. 1146–1148: total sample size and number of independent
  multinomial groups increase; category and parameter counts stay fixed.
  Section 2.3 requires smooth probabilities, nonsingular information,
  consistency and an asymptotic expansion of the estimator, probability
  and derivative bounds, variance growth, and a group-size condition.
  These are conditions on sequences of designs, not finite-sample cutoffs.
  The probability bounds concern true probabilities; fitted extremes can
  flag concern but cannot verify the condition.
- The variance condition is bounded $J/\sigma^2$ as $J$ increases. Merely having
  positive fitted variance does not verify this. The size condition is
  increasing arithmetic mean group size OR $QM/\sqrt{n}$ tending to zero.
  Groups of size one satisfy the latter. No expected-count-five screen
  should be imposed on this test.
- Osius–Rojek, pp. 1150–1151: for binomial Pearson statistics,
  sigma^2 = 2*sum(1-1/N_j) + RSS from the specified weighted regression.
  This matches the implemented variance formula. With individual binary
  groups the first term vanishes; RSS can also vanish, including the
  constant model. A two-sided normal test is suggested for individual
  grouping; the implemented squared statistic with chi-square(1) tails
  gives that same p-value.
- Hosmer et al., p. 978, independently summarizes the binary-data
  $(X^2-n)/\sqrt{\mathrm{RSS}}$ formula. It then gives conditional moment
  corrections; p. 979 describes scaled chi-square calibration for better
  small-sample performance. These refinements are not implemented by our
  current Osius–Rojek method and must not be described as equivalent to it.
- Hosmer et al., p. 970, specifies Stukel's two added score-test terms.
  Its null simulations use n=100 and n=500, with 500 replications per
  design (pp. 971–973). These designs do not establish a universal
  sample-size threshold. The paper cautions about limited power and
  performance with more complicated models (pp. 976–977).

For now, approximation adequacy remains unassessed for these methods.
Group-size summaries, fitted probability extremes, and fitted $J/\sigma^2$
could describe the Osius–Rojek conditions, but no numerical pass/fail
threshold is justified by these papers. Positive variance and estimable
score terms remain computability checks. No inference or API was changed
as part of this reference review.

[or]: https://doi.org/10.1080/01621459.1992.10476271
[st]: https://doi.org/10.1080/01621459.1988.10478613
[comparison]: https://pubmed.ncbi.nlm.nih.gov/9160492/

[s]: https://support.sas.com/documentation/onlinedoc/stat/151/logistic.pdf
