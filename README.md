# R Package **ibist**

The R package **ibist** is a companion to the book
"Introduction to Biostatistical Analysis of Proportions and Rates"
by Elizabeth D. Schifano and Jun Yan

## Features

The package **ibist** provides functions, datasets, and demos
used in the book.

Public function and argument names use snake case. Existing dotted function
names still accept their original arguments. For new code, use names such
as `or_2x2_ci(x, conf_level = 0.95)`.

`indep_test(x, method = "pearson")` wraps `stats::chisq.test()` for
contingency-table independence, with continuity correction off by default.
Use `method = "likelihood-ratio"` for the likelihood-ratio G-squared test. Both return
observed and expected cell counts alongside the test results. Set
`correct = TRUE` for Yates' correction in Pearson's test of a 2 x 2 table.
Use `method = "fisher"` to wrap `stats::fisher.test()` for 2 x 2 or larger
tables. Named Fisher options include `alternative`, `conf_int`, `conf_level`,
`workspace`, `simulate_p_value`, and `B`. The 2 x 2 estimate and confidence
interval describe the conditional odds ratio. All methods return observed
and expected counts; Fisher returns no chi-squared statistic or degrees
of freedom.

`meta(yi, vi)` fits common-effect and random-effects inverse-variance models.
The random-effects model offers DerSimonian--Laird, Hedges, Hunter--Schmidt,
Sidik--Jonkman, ML, REML, and Paule--Mandel tau-squared estimators, with
heterogeneity summaries and a prediction interval.

`nominal_assoc(x)` returns Phi, Pearson's contingency coefficient, and
Cramer's V as descriptive point estimates. Use `measure = "cramer-v"` to
select one measure. Phi is non-negative for all table sizes and can exceed
one for larger tables; Cramer's V is normalized between zero and one.

`or_homogeneity_test(x)` retains Zelen's exact test as its default.
Use `method = "breslow-day"` or `method = "woolf"` for asymptotic tests
of equal stratum-specific odds ratios. Breslow--Day supports Tarone's
adjustment through `correct = TRUE`. Woolf automatically adds 0.5 to all
cells across all strata if any cell is zero, matching DescTools.

## Development

The latest version of the package is under development at
[GitHub](https://github.com/ibist/ibist-R). If it is able to pass
the automated package checks, one may install it by

``` r
if (! require(remotes)) install.packages("remotes")
remotes::install_github("ibist/ibist-R", upgrade = "never")
```

The [Python sister package](https://github.com/ibist/ibist-py) follows the
[R and Python development principles](CROSS_LANGUAGE_DEVELOPMENT.md),
including shared statistical specifications, data preparation, and validation.
After regenerating R datasets, run `Rscript data-raw/export-python.R` from
this repository to refresh the portable Python data and metadata. The exporter
reads the prepared R objects; it requires jsonlite during development.

## License

[GNU General Public License](https://www.gnu.org/licenses/) (≥ 3)

