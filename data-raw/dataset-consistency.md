# Dataset Consistency Review

This note records the initial review of datasets in the `ibist` package against
the linked book manuscript.

## Summary

The package currently includes seven teaching datasets:

- `asah`: Paired observer ratings for three aneurysmal subarachnoid hemorrhage
  grading scales, reconstructed from published cross-tabulations.
- `depress`: Depression, insomnia, and stress dataset.
- `fluorosis`: Dental fluorosis grouped count data.
- `midbp`: Diastolic blood pressure and myocardial infarction rate data.
- `mihdl`: HDL cholesterol and myocardial infarction rate data.
- `nrs`: Non-restorative sleep cohort data.
- `rds`: Neonatal respiratory distress syndrome grouped count data.

## Findings

### `midbp`

The package data now match the book's 16-row `midbp.csv` with DBP categories
1--8. The manuscript defines the categories as:

- 1 = <70 mmHg
- 2 = 70--74 mmHg
- 3 = 75--79 mmHg
- 4 = 80--84 mmHg
- 5 = 85--89 mmHg
- 6 = 90--94 mmHg
- 7 = 95--99 mmHg
- 8 = >=100 mmHg

The `gender` factor now uses Women as its reference level, consistent with the
chapter analyses.

### `fluorosis`

The package data match the book's `amoxfluor.csv` after standardizing column
names to lowercase. The package documentation reports the correct total of 308
subjects. The book statement that the `om == 0` subset contains 178 subjects is
consistent with the package data.

### `mihdl`

The package data match the book's `mihdl.csv`. The book's high HDL-C example
uses the values from HDL category 11:

- men: 9 cases over 1817.6 person-years
- women: 12 cases over 7496.3 person-years

The help page now gives the cutpoints for all 12 HDL categories and identifies
Women as the reference level for gender.

### `depress`

The package data omit `IEStert`, which was redundant with `IESgrp`. The help
page describes gender coding and reproduces the paper's analytic sample by
excluding `IESgrp == 1`.

### `nrs`

The package provides the six core variables used in the book. The old raw CSV has
additional derived variables such as age group and exercise/physical-activity
classification. The book derives these within Rnw chunks, which is reasonable
for teaching.

### `rds`

The package documentation still says the exact source is to be specified. This
should be resolved before CRAN submission if the original source can be
identified.

### `asah`

The long-format package data are expanded from Table 3 of Degen et al. (2011),
which reports paired observer ratings for the WFNS, Hunt and Hess, and PAASH
scales. Generated row numbers are not participant identifiers, and the
aggregate source does not preserve cross-scale links. In the book's Table 6.9,
the HH and PAASH cell counts match the article, but several displayed margins
were incorrect; those margins have been corrected to agree with the cell counts
and published table.

## Recommended Order

1. Replace manuscript Rnw `read.csv("midbp.csv")` and `read.csv("amoxfluor.csv")`
   calls with `ibist::midbp` and `ibist::fluorosis` when updating the book.
2. Identify and document the original source for `rds`.
