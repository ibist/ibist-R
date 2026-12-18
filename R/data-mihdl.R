#' HDL Cholesterol and Event Counts by Gender
#'
#' Aggregated data on event counts and person-years by HDL
#' cholesterol category and gender. Suitable for Poisson rate
#' modeling and incidence rate comparisons.
#'
#' @format A data frame with 24 rows and 4 variables:
#' \describe{
#'   \item{hdl}{HDL cholesterol category (mmol/L): 1 = <1.00, 2 = 1.00--1.14,
#'     3 = 1.15--1.29, 4 = 1.30--1.44, 5 = 1.45--1.59, 6 = 1.60--1.74,
#'     7 = 1.75--1.89, 8 = 1.90--2.04, 9 = 2.05--2.19,
#'     10 = 2.20--2.34, 11 = 2.35--2.49, and 12 = >=2.50.}
#'   \item{gender}{Gender factor with levels Women and Men; Women is the
#'     reference level.}
#'   \item{cases}{Number of events}
#'   \item{pyears}{Person-years at risk}
#' }
#'
#' @details
#' The dataset provides grouped count data for modeling rates
#' using Poisson regression with an offset for log person-years. The gender
#' factor is ordered with Women first, so Women is the reference level in
#' treatment contrasts.
#'
#' @examples
#' utils::data(mihdl)
#' fit <- stats::glm(cases ~ factor(hdl) + gender,
#'            offset = log(pyears),
#'            family = stats::poisson(),
#'            data = mihdl)
#' summary(fit)
"mihdl"
