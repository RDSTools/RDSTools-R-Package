#' RDSToolsToyData
#'
#' A fictitious toy dataset to be used to illustrate examples for functions in RDSTools package.
#'
#' @format A data frame with 251 rows and 13 columns as follows:
#' \describe{
#'   \item{ID}{Unique identifier for each respondent}
#'   \item{CouponR}{Character vector; The code of coupon respondents redeemed to participate in a study; Note that, for seeds, CouponR should be missing.}
#'   \item{Date}{Character vector; The date of data collection}
#'   \item{Age}{Numeric vector; Respondent's age}
#'   \item{Sex}{Character vector; Respondent's sex}
#'   \item{Race}{Numeric vector; Respondent's race (1=White, 2=Black, 3=Other)}
#'   \item{Outcome}{Numeric vector; An outcome of training program.}
#'   \item{Degree}{Numeric vector; Self reported degree size}
#'   \item{Coupon1}{Character vector; The code of the first coupon issued to respondents to recruit the peers; if no coupon was issues, this will be missing.}
#'   \item{Coupon2}{Character vector; The code of the second coupon issued to respondents to recruit the peers; if less than 2 coupons were issued, this will be missing.}
#'   \item{Coupon3}{Character vector; The code of the third coupon issued to respondents to recruit the peers; if less than 3 coupons were issued, this will be missing.}
#'   \item{Latitude}{Character vector; Latitude of the respondent's location}
#'   \item{Longitude}{Character vector; Longitude of the respondent's location}
#' }
#'
#' @source
#' Fictitious data
#'
#' @examples
#' data(RDSToolsToyData)
#' head(RDSToolsToyData)
#'
'RDSToolsToyData'
