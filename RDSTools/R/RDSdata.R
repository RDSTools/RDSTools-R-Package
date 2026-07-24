#' Processing respondent-driven sampling data (RDS).
#'
#' @description
#' This function processes RDS survey data by reconstructing
#' recruitment chains, calculating wave numbers, identifying seeds, and imputing
#' missing degree values. It tracks how participants recruited one another through
#' coupon redemption. Use `RDSdata` before applying any estimation or plotting
#' functions from the RDSTools package.
#'
#' @usage
#' RDSdata(
#'    data,
#'    unique_id,
#'    redeemed_coupon,
#'    issued_coupons,
#'    degree,
#'    zero_degree = "hotdeck",
#'    NA_degree = "hotdeck"
#'    )
#'
#' @param data Data frame; Should contain an ID variable for the sample case,
#'   corresponding redeemed coupon code, and issued coupon code
#' @param unique_id Character vector; respondent ID
#' @param redeemed_coupon Character vector; Coupon code redeemed by respondents
#'   when participating in the study
#' @param issued_coupon Character vector; A set of coupon codes issued to
#'   respondents (i.e., coupons given to respondents to recruit their peers).
#'   If multiple coupons are issued, list all coupon code variables.
#' @param degree Numeric vector; Degree (i.e., network size) reported by
#'   respondents
#' @param zero_degree Character; Used to set the method for handling zero values
#'   in the 'degree' variable. Three available methods are: mean imputation,
#'   median imputation, and hotdeck imputation. The default is hotdeck.
#' @param NA_degree Character; Used to set the method for handling missing
#'   values in the 'degree' variable. Three available methods are: ‘mean’
#'   imputation, ‘median’ imputation, and ‘hotdeck’ imputation. The default is
#'   hotdeck.
#'
#' @return A data frame with all original variables, some renamed, and new
#'   RDS-related information:
#'   \describe{
#'   \item{ID}{Character vector; Renamed unique_id}
#'   \item{R_CP}{Character vector; Renamed redeemed coupon ID}
#'   \item{T_CP1 - T_CPn}{Character vector(s); Renamed issued_coupon}
#'   \item{WAVE}{Numeric vector; Indicates which round the node was introduced
#'     into the study, and the value of Seed is 0.}
#'   \item{S_ID}{Character vector; Indicates the ID of the seed corresponding
#'     to the node. For seeds, the value is the same as the value of ID.}
#'   \item{R_ID}{Character vector; Indicates the ID of the recruiter node. For
#'     seeds, the value is NA because there is no recruiter for seeds among
#'     respondents.}
#'   \item{SEED}{Numeric vector; Indicator of the node is seed or not noted
#'     with values 1 and 0.}
#'   \item{CP_ISSUED}{Numeric; The count of issued coupons to the respondent.}
#'   \item{CP_USED}{Numeric; The count of used coupons (i.e., coupons redeemed
#'     by the recruits) among the issued to the respondent.}
#'   \item{DEGREE_IMP}{Numeric vector; Degree variable with 0 or missing values
#'     treated.}
#'     }
#'
#' @examples
#'  \dontrun{
#' # for preprocessing use RDSToolsToyData
#' data('RDSToolsToyData')
#'
#' rds_data <- RDSdata(data = RDSToolsToyData,
#'                     unique_id = "ID",
#'                     redeemed_coupon = "CouponR",
#'                     issued_coupon = c("Coupon1",
#'                                       "Coupon2",
#'                                       "Coupon3"),
#'                     degree = "Degree")
#' rds_data
#'}
#' @export


RDSdata <- function(data, unique_id, redeemed_coupon, issued_coupons, degree,
                    zero_degree = "hotdeck", NA_degree = "hotdeck")
{
  Warning_Function_ID_missing_data <- function(unique_id, data) {
    if (any(is.na(data[[unique_id]]))) {
      stop("Function operation has been interrupted.\n         Please make sure there are no missing values in ",
           unique_id, " before trying again.")
    }
  }
  Warning_Function_ID_missing_data(unique_id, data)

  # We moved this here, before subsetting, solves the issue if ID==RESPONDENT ID AND ISSUED_COUPON==RESPONDENT ID
  if (unique_id == redeemed_coupon) {
    unique_id <- "ID_NEW"
    data[[unique_id]] <- data[[redeemed_coupon]]
  }

  df <- data[, c(unique_id, redeemed_coupon, issued_coupons, degree)]
  df <- data.frame(lapply(df, as.character), stringsAsFactors = FALSE)
  df[df == ""] <- NA

  issued_coupons_new <- paste0("T_CP", 1:length(issued_coupons))
  names(df) <- c("ID", "R_CP", issued_coupons_new, "DEGREE")

  # we get_recruiter_ID to find FIRST match only
  get_recruiter_ID <- function(df) {
    id <- df$ID
    rc <- replace(df$R_CP, is.na(df$R_CP), "")

    # Get only coupons columns (exclude DEGREE)
    tc_cols <- names(df)[grepl("^T_CP", names(df))]
    tcs <- df[, tc_cols, drop = FALSE]

    # Find first matching recruiter across all ticket columns
    rid <- rep(NA_character_, length(rc))

    for (j in seq_along(tc_cols)) {
      tc <- tcs[[j]]
      matches <- match(rc, tc)
      # Update only if we haven't found a match yet and rc is not empty
      need_match <- is.na(rid) & rc != ""
      if (any(need_match, na.rm = TRUE)) {
        rid[need_match] <- id[matches[need_match]]
      }
    }

    return(rid)
  }

  holder <- df
  df_recruiter <- data.frame(R_ID0 = df$ID, stringsAsFactors = FALSE)
  i <- 0
  max_iterations <- nrow(df) + 10  # Safety limit

  # while loop with safety check
  while (!all(is.na(df_recruiter[[paste0("R_ID", i)]])) && i < max_iterations) {
    rid <- get_recruiter_ID(holder)

    holder <- data.frame(ID = rid, stringsAsFactors = FALSE)
    holder$RowOrder <- seq_along(holder$ID)

    # Use match for speed improvement
    match_idx <- match(holder$ID, df$ID)
    holder_temp <- df[match_idx, , drop = FALSE]
    holder_temp$ID <- holder$ID
    holder_temp$RowOrder <- holder$RowOrder
    holder <- holder_temp[order(holder_temp$RowOrder), ]
    holder$RowOrder <- NULL

    i <- i + 1
    df_recruiter[[paste0("R_ID", i)]] <- rid

    # Break if all NA
    if (all(is.na(rid))) {
      break
    }
  }

  if (i >= max_iterations) {
    warning("Maximum iterations reached. Check your data.")
  }

  df$WAVE <- apply(df_recruiter, 2, function(c) as.numeric(!is.na(c)))
  df$WAVE <- rowSums(df$WAVE) - 1

  # Original S_ID logic (finds the seed person)
  df$S_ID <- mapply(function(i, j) {
    col_idx <- j + 1
    if (col_idx <= ncol(df_recruiter)) {
      df_recruiter[i, col_idx]
    } else {
      NA_character_
    }
  }, 1:nrow(df_recruiter), df$WAVE)

  df$R_ID <- df_recruiter[["R_ID1"]]
  df$SEED <- ifelse(is.na(df$R_ID), 1, 0)

  # CP_ISSUED calculation
  df$CP_ISSUED <- rowSums(!is.na(df[issued_coupons_new]))

  # CP_USED with match instead of aggregate + merge
  cu <- as.data.frame(table(df$R_ID[!is.na(df$R_ID)]), stringsAsFactors = FALSE)
  names(cu) <- c("ID", "CP_USED")

  match_idx <- match(df$ID, cu$ID)
  df$CP_USED <- ifelse(is.na(match_idx), 0, cu$CP_USED[match_idx])

  # Degree imputation
  df$DEGREE <- as.numeric(df$DEGREE)
  selected_rows <- df[df$DEGREE != 0 & !is.na(df$DEGREE), ]
  zero_row <- df[df$DEGREE == 0 & !is.na(df$DEGREE), ]
  NA_row <- df[is.na(df$DEGREE), ]

  if (nrow(NA_row) != 0) {
    if (NA_degree == "hotdeck") {
      # nrow(NA_row)
      NA_row$DEGREE <- sample(selected_rows$DEGREE, nrow(NA_row), replace = TRUE)
    } else if (NA_degree == "mean") {
      NA_row$DEGREE <- mean(selected_rows$DEGREE)
    } else if (NA_degree == "median") {
      NA_row$DEGREE <- median(selected_rows$DEGREE)
    } else {
      stop("Invalid NA_degree value.")
    }
  }

  if (nrow(zero_row) != 0) {
    if (zero_degree == "hotdeck") {
      # nrow(zero_row)
      zero_row$DEGREE <- sample(selected_rows$DEGREE, nrow(zero_row), replace = TRUE)
    } else if (zero_degree == "mean") {
      zero_row$DEGREE <- mean(selected_rows$DEGREE)
    } else if (zero_degree == "median") {
      zero_row$DEGREE <- median(selected_rows$DEGREE)
    } else {
      stop("Invalid zero_degree value.")
    }
  }

  # Only update if there are rows to update
  if (nrow(zero_row) > 0 || nrow(NA_row) > 0) {
    df_sub <- rbind(zero_row, NA_row)
    # Vectorized update using match
    match_idx <- match(df_sub$ID, df$ID)
    df$DEGREE[match_idx] <- df_sub$DEGREE
  }

  df$WEIGHT <- 1/df$DEGREE
  df$DEGREE_IMP <- as.numeric(df$DEGREE)
  df$WEIGHT <- as.numeric(df$WEIGHT)

  # Here we add back original columns properly
  original_cols <- setdiff(names(data), unique_id)
  if (length(original_cols) > 0) {
    # Match to preserve order
    match_idx <- match(df$ID, data[[unique_id]])
    df <- cbind(df, data[match_idx, original_cols, drop = FALSE])
  }

  df$DEGREE <- NULL
  df$WEIGHT <- NULL

  return(df)
}



