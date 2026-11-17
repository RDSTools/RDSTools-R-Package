#' Estimating One and Two-Way Contingency Tables with Respondent Driven Sampling (RDS) Sample Data
#'
#' @description
#' This function constructs a 1-way table by specifying a categorical variable
#' for x argument only. Two-way tables are constructed by specifying two
#' categorical variables for x and y arguments. Standard errors of proportions
#' are calculated using naive or resampling approaches described below.
#'
#' @usage
#' RDStable(
#'    x,
#'    y = NULL,
#'    data,
#'    weight = NULL,
#'    var_est = NULL,
#'    boot_n = NULL,
#'    margins = NULL
#'   )
#'
#' @param x Column name; For a 1-way table, specify one categorical variable.
#'   By default the function returns a 1-way table.
#' @param y Column name; Optional, for 2-way tables specify the second
#'   categorical variable of interest.
#' @param data Data frame; The output from RDSdata
#' @param weight Numeric vector; Name for user specified weight variable for a
#'   weighted analysis. When set to NULL, the function performs an unweighted
#'   analysis.
#' @param var_est Character string; Variance estimation method. Options include ‘naive’ that
#'   depends on the delta method and one of the three bootstrap types:
#'   ‘tree_uni', ‘tree_bi’, and ‘chain’.
#'   When var_est is NULL, the function uses ‘naive’ as the default.
#' @param boot_n Numeric scalar; Specifies the number of bootstrap resamples. If not specified
#'   and the var_est is one the bootstrap types, the default number is 300.
#'   Note that boot_n is inapplicable when var_est not specified.
#' @param margins Numeric scalar; Required for 2-way table to calculate
#'   proportions based on (1) row totals (i.e., row percent), (2) column totals, (3) cell totals.
#'   When margins is NULL, the function uses 3 (i.e., cell percent).
#'
#'@details
#'   In the ‘tree_uni’ method, \eqn{s} seeds are selected using Simple Random
#'   Sampling with Replacement (SRSWR) from all seeds. For each selected seed,
#'   this method (A) checks its recruit counts, (B) selects SRSWR of the
#'   recruits counts from all recruits identified in Step A, and
#'   (C) this method repeats Steps A and B for each sampled recruit in Step B. (D) Steps A, B, and C
#'   continue until reaching the last wave of each chain.
#'
#'   ‘tree_bi’ selects \eqn{s} nodes using SRSWR from anywhere in all
#'   recruitment chains as seeds. For each selected node, it (A) checks its
#'   connected nodes (i.e., both recruiters and recruits) and their count, (B) selects SRSWR of the
#'   same node count from all connected nodes identified in Step A, and (C) the method repeats
#'   Steps A and B for each selected node in Step B, but does not resample already resampled nodes.
#'   (D) Steps A, B, and C are repeated until reaching the end point of each chain (i.e., either the seed or the recruits of the last wave).
#'
#'   ‘chain’ selects \eqn{s} seeds using SRSWR from all seeds in the original
#'   sample, and then retains all nodes in the chains created by each of the
#'   resampled seeds.
#'
#' @return A list with the following components:
#' \describe{
#'   \item{formula}{
#'     Formula specifying the variable(s) used for the estimation.
#'   }
#'
#'   \item{results}{
#'     A list containing:
#'     \itemize{
#'       \item \code{prop_table}: weighted or unweighted proportions
#'       \item \code{se_table}: corresponding standard errors
#'     }
#'   }
#'
#'   \item{additional_info}{
#'     A data frame summarizing model estimation settings, including:
#'     \itemize{
#'       \item \code{var_est}: variance estimation method
#'       \item \code{weighted}: indicator of whether weighted analysis was used
#'       \item \code{Data_n}: total number of observations in the input data
#'       \item \code{Analysis_n}: number of observations used in the analysis
#'       \item \code{Iteration_n}: number of resampling iterations
#'         (only present when \code{var_est} is not \code{'naive'})
#'     }
#'   }
#'
#'   \item{n_by_group}{
#'     A data frame showing the number of observations by group.
#'   }
#'
#'   \item{resample_summary}{
#'     A data frame providing descriptive summaries of resampling-based
#'     estimates. This component is returned only when
#'     \code{var_est} is not \code{'naive'}.
#'   }
#'
#'   \item{resample_estimates}{
#'     A data frame containing proportions computed for each
#'     resampling iteration. This component is returned only when
#'     \code{var_est} is not \code{'naive'}.
#'   }
#' }
#'
#' @examples
#' \dontrun{
#' data('RDSToolsToyData')
#'
#' # Preprocess data with RDSdata function
#' rds_data <- RDSdata(data = RDSToolsToyData,
#'                     unique_id = "ID",
#'                     redeemed_coupon = "CouponR",
#'                     issued_coupon = c("Coupon1",
#'                                       "Coupon2",
#'                                       "Coupon3"),
#'                     degree = "Degree")
#'
#' # Calculate RDStable using data preprocessed by RDSData
#' out <- RDStable(x = Sex,
#'                 data = data,
#'                 weight = 'DEGREE_IMP',
#'                 var_est = 'chain',
#'                 boot_n = 100)
#' out
#' }
#' @export



##################################### WRAPPER FUNCTION, COMBINES ALL TABLE FUNCTIONS #####
RDStable <- function(
   x,
   y = NULL,
   data,
   weight = NULL,
   var_est = NULL,
   boot_n = NULL,
   margins = NULL) {

  # Convert x and y to strings
  x_name <- deparse(substitute(x))
  y_name <- if (!missing(y)) deparse(substitute(y)) else NULL

 # resample_methods <- c("chain1", "chain2", "tree_uni1",
  #                      "tree_uni2", "tree_bi1", "tree_bi2")
  resample_methods <- c("chain", "tree_uni", "tree_bi")

  if (!is.null(boot_n) && !any(var_est %in% resample_methods)) {
    stop("boot_n argument should only be applied when var_est is a bootstrap method.")
  }

  if (is.null(boot_n) && any(var_est %in% resample_methods)) {
    boot_n <- 300
  }

  if (missing(y)) {
    if (is.null(weight)) {
      if (var_est == "naive" || is.null(var_est)) {
        return(naive_unw_one_var_est(x = x_name, data = data))
      } else if (!is.null(var_est) && any(var_est %in% resample_methods)) {
        return(resample_wght_one_var_est(x = x_name, data = data, weight = NULL,
                                         var_est = var_est, boot_n = boot_n))
      }
    } else {
      if (var_est == "naive" || is.null(var_est)) {
        return(naive_wght_one_var_est(x = x_name, data = data, weight = weight))
      } else if (!is.null(var_est) && any(var_est %in% resample_methods)) {
        return(resample_wght_one_var_est(x = x_name, data = data, weight = weight,
                                         var_est = var_est, boot_n = boot_n))
      }
    }
  } else {
    if (is.null(margins)) {
      margins <- 3
    }

    if (is.null(weight)) {
      if (var_est == "naive" || is.null(var_est)) {
        return(naive_unw_two_var_est(x = x_name, y = y_name,
                                     data = data, margins = margins))
      } else if (!is.null(var_est) && any(var_est %in% resample_methods)) {
        return(resample_wght_two_var_est(x = x_name, y = y_name,
                                         data = data, weight = NULL,
                                         var_est = var_est, boot_n = boot_n, margins = margins))
      }
    } else {
      if (var_est == "naive" || is.null(var_est)) {
        return(naive_wght_two_var_est(x = x_name, y = y_name,
                                      data = data, weight = weight, margins = margins))
      } else if (!is.null(var_est) && any(var_est %in% resample_methods)) {
        return(resample_wght_two_var_est(x = x_name, y = y_name,
                                         data = data, weight = weight,
                                         var_est = var_est, boot_n = boot_n, margins = margins))
      }
    }
  }
}
###########################################################################################








































