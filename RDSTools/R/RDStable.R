#' Estimating One and Two-Way Tables with Respondent Driven Sampling (RDS) Sample Data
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
#'    var.est = NULL,
#'    resample.n = NULL,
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
#' @param var.est Character string; Variance estimation method. Options include ‘naive’ that
#'    depends on the delta method and one of the six bootstrap types:
#'    ‘chain1’, ‘chain2’, ‘tree_uni1', ‘tree_uni2’, ‘tree_bi1’, and ‘tree_bi2’.
#'    When var.est is NULL, ‘naive’ is the default.
#' @param resample.n Numeric scalar; Specifies the number of resample iterations. If not specified
#'    and the var.est is one the six bootstrap types, the default number is 300.
#'    Note that resample.n is NULL when the variance estimation is not specified.
#' @param margins Numeric scalar; Required for 2-way table to calculate
#'   proportions based on (1) row totals, (2) column totals, (3) cell totals.
#'   By default cell totals are specified.
#'
#'@details
#'   In all bootstrap methods, versions 1 and 2 differ as version 1 sets the
#'   number of seeds in a given resample to be consistent with the number of
#'   seeds in the original sample (\eqn{s}), while version 2 sets the sample
#'   size of a given resample (\eqn{n_r}) to be equal to or greater than the
#'   original sample (\eqn{n_s}).
#'
#'   In the ‘tree_uni1’ method, \eqn{s} seeds are selected using Simple Random
#'   Sampling with Replacement (SRSWR) from all seeds. For each selected seed,
#'   this method (A) checks its recruit counts, (B) selects SRSWR of the
#'   recruits counts from all recruits identified in (A), and (C) for each
#'   sampled recruit, this method repeats Steps A and B. (D) Steps A, B, and C
#'   continue until reaching the last wave of each chain. In ‘tree_uni2’, instead
#'   of selecting \eqn{s} seeds, it selects one seed, performs Steps B and C
#'   for the selected seed. It compares the size of the resample (\eqn{n_r})
#'   and the original sample (\eqn{n_s}), and, if \eqn{n_r < n_s}, it continues
#'   the resampling process by drawing 1 seed, performs Steps B and C and
#'   checks \eqn{n_r} against \eqn{n_s}. If \eqn{n_r < n_s}, the process
#'   continues until the sample size of a given resample (\eqn{n_r}) is at
#'   least equal to the original sample size (\eqn{n_s}), i.e.,
#'   \eqn{n_r \ge n_s}.
#'
#'   ‘tree_bi1’ selects \eqn{s} nodes using SRSWR from anywhere in all
#'   recruitment chains as seeds. For each selected node, it (A) checks its
#'   connected nodes (i.e., both recruiters and recruits) and their count,
#'   (B) from all connected nodes identified in (A), performs SRSWR of the
#'   same node count. (C) For each selected node in (B), the method repeats
#'   steps A and B, but does not resample already resampled nodes. (D) Steps
#'   A, B, and C are repeated until reaching the end point of each chain. In
#'   ‘tree_bi2’, instead of \eqn{s} nodes, it selects 1 node using SRSWR from
#'   anywhere in all recruitment chains and repeats Steps B, C, and D until
#'   \eqn{n_r \ge n_s}.
#'
#'   ‘chain1’ selects \eqn{s} seeds using SRSWR from all seeds in the original
#'   sample and then, with all nodes in the chains created by each of the
#'   resampled seeds are retained. With ‘chain2’, 1 seed is sampled using SRSWR
#'   from all seeds in the original sample, and, with all nodes from the chain
#'   created by this seed are retained. It then compares \eqn{n_r} against
#'   \eqn{n_s}, and, if \eqn{n_r < n_s}, continues the resampling process by
#'   drawing 1 seed and its chains one by one until \eqn{n_r \ge n_s}.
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
#'       \item \code{var.est}: variance estimation method
#'       \item \code{weighted}: indicator of whether weighted analysis was used
#'       \item \code{n_Data}: total number of observations in the input data
#'       \item \code{n_Analysis}: number of observations used in the analysis
#'       \item \code{n_Iteration}: number of resampling iterations
#'         (only present when \code{var.est} is not \code{'naive'})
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
#'     \code{var.est} is not \code{'naive'}.
#'   }
#'
#'   \item{resample_estimates}{
#'     A data frame containing proportions computed for each
#'     resampling iteration. This component is returned only when
#'     \code{var.est} is not \code{'naive'}.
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
#'                 weight = 'DEGREE',
#'                 var.est = 'resample_chain1',
#'                 resample.n = 100)
#' out
#' }
#' @export



##################################### WRAPPER FUNCTION, COMBINES ALL TABLE FUNCTIONS #####
RDStable <- function(
   x,
   y = NULL,
   data,
   weight = NULL,
   var.est = NULL,
   resample.n = NULL,
   margins = NULL) {

  # Convert x and y to strings
  x_name <- deparse(substitute(x))
  y_name <- if (!missing(y)) deparse(substitute(y)) else NULL

  resample_methods <- c("chain1", "chain2", "tree_uni1",
                        "tree_uni2", "tree_bi1", "tree_bi2")

  if (!is.null(resample.n) && !any(var.est %in% resample_methods)) {
    stop("resample.n argument should only be applied when var.est is a bootstrap method.")
  }

  if (is.null(resample.n) && any(var.est %in% resample_methods)) {
    resample.n <- 300
  }

  if (missing(y)) {
    if (is.null(weight)) {
      if (var.est == "naive" || is.null(var.est)) {
        return(naive_unw_one_var_est(x = x_name, data = data))
      } else if (!is.null(var.est) && any(var.est %in% resample_methods)) {
        return(resample_wght_one_var_est(x = x_name, data = data, weight = NULL,
                                         var.est = var.est, resample.n = resample.n))
      }
    } else {
      if (var.est == "naive" || is.null(var.est)) {
        return(naive_wght_one_var_est(x = x_name, data = data, weight = weight))
      } else if (!is.null(var.est) && any(var.est %in% resample_methods)) {
        return(resample_wght_one_var_est(x = x_name, data = data, weight = weight,
                                         var.est = var.est, resample.n = resample.n))
      }
    }
  } else {
    if (is.null(margins)) {
      margins <- 3
    }

    if (is.null(weight)) {
      if (var.est == "naive" || is.null(var.est)) {
        return(naive_unw_two_var_est(x = x_name, y = y_name,
                                     data = data, margins = margins))
      } else if (!is.null(var.est) && any(var.est %in% resample_methods)) {
        return(resample_wght_two_var_est(x = x_name, y = y_name,
                                         data = data, weight = NULL,
                                         var.est = var.est, resample.n = resample.n, margins = margins))
      }
    } else {
      if (var.est == "naive" || is.null(var.est)) {
        return(naive_wght_two_var_est(x = x_name, y = y_name,
                                      data = data, weight = weight, margins = margins))
      } else if (!is.null(var.est) && any(var.est %in% resample_methods)) {
        return(resample_wght_two_var_est(x = x_name, y = y_name,
                                         data = data, weight = weight,
                                         var.est = var.est, resample.n = resample.n, margins = margins))
      }
    }
  }
}
###########################################################################################








































