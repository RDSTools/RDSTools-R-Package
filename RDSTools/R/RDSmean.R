#' Estimating Mean with Respondent Driven Sampling (RDS) Sample Data
#'
#' @description
#' This function calculates weighted or unweighted means for a continuous
#' variable. Standard errors are calculated using naive, Salganik bootstrap or
#' resampling approaches described below.
#'
#' @usage
#' RDSmean(
#'    x,
#'    data,
#'    weight = NULL,
#'    var.est = NULL,
#'    resample.n = NULL
#' )
#'
#' @param x Numeric vector; A variable of interest
#' @param data Data frame; The output from RDSdata
#' @param weight Numeric vector; Name for user specified weight variable for a
#'   weighted analysis. When set to NULL, the function performs an unweighted
#'   analysis.
#' @param var.est Character string; Variance estimation method. Options include ‘naive’ that
#'    depends on the delta method and one of the seven bootstrap types:
#'    ‘chain1’, ‘chain2’, ‘tree_uni1', ‘tree_uni2’, ‘tree_bi1’, ‘tree_bi2’,
#'    and ‘Salganik’. When var.est is NULL, ‘naive’ is the default.
#' @param resample.n Numeric scalar; Specifies the number of resample iterations. If not specified
#'    and the var.est is one the six bootstrap types, the default number is 300.
#'    Note that resample.n is NULL when the variance estimation is not specified.
#' @param na.rm Logical; If TRUE observations with missing values are removed from the oucome variable
#'    before computing the mean and SE. By default na.rm = F.
#'
#'@details
#'    In all bootstrap methods, versions 1 and 2 differ as version 1 sets the
#'    number of seeds in a given resample to be consistent with the number of
#'    seeds in the original sample (\eqn{s}), while version 2 sets the sample
#'    size of a given resample (\eqn{n_r}) to be equal to or greater than the
#'    original sample (\eqn{n_s}).
#'
#'    In the ‘tree_uni1’ method, \eqn{s} seeds are selected using Simple Random
#'    Sampling with Replacement (SRSWR) from all seeds. For each selected seed,
#'    this method (A) checks its recruit counts, (B) selects SRSWR of the
#'    recruits counts from all recruits identified in (A), and (C) for each
#'    sampled recruit, this method repeats Steps A and B. (D) Steps A, B, and C
#'    continue until reaching the last wave of each chain. In ‘tree_uni2’, instead
#'    of selecting \eqn{s} seeds, it selects one seed, performs Steps B and C
#'    for the selected seed. It compares the size of the resample (\eqn{n_r})
#'    and the original sample (\eqn{n_s}), and, if \eqn{n_r < n_s}, it continues
#'    the resampling process by drawing 1 seed, performs Steps B and C and
#'    checks \eqn{n_r} against \eqn{n_s}. If \eqn{n_r < n_s}, the process
#'    continues until the sample size of a given resample (\eqn{n_r}) is at
#'    least equal to the original sample size (\eqn{n_s}), i.e.,
#'    \eqn{n_r \ge n_s}.
#'
#'    ‘tree_bi1’ selects \eqn{s} nodes using SRSWR from anywhere in all
#'    recruitment chains as seeds. For each selected node, it (A) checks its
#'    connected nodes (i.e., both recruiters and recruits) and their count,
#'    (B) from all connected nodes identified in (A), performs SRSWR of the
#'    same node count. (C) For each selected node in (B), the method repeats
#'    steps A and B, but does not resample already resampled nodes. (D) Steps
#'    A, B, and C are repeated until reaching the end point of each chain. In
#'    ‘tree_bi2’, instead of \eqn{s} nodes, it selects 1 node using SRSWR from
#'    anywhere in all recruitment chains and repeats Steps B, C, and D until
#'    \eqn{n_r \ge n_s}.
#'
#'    ‘chain1’ selects \eqn{s} seeds using SRSWR from all seeds in the original
#'    sample and then, with all nodes in the chains created by each of the
#'    resampled seeds are retained. With ‘chain2’, 1 seed is sampled using SRSWR
#'    from all seeds in the original sample, and, with all nodes from the chain
#'    created by this seed are retained. It then compares \eqn{n_r} against
#'    \eqn{n_s}, and, if \eqn{n_r < n_s}, continues the resampling process by
#'    drawing 1 seed and its chains one by one until \eqn{n_r \ge n_s}.
#'
#'    If var.est = ‘Salganik’ and weight is not NULL, the function returns point
#'    estimates calculated with RDS-II estimator
#'    and standard error using Salganik's bootstrap.
#'    If var.est = 'Salganik' and weight is NULL, the point estimate
#'    is calculated using arithmetic mean.
#'
#'
#' @references
#' Salganik, M. J. (2006). Variance estimation, design effects, and sample size
#' calculations for respondent-driven sampling. \emph{Journal of Urban Health},
#' 83(1), 98-112. \doi{10.1007/s11524-006-9106-x}
#'
#' Volz, E., & Heckathorn, D. D. (2008). Probability based estimation theory for
#' respondent driven sampling. \emph{Journal of Official Statistics}, 24(1), 79-97.
#'
#'
#' @return A list with the following components:
#' \describe{
#'   \item{results}{
#'     A data frame containing weighted or unweighted point estimates
#'     along with their corresponding standard errors.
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
#'         (only present when \code{var.est} is not \code{‘naive’})
#'     }
#'   }
#'
#'   \item{resample_summary}{
#'     A data frame providing descriptive summaries of resampling-based
#'     estimates. This component is returned only when
#'     \code{var.est} is not \code{‘naive’}.
#'   }
#'
#'   \item{resample_estimates}{
#'     A data frame containing point estimates computed for each
#'     resampling iteration. This component is returned only when
#'     \code{var.est} is not \code{‘naive’}.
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
#'                     degree = "Degree",
#'                     zero_degree = 'mean',
#'                     NA_degree = 'mean')
#'
#' # Calculate RDSmean using data preprocessed by RDSData
#' out <- RDSmean(Age,
#'                rds_data,
#'                weight = NULL,
#'                var.est = 'chain1',
#'                resample.n = 100,
#'                na.rm = T)
#' out
#' }
#' @export



RDSmean  = function(
    x,
    data,
    weight = NULL,
    var.est = NULL,
    resample.n = NULL,
    na.rm = FALSE
) {

  resample_methods <- c("chain1", "chain2", "tree_uni1",
                        "tree_uni2", "tree_bi1", "tree_bi2")

  if (is.null(resample.n) && any(var.est %in% resample_methods)) {
    resample.n <- 300
  }

  if (!is.null(resample.n) && !any(var.est %in% resample_methods)) {
    stop("resample.n argument should only be applied when var.est is a bootstrap method.")
  }

  n_original <- nrow(data)

  x_name <- deparse(substitute(x))

  #################################### n_analysis ##############################
  if (na.rm) {
    n_analysis <- sum(!is.na(data[[x_name]]))
  } else {
    n_analysis <- nrow(data)
  }
  ##############################################################################

  ############################## Detect variable type ##########################
  if (is.character(data[[x_name]])) data[[x_name]] <- as.factor(data[[x_name]])
  is_categorical <- is.factor(data[[x_name]])
  ##############################################################################

  ###################### Transform weight (only for Salganik) #################
  if (!is.null(weight)) {
    data[["weight_inv"]] <- 1 / data[[weight]]
    weight_inv <- "weight_inv"
  } else {
    weight_inv <- NULL
  }
  ##############################################################################

  ########################### Helper: survey-based mean & SE ###################
  compute_survey_mean <- function(df, var, weight_formula, na.rm = FALSE) {
    sv.design <- survey::svydesign(ids = ~0, data = df, weights = weight_formula)
    res       <- survey::svymean(as.formula(paste0("~", var)), sv.design, na.rm = na.rm)
    c(coef(res), survey::SE(res))
  }
  ##############################################################################

  ########################### Helper: build results data frame #################
  build_results <- function(means, ses, x_name, is_categorical, data) {
    if (is_categorical) {
      levels_x <- levels(data[[x_name]])
      data.frame(
        Category   = levels_x,
        Mean = round(means, 3),
        SE         = round(ses,   3),
        row.names  = NULL
      )
    } else {
      data.frame(Mean = round(means, 3), SE = round(ses, 3), row.names = NULL)
    }
  }
  ##############################################################################

  ################################ 1. Naive / no var.est #######################
  if (var.est == "naive" || is.null(var.est)) {

    weight_formula <- if (is.null(weight)) ~1 else as.formula(paste0("~", weight))
    res     <- compute_survey_mean(data, x_name, weight_formula, na.rm = na.rm)
    n       <- length(res) / 2
    results <- build_results(res[1:n], res[(n+1):(2*n)], x_name, is_categorical, data)
  }

  ################## 2. Bootstrap / resample methods ###########################
  if (!is.null(resample.n) && any(var.est %in% resample_methods)) {

    boot.out <- RDSboot(respondent_id = data$ID, seed_id = data$S_ID,
                        seed = data$SEED, recruiter_id = data$R_ID,
                        type = var.est, resample.n = resample.n)

    boot.out  <- merge(data, boot.out, by = "ID")
    df_groups <- split(boot.out, boot.out$RESAMPLE.N)

    weight_formula <- if (is.null(weight)) ~1 else as.formula(paste0("~", weight))

    mean_est <- lapply(df_groups, function(group) {
      res <- compute_survey_mean(group, x_name, weight_formula, na.rm = na.rm)
      n   <- length(res) / 2
      if (is_categorical) res[1:n] else res[1]
    })

    mean_estimates <- do.call(rbind, mean_est)

    if (is_categorical) {
      levels_x             <- levels(data[[x_name]])
      colnames(mean_estimates) <- paste0("Mean (", levels_x, ")")
      se_wght              <- apply(mean_estimates, 2, function(col) sqrt(var(col)))
      mean_x               <- compute_survey_mean(data, x_name, weight_formula, na.rm = na.rm)
      n                    <- length(mean_x) / 2
      mean_x               <- mean_x[1:n]
    } else {
      colnames(mean_estimates) <- "Mean"
      se_wght  <- sqrt(var(mean_estimates[, 1]))
      mean_x   <- compute_survey_mean(data, x_name, weight_formula, na.rm = na.rm)[1]
    }

    results <- build_results(mean_x, se_wght, x_name, is_categorical, data)

    # Resample-size summary
    n.samples        <- as.data.frame(table(boot.out$RESAMPLE.N))$Freq
    resample_summary <- data.frame(
      Statistic = c("Min", "1st Qu", "Median", "3rd Qu", "Max", "Mean", "SD"),
      Values    = round(c(min(n.samples), quantile(n.samples, 0.25),
                          median(n.samples), quantile(n.samples, 0.75),
                          max(n.samples), mean(n.samples), sd(n.samples)), 1)
    )
  }

  #### 3. Salganik bootstrap (uses weight_inv, handles NAs internally) #########
  if (!is.null(var.est) && var.est == "Salganik") {

    data$R_ID <- ifelse(is.na(data$R_ID), 999, data$R_ID)

    if (is.null(weight)) {
      data$ntw_size <- 1L
      rds.df        <- RDS::as.rds.data.frame(data, id = "ID", recruiter.id = "R_ID",
                                              network.size = "ntw_size", max.coupons = 3)
      results_rds   <- RDS::RDS.bootstrap.intervals(rds.df, outcome.variable = x_name,
                                                    weight.type = "Arithmetic Mean",
                                                    uncertainty = "Salganik")
    } else {
      rds.df      <- RDS::as.rds.data.frame(data, id = "ID", recruiter.id = "R_ID",
                                            network.size = weight_inv,
                                            max.coupons = 3)
      results_rds <- RDS::RDS.bootstrap.intervals(rds.df, outcome.variable = x_name,
                                                  weight.type = "RDS-II",
                                                  uncertainty = "Salganik")
    }

    if (is.numeric(data[[x_name]]) | is.integer(data[[x_name]])) {
      mean_x  <- round(results_rds$estimate,    3)
      se      <- round(results_rds$interval[5], 3)
    } else {
      k       <- length(table(data[[x_name]]))
      mean_x  <- round(results_rds$estimate,    3)
      se      <- round(results_rds$interval[((k + k*3) + 1):((k + k*3) + k)], 3)
    }
    results <- build_results(mean_x, se, x_name, is_categorical, data)
  }
  ############################# Additional info ################################
  weight_status <- if (is.null(weight)) "Not weighted" else "Weighted"
  var.est_label <- if (is.null(var.est)) "naive" else var.est

  if (any(var.est_label %in% resample_methods)) {
    additional_info <- data.frame(
      Metric = c("SE Method", "Weight", "n_original", "n_analysis", "n_iterations"),
      Value  = c(var.est_label, weight_status, n_original, n_analysis, resample.n)
    )
  } else {
    additional_info <- data.frame(
      Metric = c("SE Method", "Weight", "n_original", "n_analysis"),
      Value  = c(var.est_label, weight_status, n_original, n_analysis)
    )
  }

  ############################### Organise output ##############################
  if (any(var.est_label %in% resample_methods)) {
    out <- list(
      results            = results,
      additional_info    = additional_info,
      resample_summary   = resample_summary,
      resample_estimates = mean_estimates
    )
  } else {
    out <- list(
      results         = results,
      additional_info = additional_info
    )
  }

  class(out) <- "RDSmean.out"
  print(out)
  invisible(out)
}
