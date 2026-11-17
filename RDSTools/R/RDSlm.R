#' Linear Regression Modeling with Respondent Driven Sampling (RDS) Sample Data
#'
#' @description
#' This function is equivalent to lm in the stats package with capabilities to
#' handle RDS data in model estimation. Standard errors of regression
#' coefficients are calculated using naive or resampling
#' approaches described below.
#'
#' @usage
#' RDSlm(
#'    formula,
#'    data,
#'    weight = NULL,
#'    var_est = NULL,
#'    boot_n = NULL,
#'    residual_boot = TRUE,
#'    scale_weight = TRUE
#'    )
#'
#' @param formula An object of class 'formula'; description of the model with
#'   dependent and independent variables. Note that the function performs
#'   linear regression when the dependent variable is numeric and logistic
#'   regression with binomial link function when the dependent variable is
#'   either character or factor.
#' @param data Data frame; The output from RDSdata
#' @param weight Numeric vector; Name for a user specified weight variable for a
#'   weighted analysis. When set to NULL, the function performs an unweighted
#'   analysis.
#' @param var_est Character string; Variance estimation method. Options include ‘naive’ that depends on the delta method
#'   and one of the three  bootstrap types:
#'   ‘tree_uni', ‘tree_bi’, and ‘chain’
#'   When var_est is NULL, the function uses ‘naive’ as the default.
#' @param boot_n Numeric scalar; Specifies the number of bootstrap resamples. If not specified
#'   and the var_est is one the bootstrap types, the default number is 300.
#'   Note that boot_n is inapplicable when var_est is not specified.
#' @param residual_boot Logical; If ‘TRUE’ residual bootstrap is used to estimate standard errors of model coefficients.
#'   Note that residual_boot can be specified only when var_est is specified with one of the three bootstrap types.
#' @param scale_weight Logical; if 'TRUE' and weight is specified, the function scales the weight as such that
#'   they sum up to the sample size. Note that when weights are used and var_est = 'naive' standard errors of the
#'   regression coefficients are calculated using the sandwich estimator (HC0), standard errors are calculated using bootstrapped
#'   estimates of regression coefficients.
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
#'     Formula specifying the model to be estimated.
#'   }
#'
#'   \item{results}{
#'     A data frame containing point estimates, standard errors, t-values,
#'     and p-values of regression coefficients.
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
#'   \item{model_fit}{
#'     A data frame containing model fit statistics specific to linear
#'     and logistic regression.
#'   }
#'
#'   \item{resample_summary}{
#'     A data frame providing descriptive summaries of resampling-based
#'     estimates. This component is returned only when
#'     \code{var_est} is not \code{'naive'}.
#'   }
#'
#'   \item{resample_estimates}{
#'     A data frame containing regression coefficients computed for each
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
#' # Run the model using data preprocessed by RDSdata
#' out <- RDSlm(data = rds_data,
#'              formula = Age~Sex,
#'              weight = 'DEGREE_IMP',
#'              var_est = 'chain',
#'              boot_n = 100,
#'              residual_boot = TRUE,
#'              scale_weight = TRUE)
#' out
#' }
#' @export



RDSlm <- function(
    formula,
    data,
    weight = NULL,
    var_est = NULL,
    boot_n = NULL,
    residual_boot = TRUE,
    scale_weight = TRUE
) {

  resample_methods <- c("chain", "tree_uni", "tree_bi")
  is_resample <- !is.null(var_est) && any(var_est %in% resample_methods)

  if(!is.null(var_est) && !(var_est == 'naive') && !any(var_est %in% resample_methods)){
    stop('Please specify one of the variance estimation methods: chain, tree_uni, tree_bi')
  }

  if (!is.null(boot_n) && !is_resample) {
    stop("boot_n argument should only be applied when var_est is a bootstrap method.")
  }

  # residual_boot only matters for resampling; ignore it for naive (the default)
  if (isTRUE(residual_boot) && !is_resample) {
    residual_boot <- FALSE
  }

  y_var <- all.vars(formula)[1]
  y_var <- data[[y_var]]

  if (!is.numeric(y_var)) {
    stop("RDSlm requires a numeric outcome. For a binary/categorical outcome use RDSglm.")
  }

  uy <- unique(y_var[!is.na(y_var)])
  if (length(uy) == 2 && all(uy %in% c(0, 1))) {
    warning("Outcome looks binary (0/1). RDSlm fits a linear probability model; use RDSglm for logistic regression.")
  }

  n_original <- nrow(data)
  df.num <- length(all.vars(formula)) - 1

  if (is.null(boot_n) && is_resample) {
    boot_n <- 300
  }

  if (!is.null(weight) && isTRUE(scale_weight)) {
    w <- data[[weight]]
    data[[weight]] <- w / mean(w, na.rm = TRUE)
  }

  ## ---------------- NAIVE ----------------
  if (is.null(var_est) || is.null(boot_n) || var_est == 'naive') {
    results <- lm_model(data = data, formula = formula, weight = weight)
    n_analysis <- nobs(results)
    point.est <- round(summary(results)$coefficients[, 1], 4)

    # HC0 labelling: naive (default) + weighted + scale_weight = TRUE
    robust_hc0 <- !is.null(weight) && isTRUE(scale_weight)

    if (!is.null(weight)) {
      # HC0 sandwich SEs for the weighted case
      V_hc0    <- vcovHC(results, type = "HC0") # sandwich::
      se       <- round(sqrt(diag(V_hc0)), 4)
      t_values <- round(point.est / se, 4)
      p_values <- round(2 * pt(-abs(t_values), df = df.residual(results)), 4)

      # Robust Wald F-statistic (consistent with HC0 SEs)
      rob_wald    <- lmtest::waldtest(results, vcov = V_hc0, test = "F") # lmtest::
      f_statistic <- round(rob_wald$F[2], 4)
      f_p_values  <- round(rob_wald$`Pr(>F)`[2], 4)
    } else {
      se       <- round(summary(results)$coefficients[, 2], 4)
      t_values <- round(summary(results)$coefficients[, 3], 4)
      p_values <- round(summary(results)$coefficients[, 4], 4)

      f_stat_full <- summary(results)$fstatistic
      f_statistic <- round(f_stat_full[1], 4)
      f_p_values  <- round(pf(f_stat_full[1], f_stat_full[2], f_stat_full[3], lower.tail = FALSE), 4)
    }

    residual_std_error <- round(summary(results)$sigma, 4)
    r_sq <- round(summary(results)$r.squared, 4)
    adj_r_sq <- round(summary(results)$adj.r.squared, 4)
    residual_df <- summary(results)$df[2]
    results <- cbind(point.est, se, t_values, p_values)
    colnames(results) <- c("Estimate", "Std.Error", "t_values", "p_values")

    additional_info <- generate_output("naive", n_analysis, n_original, n_iterations = NULL, weight = weight)

    model_fit <- data.frame(
      Metric = c("R²", "Adjusted R²", "F-statistic", "F p-value", "Residual Std Error", "Residual df"),
      Value = c(r_sq, adj_r_sq, f_statistic, f_p_values, residual_std_error, residual_df)
    )

    regression_results <- list(
      formula         = formula,
      results         = results,
      additional_info = additional_info,
      model_fit       = model_fit,
      robust_hc0      = robust_hc0
    )
    class(regression_results) <- "RDSlm.out"
    return(regression_results)
  }

  ## ---------------- RESAMPLE ----------------
  if (!is.null(var_est) && !is.null(boot_n)) {

    point_est_model <- lm_model(data = data, formula = formula, weight = weight)
    n_analysis      <- nobs(point_est_model)
    point.est       <- round(summary(point_est_model)$coef[, 1], 4)

    orig_summary       <- summary(point_est_model)
    r_sq               <- round(orig_summary$r.squared, 4)
    adj_r_sq           <- round(orig_summary$adj.r.squared, 4)
    f_statistic        <- round(orig_summary$fstatistic[1], 4)
    residual_std_error <- round(orig_summary$sigma, 4)
    residual_df        <- orig_summary$df[[2]]
    p_values_f         <- round(pf(orig_summary$fstatistic[1],
                                   orig_summary$fstatistic[2],
                                   orig_summary$fstatistic[3],
                                   lower.tail = FALSE), 4)

    boot.out <- RDSboot(respondent_id = data$ID, seed_id = data$S_ID,
                        seed = data$SEED, recruiter_id = data$R_ID,
                        type = var_est, boot_n = boot_n)

    boot.out <- merge(data, boot.out, by = 'ID')

    if (residual_boot) {
      # ---- Residual bootstrap ----
      data.complete            <- data[complete.cases(data[, all.vars(formula)]), ]
      e_original               <- residuals(point_est_model)
      data.complete$e_original <- e_original

      boot.complete <- boot.out[complete.cases(boot.out[, all.vars(formula)]), ]
      boot.complete <- merge(boot.complete, data.complete[, c('ID', 'e_original')], by = 'ID')
      df_groups     <- split(boot.complete, boot.complete$BOOT_N)

      resampled_stats <- lapply(df_groups, function(group) {
        tryCatch({
          X_boot <- model.matrix(formula[-2], data = group)

          X_aligned           <- matrix(0, nrow = nrow(X_boot), ncol = length(point.est))
          colnames(X_aligned) <- names(point.est)
          matched             <- intersect(colnames(X_boot), names(point.est))
          X_aligned[, matched] <- X_boot[, matched]

          group$y_star <- as.numeric(X_aligned %*% point.est) + group$e_original

          formula_star <- update(formula, y_star ~ .)
          refit        <- lm_model(data = group, formula = formula_star, weight = weight)

          coef_aligned          <- rep(NA, length(point.est))
          names(coef_aligned)   <- names(point.est)
          matched_coef          <- intersect(names(point.est), names(coef(refit)))
          coef_aligned[matched_coef] <- coef(refit)[matched_coef]
          coef_aligned

        }, error = function(e) NULL)
      })

    } else {
      # ---- Standard bootstrap ----
      df_groups <- split(boot.out, boot.out$BOOT_N)

      resampled_stats <- lapply(df_groups, function(group) {
        group <- group[complete.cases(group[, all.vars(formula)]), ]
        for(v in all.vars(formula)){
          if(is.factor(group[[v]])) group[[v]] <- droplevels(group[[v]])
        }
        tryCatch({
          model <- lm_model(group, formula = formula, weight = weight)
          model_summary <- summary(model)
          list(se = model_summary$coefficients[, 1])
        }, error = function(e) NULL)
      })
    }

    resampled_stats   <- Filter(Negate(is.null), resampled_stats)
    n_iterations_used <- length(resampled_stats)

    if (residual_boot) {
      resamples_est <- do.call(rbind, resampled_stats)
    } else {
      resamples_est <- do.call(rbind, lapply(resampled_stats, `[[`, "se"))
    }

    se       <- round(apply(resamples_est, 2, sd, na.rm = TRUE), 4)
    t_values <- round(point.est / se, 4)
    p_values <- round(2 * pt(-abs(t_values), df = residual_df), 4)

    results <- cbind(point.est, se, t_values, p_values)
    colnames(results) <- c("Estimate", "Std.Error", "t_values", "p_values")

    n_iterations_dropped <- boot_n - n_iterations_used
    additional_info <- generate_output(var_est, n_analysis, n_original, n_iterations_used, n_iterations_dropped, weight)
    n.samples       <- as.data.frame(table(boot.out$BOOT_N))
    summary_output  <- resamples_summary_out(n.samples)
    model_fit <- data.frame(
      Metric = c("R²", "Adjusted R²", "F-statistic", "F p-value", "Residual Std Error", "Residual df"),
      Value  = c(r_sq, adj_r_sq, f_statistic, p_values_f, residual_std_error, residual_df)
    )

    regression_results <- list(
      formula            = formula,
      results            = results,
      additional_info    = additional_info,
      model_fit          = model_fit,
      resample_summary   = summary_output,
      resample_estimates = resamples_est,
      robust_hc0         = FALSE
    )
    class(regression_results) <- "RDSlm.out"
    return(regression_results)
  }
}
