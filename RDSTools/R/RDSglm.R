#' Logistic Regression Modeling with Respondent Driven Sampling (RDS) Sample Data
#'
#' @description
#' This function is equivalent to glm in the stats package with capabilities to
#' handle RDS data in model estimation. Standard errors of regression
#' coefficients are calculated using naive or resampling
#' approaches described below.
#'
#' @usage
#' RDSglm(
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
#'    dependent and independent variables. Note that the function performs logistic
#'    regression with binomial link function when the dependent variable is
#'    either binary numeric or factor. Character dependent variables are not supported.
#' @param data Data frame; The output from RDSdata
#' @param weight Numeric vector; Name for a user specified weight variable for a
#'    weighted analysis. When set to NULL, the function performs an unweighted
#'    analysis.
#' @param var_est Character string; Variance estimation method. Options include ‘naive’ that depends on the delta method
#'    and one of the three bootstrap types: ‘tree_uni', ‘tree_bi’, and ‘chain’.
#'    When var_est is NULL, the function uses ‘naive’ as the default.
#' @param boot_n Numeric scalar; Specifies the number of bootstrap resamples. If not specified
#'    and the var_est is one the bootstrap types, the default number is 300.
#'    Note that boot_n is inapplicable when var_est  is not specified.
#' @param residual_boot Logical; If ‘TRUE’, residual bootstrap is used to estimate standard errors of model coefficients.
#'    Note that residual_boot can be specified only when var_est is specified with one of the three  bootstrap types.
#' @param scale_weight Logical; if 'TRUE' and weight is specified, the function scales the weight as such that
#'    they sum up to the sample size. Note that when weights are used and var_est = 'naive' standard errors of the
#'    regression coefficients are calculated using the sandwich estimator (HC0), standard errors are calculated using bootstrapped
#'    estimates of regression coefficients.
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
#' rds_data$Sex <- as.factor(rds_data$Sex)
#' out <- RDSglm(data = rds_data,
#'              formula = Sex~Age,
#'              weight = 'DEGREE_IMP',
#'              var_est = 'chain',
#'              boot_n = 100,
#'              residual_boot = TRUE,
#'              scale_weight = TRUE)
#' out
#' }
#' @export




RDSglm <- function(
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

  if (is.character(y_var)) {
    stop("Character outcome detected. Recode the outcome to a factor or a binary numeric (0/1).")
  }

  # Validate the outcome is binary: factor with 2 levels, or numeric 0/1
  if (is.factor(y_var)) {
    if (length(levels(y_var)) > 2) {
      stop("The dependent variable cannot have more than 2 categories.")
    }
  } else if (is.numeric(y_var)) {
    uy <- unique(y_var[!is.na(y_var)])
    if (!(length(uy) == 2 && all(uy %in% c(0, 1)))) {
      stop("RDSglm requires a binary outcome: a 2-level factor or a numeric coded 0/1. For a continuous outcome use RDSlm.")
    }
  } else {
    stop("RDSglm requires a binary outcome: a 2-level factor or a numeric coded 0/1.")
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
    results <- glm_model(data = data, formula = formula, weight = weight)
    n_analysis <- nobs(results)
    point.est <- round(summary(results)$coefficients[, 1], 4)

    # HC0 labelling: naive (default) + weighted + scale_weight = TRUE
    robust_hc0 <- !is.null(weight) && isTRUE(scale_weight)

    if (!is.null(weight)) {
      # HC0 sandwich SEs for the weighted case
      V_hc0   <- vcovHC(results, type = "HC0") # sandwich::
      se      <- round(sqrt(diag(V_hc0)), 4)
      z_value <- round(point.est / se, 4)
      p_value <- round(2 * (1 - pnorm(abs(z_value))), 4)
    } else {
      se      <- round(summary(results)$coefficients[, 2], 4)
      z_value <- round(summary(results)$coefficients[, 3], 4)
      p_value <- round(summary(results)$coefficients[, 4], 4)
    }

    residual_deviance <- round(results$deviance, 4)
    null_deviance <- round(results$null.deviance, 4)
    residual_deviance_df <- round(results$df.residual, 4)
    null_deviance_df <- round(results$df.null, 4)
    aic <- round(AIC(results), 4)

    results <- cbind(point.est, se, z_value, p_value)
    colnames(results) <- c("Estimate", "Std.Error", "z_value", "p_value")

    additional_info <- generate_output("naive", n_analysis, n_original, n_iterations = NULL, weight = weight)

    model_fit <- data.frame(
      Metric = c("Residual Deviance", "Residual Deviance df", "Null Deviance", "Null Deviance df", "AIC"),
      Value = c(residual_deviance, residual_deviance_df, null_deviance, null_deviance_df, aic)
    )

    regression_results <- list(
      formula         = formula,
      results         = results,
      additional_info = additional_info,
      model_fit       = model_fit,
      robust_hc0      = robust_hc0
    )
    class(regression_results) <- "RDSglm.out"
    return(regression_results)
  }

  ## ---------------- RESAMPLE ----------------
  if (!is.null(var_est) && !is.null(boot_n)) {
    point_est_model <- glm_model(data = data, formula = formula, weight = weight)
    n_analysis <- nobs(point_est_model)
    point.est  <- round(summary(point_est_model)$coef[, 1], 4)

    residual_deviance    <- round(point_est_model$deviance, 4)
    residual_deviance_df <- round(point_est_model$df.residual, 4)
    null_deviance        <- round(point_est_model$null.deviance, 4)
    null_deviance_df     <- round(point_est_model$df.null, 4)
    aic                  <- round(AIC(point_est_model), 4)

    boot.out <- RDSboot(respondent_id = data$ID, seed_id = data$S_ID,
                        seed = data$SEED, recruiter_id = data$R_ID,
                        type = var_est, boot_n = boot_n)

    boot.out <- merge(data, boot.out, by = 'ID')

    if (residual_boot) {

      # --- Parametric bootstrap for logistic regression ---
      coef.full <- coef(point_est_model) # extract the coefficients
      y.name    <- all.vars(formula)[1] # extract the variable names

      data.complete <- data[complete.cases(data[, all.vars(formula)]), ] # use complete cases

      boot.complete <- boot.out[complete.cases(boot.out[, all.vars(formula)]), ] # use complete cases boot data
      df_groups     <- split(boot.complete, boot.complete$BOOT_N) # split into datasets

      resampled_stats <- lapply(df_groups, function(group) { # for each dataset
        for(v in all.vars(formula)){
          if(is.factor(group[[v]])) group[[v]] <- droplevels(group[[v]]) # drop empty factor levels (if needed)
        }                                                                # this is a safeguard for multi-categorical variables
        # with high NAs
        tryCatch({
          X_boot <- model.matrix(formula[-2], data = group) # intercept column plus dummy-coded predictors
          X_aligned            <- matrix(0, nrow = nrow(X_boot), ncol = length(coef.full)) # matrix with 0s
          colnames(X_aligned)  <- names(coef.full) # assign colnames from the original model
          matched              <- intersect(colnames(X_boot), names(coef.full)) # only columns in the original model
          X_aligned[, matched] <- X_boot[, matched] # assigning columns from the previous line

          eta   <- as.numeric(X_aligned %*% coef.full) # linear predictor
          p_hat <- exp(eta) / (1 + exp(eta)) # fitted probs

          group[[y.name]] <- rbinom(length(p_hat), size = 1, prob = p_hat) # sample from the binomial distr

          refit <- glm_model(data = group, formula = formula, weight = weight) # refit with the new y variable

          ## this chunk produces regression results for each bootstrap sample
          coef_aligned        <- rep(NA, length(coef.full))
          names(coef_aligned) <- names(coef.full)
          matched_coef        <- intersect(names(coef.full), names(coef(refit)))
          coef_aligned[matched_coef] <- coef(refit)[matched_coef]
          list(estimate = coef_aligned)

        }, error = function(e) NULL)
      })

    } else {
      # ---- Standard case bootstrap ----
      df_groups <- split(boot.out, boot.out$BOOT_N)

      resampled_stats <- lapply(df_groups, function(group) {
        group <- group[complete.cases(group[, all.vars(formula)]), ]
        for(v in all.vars(formula)){
          if(is.factor(group[[v]])) group[[v]] <- droplevels(group[[v]])
        }
        tryCatch({
          model <- glm_model(data = group, formula, weight = weight)
          model_summary <- summary(model)
          list(estimate = model_summary$coefficients[, 1])
        }, error = function(e) NULL)
      })
    }

    resampled_stats <- Filter(Negate(is.null), resampled_stats)
    n_iterations_used <- length(resampled_stats)

    resamples_est <- do.call(rbind, lapply(resampled_stats, `[[`, "estimate"))
    se <- round(apply(resamples_est, 2, sd, na.rm = TRUE), 4)
    z_value <- round(point.est/se, 4)
    p_value <- round((2 * (1 - pnorm(abs(z_value)))), 4)

    results <- cbind(point.est, se, z_value, p_value)
    colnames(results) <- c("Estimate", "Std.Error", "z_value", "p_value")

    n_iterations_dropped <- boot_n - n_iterations_used
    additional_info <- generate_output(var_est, n_analysis, n_original, n_iterations_used, n_iterations_dropped, weight)
    n.samples <- as.data.frame(table(boot.out$BOOT_N))
    summary_output <- resamples_summary_out(n.samples)
    model_fit <- data.frame(
      Metric = c("Residual Deviance", "Residual Deviance df", "Null Deviance", "Null Deviance df", "AIC"),
      Value = c(residual_deviance, residual_deviance_df, null_deviance, null_deviance_df, aic)
    )

    regression_results <- list(
      formula = formula,
      results = results,
      additional_info = additional_info,
      model_fit = model_fit,
      resample_summary = summary_output,
      resample_estimates = resamples_est,
      robust_hc0 = FALSE
    )
    class(regression_results) <- "RDSglm.out"
    return(regression_results)
  }
}
