#' Linear and Logistic Regression Modeling with Respondent Driven Sampling (RDS) Sample Data
#'
#' @description
#' This function is equivalent to lm in stats package with capabilities to
#' handle RDS data in model estimation. Standard errors of regression
#' coefficients are calculated using naive or resampling
#' approaches described below.
#'
#' @usage
#' RDSlm(
#'    formula,
#'    data,
#'    weight = NULL,
#'    var.est = NULL,
#'    resample.n = NULL
#'    )
#'
#' @param formula An object of class 'formula'; description of the model with
#'   dependent and independent variables. Note that the function performs
#'   linear regression when the dependent variable is numeric and logistic
#'   regression with binomial link function when the dependent variable is
#'   either character or factor.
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
#'       \item \code{var.est}: variance estimation method
#'       \item \code{weighted}: indicator of whether weighted analysis was used
#'       \item \code{n_Data}: total number of observations in the input data
#'       \item \code{n_Analysis}: number of observations used in the analysis
#'       \item \code{n_Iteration}: number of resampling iterations
#'         (only present when \code{var.est} is not \code{'naive'})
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
#'     \code{var.est} is not \code{'naive'}.
#'   }
#'
#'   \item{resample_estimates}{
#'     A data frame containing regression coefficients computed for each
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
#' # Run the model using data preprocessed by RDSdata
#' out <- RDSlm(data = rds_data,
#'              formula = Age~Sex,
#'              weight = 'DEGREE_IMP',
#'              var.est = 'chain1',
#'              resample.n = 100)
#' out
#' }
#' @export



RDSlm <- function(
   formula,
   data,
   weight = NULL,
   var.est = NULL,
   resample.n = NULL
   ) {

  resample_methods <- c("chain1", "chain2", "tree_uni1",
                        "tree_uni2", "tree_bi1", "tree_bi2")

  # Check for unsupported var.est with resample.n
  if (!is.null(resample.n) && !any(var.est %in% resample_methods)) {
    stop("resample.n argument should only be applied when var.est is a bootstrap method.")
  }

  generate_output <- function(method, n_analysis, n_original, n_iterations = NULL, weight) {
    point.est <- if (!is.null(weight)) {"Weighted"} else {"Not weighted"}
    metrics <- c("Weight", "SE Method", "n_original", "n_analysis")
    values <- c(point.est, method, n_original, n_analysis)

    if (!is.null(n_iterations)) {
      metrics <- c(metrics, "n_iterations")
      values <- c(values, n_iterations)
    }

    output <- data.frame(Metric = metrics, Value = values)
    return(output)
  }

  y_var <- all.vars(formula)[1]
  y_var <- data[[y_var]]
  n_analysis <- length(y_var)
  n_original <- nrow(data)
  df.num <- length(all.vars(formula))-1

  if ((is.factor(y_var) && length(levels(y_var)) > 2) ||
      (is.character(y_var) && length(unique(y_var)) > 2)) {
    stop("The dependent variable cannot have more than 2 categories")
  }

  if (is.null(resample.n) && any(var.est %in% resample_methods)) {
    resample.n <- 300
  }

  if (is.null(var.est) || is.null(resample.n) || var.est == 'naive') {
    if (is.numeric(y_var)) {
      results <- lm_model(data = data, formula = formula, weight = weight)
      point.est <- round(summary(results)$coefficients[, 1], 4)
      se <- round(summary(results)$coefficients[, 2], 4)
      t_values <- round(summary(results)$coefficients[, 3], 4)
      p_values <- round(summary(results)$coefficients[, 4], 4)
      residual_std_error <- round(summary(results)$sigma, 4)
      f_statistic <- round(summary(results)$fstatistic, 4)
      f_p_values <- round(pf(f_statistic[1], f_statistic[2], f_statistic[3], lower.tail = FALSE), 4)
      r_sq <- round(summary(results)$r.squared, 4)
      adj_r_sq <- round(summary(results)$adj.r.squared, 4)
      residual_df <- summary(results)$df[2]
      results <- cbind(point.est, se, t_values, p_values)
      colnames(results) <- c("Estimate", "Std.Error", "t_values", "p_values")

      additional_info <- generate_output("naive", n_analysis, n_original, NULL, weight)

      model_fit <- data.frame(
        Metric = c("R²", "Adjusted R²", "F-statistic", "F p-value", "Residual Std Error", "Residual df"),
        Value = c(r_sq, adj_r_sq, f_statistic[1], f_p_values, residual_std_error, residual_df)
      )

      regression_results <- list(
        formula = formula,
        results = results,
        additional_info = additional_info,
        model_fit = model_fit
      )
      class(regression_results) <- "RDSlm.out"
      print(regression_results)
      return(invisible(regression_results))



    } else if (is.factor(y_var) || is.character(y_var)) {
      results <- glm_model(data = data, formula = formula, weight = weight)
      point.est <- round(summary(results)$coefficients[, 1],4)
      se <- round(summary(results)$coefficients[, 2],4)
      z_value <- round(summary(results)$coefficients[, 3], 4)
      p_value <- round(summary(results)$coefficients[, 4], 4)
      residual_deviance <- round(results$deviance, 4)
      null_deviance <- round(results$null.deviance, 4)
      residual_deviance_df <- round(results$df.residual, 4)
      null_deviance_df <- round(results$df.null, 4)
      aic <- round(AIC(results), 4)

      results <- cbind(point.est, se, z_value, p_value)
      colnames(results) <- c("Estimate", "Std.Error", "z_value", "p_value")

      additional_info <- generate_output("naive", n_analysis, n_original, NULL, weight)

      model_fit <- data.frame(
        Metric = c("Residual Deviance", "Residual Deviance df", "Null Deviance", "Null Deviance df", "AIC"),
        Value = c(residual_deviance, residual_deviance_df, null_deviance, null_deviance_df, aic)
      )

      regression_results <- list(
        formula = formula,
        results = results,
        additional_info = additional_info,
        model_fit = model_fit
      )
      class(regression_results) <- "RDSglm.out"
      print(regression_results)
      return(invisible(regression_results))
    }
  }

  ######## RESAMPLE REGRESSIONS ARE HERE

  if (!is.null(var.est) && !is.null(resample.n)) {
    if (is.numeric(y_var)) {

      point_est_model <- lm_model(data = data, formula = formula, weight = weight)

      boot.out <- RDSboot(respondent_id = data$ID, seed_id = data$S_ID,
                          seed = data$SEED, recruiter_id = data$R_ID,
                          type = var.est, resample.n = resample.n)

      boot.out <- merge(data, boot.out, by = 'ID')
      df_groups <- split(boot.out, boot.out$RESAMPLE.N)


      resampled_stats <- lapply(df_groups, function(group) {
        model <- lm_model(group, formula = formula, weight = weight)
        model_summary <- summary(model)
        list(
          se = model_summary$coefficients[, 1],
          f_statistic = model_summary$fstatistic[1],
          f_statistic_pvalue = model_summary$fstatistic[1],
          r_sq = model_summary$r.squared,
          adj_r_sq = model_summary$adj.r.squared,
          residual_std_error = model_summary$sigma,
          residual_df = model_summary$df[[2]]
        )
      })

      resamples_est <- do.call(rbind, lapply(resampled_stats, `[[`, "se"))
      se <- round(apply(do.call(rbind, lapply(resampled_stats, `[[`, "se")), 2, sd), 4)
      f_statistic <- round(mean(unlist(lapply(resampled_stats, `[[`, "f_statistic"))), 4)
      residual_std_error <- round(mean(unlist(lapply(resampled_stats, `[[`, "residual_std_error"))), 4)
      r_sq <- round(mean(unlist(lapply(resampled_stats, `[[`, "r_sq"))), 4)
      adj_r_sq <- mean(unlist(lapply(resampled_stats, `[[`, "adj_r_sq")))
      point.est <- round(summary(point_est_model)$coef[,1], 4)
      residual_df <- round(mean(unlist(lapply(resampled_stats, `[[`, "residual_df"))), 4)
      t_values <- round(point.est/se, 4)
      p_values <- round(2 * pt(-abs(t_values), df = residual_df), 4)
      p_values_f <-  round(pf(q = f_statistic, df1 = df.num, df2 = residual_df, lower.tail = FALSE), 4)


      results <- cbind(point.est, se, t_values, p_values)
      colnames(results) <- c("Estimate", "Std.Error", "t_values", "p_values")


      additional_info <- generate_output(var.est, n_analysis, n_original, resample.n, weight)
      n.samples <- as.data.frame(table(boot.out$RESAMPLE.N))
      summary_output <- resamples_summary_out(n.samples)
      model_fit <- data.frame(
        Metric = c("R²", "Adjusted R²", "F-statistic", "F p-value", "Residual Std Error", "Residual df"),
        Value = c(r_sq, adj_r_sq, f_statistic, p_values_f, residual_std_error, residual_df)
      )

      regression_results <- list(
        formula = formula,
        results = results,
        additional_info = additional_info,
        model_fit = model_fit,
        resample_summary = summary_output,
        resample_estimates = resamples_est
      )
      class(regression_results) <- "RDSlm.out"
      print(regression_results)
      return(invisible(regression_results))
    }

    else if (is.factor(y_var) || is.character(y_var)){
      point_est_model <- glm_model(data = data, formula = formula, weight = weight)
      boot.out = RDSboot(respondent_id = data$ID, seed_id = data$S_ID,
                         seed = data$SEED, recruiter_id = data$R_ID,
                         type = var.est, resample.n = resample.n)

      boot.out <- merge(data, boot.out, by = 'ID')
      df_groups <- split(boot.out, boot.out$RESAMPLE.N)


      resampled_stats <- lapply(df_groups, function(group) {
        model <- glm_model(data = group, formula, weight = weight)
        model_summary <- summary(model)
        list(
          estimate = model_summary$coefficients[, 1],
          z_value = model_summary$coefficients[, 3],
          p_value = model_summary$coefficients[, 4],
          residual_deviance = model$deviance,
          residual_deviance_df = model$df.residual,
          null_deviance = model$null.deviance,
          null_deviance_df = model$df.null,
          aic = AIC(model)
        )
      })

      resamples_est <- do.call(rbind, lapply(resampled_stats, `[[`, "estimate"))
      se <- round(apply(do.call(rbind, lapply(resampled_stats, `[[`, "estimate")), 2, sd), 4)
      residual_deviance <- round(mean(unlist(lapply(resampled_stats, `[[`, "residual_deviance"))), 4)
      residual_deviance_df <- round(mean(unlist(lapply(resampled_stats, `[[`, "residual_deviance_df"))), 4)
      null_deviance <- round(mean(unlist(lapply(resampled_stats, `[[`, "null_deviance"))), 4)
      null_deviance_df <- round(mean(unlist(lapply(resampled_stats, `[[`, "null_deviance_df"))), 4)
      aic <- round(mean(unlist(lapply(resampled_stats, `[[`, "aic"))), 4)
      point.est <- round(summary(point_est_model)$coef[,1], 4)
      z_value <- round(point.est/se, 4)
      p_value <- round((2 * (1 - pnorm(abs(z_value)))), 4)


      results <- cbind(point.est, se, z_value, p_value)
      colnames(results) <- c("Estimate", "Std.Error", "z_value", "p_value")

      additional_info <- generate_output(var.est, n_analysis, n_original, resample.n, weight)
      n.samples <- as.data.frame(table(boot.out$RESAMPLE.N))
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
        resample_estimates = resamples_est
      )
      class(regression_results) <- "RDSglm.out"
      print(regression_results)
      return(invisible(regression_results))
    }
  }
}
