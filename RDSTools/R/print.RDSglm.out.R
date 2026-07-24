#' @export
print.RDSglm.out = function(x, ...){

  resample_methods <- c("chain1", "chain2", "tree_uni1",
                        "tree_uni2", "tree_bi1", "tree_bi2")

  # Extracting components from the reorganized list
  formula <- x$formula
  coefficients <- x$results
  additional_info <- x$additional_info
  model_fit <- x$model_fit

  # Extract model fit statistics
  residual_deviance <- model_fit$Value[model_fit$Metric == "Residual Deviance"]
  residual_deviance_df <- model_fit$Value[model_fit$Metric == "Residual Deviance df"]
  null_deviance <- model_fit$Value[model_fit$Metric == "Null Deviance"]
  null_deviance_df <- model_fit$Value[model_fit$Metric == "Null Deviance df"]
  aic <- model_fit$Value[model_fit$Metric == "AIC"]

  std_error_method <- additional_info$Value[additional_info$Metric == "SE Method"]
  r.samples_summary <- x$resample_summary

  # Generate output
  cat("\nCall:\n")
  cat("glm(formula = ", deparse(formula), ", family = binomial)\n", sep = "")
  cat("-------------------------------------------------\n")

  cat("\nCoefficients:\n")
  print(coefficients, digits=4)
  cat("\n")

  # Print additional statistical measures
  cat("\nNull deviance:", null_deviance, "on", null_deviance_df, "degrees of freedom", "\n")
  cat("Residual deviance:", residual_deviance, "on", residual_deviance_df, "degrees of freedom", "\n")
  cat("AIC:", aic, "\n")

  cat("\n")

  # Print metrics from additional_info
  cat("n_Data:", as.character(additional_info$Value[additional_info$Metric == "n_original"]), "\n")

  if (std_error_method == 'naive') {
    cat("n_Analysis:", as.character(additional_info$Value[additional_info$Metric == "n_analysis"]), "\n")
  }

  cat("Weight:", as.character(additional_info$Value[additional_info$Metric == "Weight"]), "\n")
  cat("SE Method:", as.character(std_error_method), "\n")

  cat("\n")

  if(any(std_error_method %in% resample_methods) && !is.null(r.samples_summary)){
    cat('- Resample Summary -')
    cat("\n")
    cat(sprintf("%-15s %s\n", "n_Iteration", as.character(additional_info$Value[additional_info$Metric == "n_iterations"])))

    # Headers
    cat(sprintf("%-12s\t%-7s\t%-4s\n", "n_Resample", "Mean", "SD"))
    cat(sprintf("%-12s\t%-7.1f\t%-7.2f\n", "", r.samples_summary[6,2], r.samples_summary[7,2]))

    # Quantiles
    cat(sprintf("%16s%-4s\t%-4s\t%-4s\t%-4s\t%-4s\n", "", "Min", "1Q", "Med", "3Q", "Max"))
    cat(sprintf("%16s%-4.0f\t%-4.0f\t%-4.0f\t%-4.0f\t%-4.0f\n",
                "",
                r.samples_summary[1,2], r.samples_summary[2,2],
                r.samples_summary[3,2], r.samples_summary[4,2], r.samples_summary[5,2]))
  }
  cat("\n")
}
