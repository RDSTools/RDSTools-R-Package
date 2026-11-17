#' @exportS3Method
summary.RDSglm.out <- function(object, ...) {
  resample_methods <- c("chain", "tree_uni", "tree_bi")

  formula           <- object$formula
  coefficients      <- object$results
  additional_info   <- object$additional_info
  model_fit         <- object$model_fit
  r.samples_summary <- object$resample_summary

  residual_deviance    <- model_fit$Value[model_fit$Metric == "Residual Deviance"]
  residual_deviance_df <- model_fit$Value[model_fit$Metric == "Residual Deviance df"]
  null_deviance        <- model_fit$Value[model_fit$Metric == "Null Deviance"]
  null_deviance_df     <- model_fit$Value[model_fit$Metric == "Null Deviance df"]
  aic                  <- model_fit$Value[model_fit$Metric == "AIC"]

  std_error_method <- additional_info$Value[additional_info$Metric == "SE Method"]

  # HC0 label: set by RDSglm() for naive (default) + weight + scale_weight = TRUE
  se_label <- if (isTRUE(object$robust_hc0)) "Naive (HC0)" else as.character(std_error_method)

  cat("\nCall:\n")
  cat("glm(formula = ", deparse(formula), ", family = binomial)\n", sep = "")
  cat("-------------------------------------------------\n")

  cat("\nCoefficients:\n")
  coef_tab <- as.matrix(coefficients)
  colnames(coef_tab) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
  printCoefmat(coef_tab, digits = max(3L, getOption("digits") - 3L),
               signif.stars = getOption("show.signif.stars"), na.print = "NA")
  cat("\n")

  cat("\nNull deviance:", null_deviance, "on", null_deviance_df, "degrees of freedom\n")
  cat("Residual deviance:", residual_deviance, "on", residual_deviance_df, "degrees of freedom\n")
  cat("AIC:", aic, "\n")
  cat("\n")

  cat("Data_n:", as.character(additional_info$Value[additional_info$Metric == "n_original"]), "\n")
  if (std_error_method == "naive") {
    cat("Analysis_n:", as.character(additional_info$Value[additional_info$Metric == "n_analysis"]), "\n")
  }
  cat("Weight:", as.character(additional_info$Value[additional_info$Metric == "Weight"]), "\n")
  cat("SE Method:", se_label, "\n")
  cat("\n")

  if (any(std_error_method %in% resample_methods) && !is.null(r.samples_summary)) {
    cat("- Resample Summary -\n")
    cat(sprintf("%-15s %s\n", "Iteration_n",
                as.character(additional_info$Value[additional_info$Metric == "n_iterations_used"])))
    cat(sprintf("%-12s\t%-7s\t%-4s\n", "Resample_n", "Mean", "SD"))
    cat(sprintf("%-12s\t%-7.1f\t%-7.2f\n", "", r.samples_summary[6, 2], r.samples_summary[7, 2]))
    cat(sprintf("%16s%-4s\t%-4s\t%-4s\t%-4s\t%-4s\n", "", "Min", "1Q", "Med", "3Q", "Max"))
    cat(sprintf("%16s%-4.0f\t%-4.0f\t%-4.0f\t%-4.0f\t%-4.0f\n", "",
                r.samples_summary[1, 2], r.samples_summary[2, 2],
                r.samples_summary[3, 2], r.samples_summary[4, 2], r.samples_summary[5, 2]))
  }
  cat("\n")
  invisible(object)
}

