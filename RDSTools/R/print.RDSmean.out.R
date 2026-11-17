#' @export
#'
print.RDSmean.out <- function(x, ...) {
  #resample_methods <- c("chain1", "chain2", "tree_uni1",
  #                      "tree_uni2", "tree_bi1", "tree_bi2")

  resample_methods <- c("chain", "tree_uni", "tree_bi")
  results         <- x$results
  additional_info <- x$additional_info
  resample_summary <- x$resample_summary

  std_error_method <- additional_info$Value[additional_info$Metric == "SE Method"]
  weight           <- additional_info$Value[additional_info$Metric == "Weight"]
  n_original       <- additional_info$Value[additional_info$Metric == "n_original"]
  n_analysis       <- additional_info$Value[additional_info$Metric == "n_analysis"]

  is_categorical <- "Category" %in% colnames(results)

  if (is_categorical) {
    cat_width <- max(nchar(c(results$Category, "Category"))) + 2
    cat(sprintf("%-*s %-12s %s\n", cat_width, "Category", "Mean", "SE"))
    for (i in seq_len(nrow(results))) {
      cat(sprintf("%-*s %-12s %s\n", cat_width, results$Category[i], results$Mean[i], results$SE[i]))
    }
  } else {
    cat(sprintf("%-16s %s\n", "Mean", results$Mean))
    cat(sprintf("%-16s %s\n", "SE",   results$SE))
  }

  cat("\n")
  cat(sprintf("%-16s %s\n", "Data_n",     n_original))
  if (std_error_method == "naive") {
    cat(sprintf("%-16s %s\n", "Analysis_n", n_analysis))
  }
  cat(sprintf("%-16s %s\n", "Weight",    weight))
  cat(sprintf("%-16s %s\n", "SE Method", std_error_method))
  cat("\n")

  if (any(std_error_method %in% resample_methods) && !is.null(resample_summary)) {
    n_iterations <- additional_info$Value[additional_info$Metric == "n_iterations"]
    cat("- Resample Summary - \n")
    cat(sprintf("%-15s %s\n",          "Iteration_n", n_iterations))
    cat(sprintf("%-12s\t%-7s\t%-4s\n", "Resample_n",  "Mean", "SD"))
    cat(sprintf("%-12s\t%-7.1f\t%-7.2f\n", "", resample_summary[6, 2], resample_summary[7, 2]))
    cat(sprintf("%16s%-4s\t%-4s\t%-4s\t%-4s\t%-4s\n", "", "Min", "1Q", "Med", "3Q", "Max"))
    cat(sprintf("%16s%-4.0f\t%-4.0f\t%-4.0f\t%-4.0f\t%-4.0f\n",
                "",
                resample_summary[1, 2], resample_summary[2, 2],
                resample_summary[3, 2], resample_summary[4, 2], resample_summary[5, 2]))
  }
  cat("\n")
}
