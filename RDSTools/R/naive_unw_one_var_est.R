###############################################################################
### UNWEIGHTED PROPORTIONS AND NAIVE SE FOR A 1-WAY TABLE
naive_unw_one_var_est <- function(x, data){

  # Extract variable name from x and create formula
  group_vars <- x
  formula <- as.formula(paste("~", group_vars))

  if(!is.factor(data[[group_vars[1]]])){
    data[[group_vars[1]]] <- as.factor(data[[group_vars[1]]])
  }

  n_original <- nrow(data)
  n_analysis <- nrow(data[complete.cases(data[[group_vars[1]]]),])


  df_vars <- data[,c(group_vars[1])]
  dummy_matrix <- model.matrix(~ df_vars-1, data = df_vars)

  for (i in 1:ncol(dummy_matrix)){
    colnames(dummy_matrix)[i] <- gsub('df_vars', '', colnames(dummy_matrix)[i])
  }

  n <- nrow(dummy_matrix)
  proportions <- colSums(dummy_matrix) / n
  se_proportions <- sqrt(proportions * (1 - proportions) / (n-1))

  result_table <- data.frame(
    Combination = colnames(dummy_matrix),
    Proportion = proportions,
    SE = se_proportions
  )

  combination_split <- strsplit(result_table$Combination, split = "\\.")
  combination_df <- as.data.frame(t(sapply(combination_split, `[`, 1:2)))
  colnames(combination_df) <- c(group_vars[1])
  long_table <- cbind(combination_df, result_table[, c("Proportion", "SE")])
  long_table <- long_table[,-2]

  prop_table <- xtabs(formula, data = data)/sum(xtabs(formula, data = data))
  se_table <- prop_table
  dimnames(se_table) <- dimnames(prop_table)

  se_table[] <- long_table$SE
  se_table <- round(se_table, 3)
  prop_table <- round(prop_table, 3)

  # Create results list
  results <- list(prop_table = prop_table, se_table = se_table)

  additional_info <- data.frame(
    Metric = c("SE Method", "Weight", "n_original", "n_analysis"),
    Value = c("naive", "Not weighted", n_original, n_analysis)
  )

  n_by_group <- data.frame(
    Group = names(table(data[[group_vars[1]]])),
    n = as.vector(table(data[[group_vars[1]]]))
  )

  final_results <- list(
    formula = formula,
    results = results,
    additional_info = additional_info,
    n_by_group = n_by_group
  )

  class(final_results) <- "RDStable.out"
  print(final_results)
  invisible(final_results)
}
######################################################################
######################################################################


#library(RDSTools)
#rds_data <- RDSdata(data = RDSToolsToyData,
#                     unique_id = "ID",
#                     redeemed_coupon = "CouponR",
#                     issued_coupon = c("Coupon1",
#                                       "Coupon2",
#                                       "Coupon3"),
#                     degree = "Degree")
#
#fit = naive_unw_one_var_est(x = "Sex", data = rds_data)


