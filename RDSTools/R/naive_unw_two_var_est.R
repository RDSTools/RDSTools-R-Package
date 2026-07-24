########## UNWEIGHTED PROPORTIONS AND NAIVE SE FOR A 2 WAY TABLE
naive_unw_two_var_est <- function(x, y, data, weight = NULL, margins = NULL){

  group_vars <- c(x, y)
  formula <- as.formula(paste("~", x, "+", y))

  if(!is.factor(data[[group_vars[1]]])){
    data[[group_vars[1]]] <- as.factor(data[[group_vars[1]]])
  }
  if(!is.factor(data[[group_vars[2]]])){
    data[[group_vars[2]]] <- as.factor(data[[group_vars[2]]])
  }

  prop_table <- xtabs(formula, data = data)

  n_original <- nrow(data)
  n_analysis <- nrow(data[complete.cases(data[[group_vars[1]]], data[[group_vars[2]]]),])

  df_vars <- data[,c(group_vars[1], group_vars[2])]
  df_vars$combined_factor <- interaction(df_vars[,1], df_vars[,2])

  dummy_matrix <- model.matrix(~ combined_factor-1, data = df_vars)

  for (i in 1:ncol(dummy_matrix)){
    colnames(dummy_matrix)[i] <- gsub('combined_factor', '', colnames(dummy_matrix)[i])
  }

  n <- nrow(dummy_matrix)
  if (margins == 3){
    prop_table_unwght <- prop_table/sum(xtabs(formula, data = data))
    proportions <- colSums(dummy_matrix) / n
  }
  else if (margins == 2){
    prop_table_unwght <- prop.table(prop_table, 2)
    column.props <- interaction(prop_table_unwght)
    proportions <- as.numeric(as.character(column.props))
  }
  else if (margins == 1){
    prop_table_unwght <- prop.table(prop_table, 1)
    row.props <- interaction(prop_table_unwght)
    proportions <- as.numeric(as.character(row.props))
  }
  else {
    stop("Invalid margin value; please use 1 for column totals, 2 for row totals, or 3 for cell totals.")
  }

  se_proportions <- sqrt(proportions * (1 - proportions) / (n-1))

  result_table <- data.frame(
    Combination = colnames(dummy_matrix),
    Proportion = proportions,
    SE = se_proportions
  )

  combination_split <- strsplit(result_table$Combination, split = "\\.")
  combination_df <- as.data.frame(t(sapply(combination_split, `[`, 1:2)))
  colnames(combination_df) <- c(group_vars[1], group_vars[2])
  long_table <- cbind(combination_df, result_table[, c("Proportion", "SE")])

  se_table <- prop_table_unwght
  dimnames(se_table) <- dimnames(prop_table_unwght)

  se_table[] <- long_table$SE
  se_table <- round(se_table, 3)
  prop_table_unwght <- round(prop_table_unwght, 3)

  results <- list(prop_table = prop_table_unwght, se_table = se_table)

  additional_info <- data.frame(
    Metric = c("SE Method", "Weight", "n_original", "n_analysis", "margins"),
    Value = c("naive", "Not weighted", n_original, n_analysis, margins)
  )

  # Create n_by_group data frame
  n_by_group <- as.data.frame(table(data[[group_vars[1]]], data[[group_vars[2]]]))
  colnames(n_by_group) <- c(group_vars[1], group_vars[2], "n")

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


#library(RDSTools)
#rds_data <- RDSdata(data = RDSToolsToyData,
#                    unique_id = "ID",
#                    redeemed_coupon = "CouponR",
#                    issued_coupon = c("Coupon1",
#                                      "Coupon2",
#                                      "Coupon3"),
#                    degree = "Degree")

#fit = naive_unw_two_var_est(x = 'Sex', y = "Race", data = rds_data, margins = 3)

