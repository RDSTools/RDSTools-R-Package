###########################################################################################
### WEIGHTED PROPORTIONS AND NAIVE SE FOR A 1-WAY TABLE
naive_wght_one_var_est <- function(x, data, weight = NULL){

  formula <- as.formula(paste("~", x))

  if(!is.factor(data[[x]])){
    data[[x]] <- as.factor(data[[x]])
  }

  df_vars <- data[, x]
  n_original <- nrow(data)
  n_analysis <- nrow(data[complete.cases(data[[x]]),])
  dummy_matrix <- model.matrix(~ df_vars-1, data = data.frame(df_vars = df_vars))

  for (i in 1:ncol(dummy_matrix)){
    colnames(dummy_matrix)[i] <- gsub('df_vars', '', colnames(dummy_matrix)[i])
  }

  dummy_wght_matrix <- dummy_matrix * data[[weight]]
  proportions <- colSums(dummy_wght_matrix) / sum(colSums(dummy_wght_matrix))

  se_proportions <- vector(length = length(proportions))
  for (i in 1:length(proportions)){
    se_proportions[i] <-  sqrt(sum(data[[weight]]^2*((dummy_matrix[,i] - proportions[i]))^2) /
                                 sum(data[[weight]])^2 )
  }

  result_table <- data.frame(
    Combination = colnames(dummy_matrix),
    Proportion = proportions,
    SE = se_proportions
  )

  combination_split <- strsplit(result_table$Combination, split = "\\.")
  combination_df <- as.data.frame(t(sapply(combination_split, `[`, 1:2)))
  colnames(combination_df) <- c(x)
  long_table <- cbind(combination_df, result_table[, c("Proportion", "SE")])
  long_table <- long_table[,-2]

  formula_str <- paste(weight, "~", x)
  new_formula <- as.formula(formula_str)

  prop_table_wght <- xtabs(new_formula, data = data)/sum(xtabs(new_formula, data = data))
  se_table <- prop_table_wght
  dimnames(se_table) <- dimnames(prop_table_wght)

  se_table[] <- long_table$SE
  se_table <- round(se_table, 3)
  prop_table_wght <- round(prop_table_wght, 3)

  results <- list(prop_table = prop_table_wght, se_table = se_table)

  additional_info <- data.frame(
    Metric = c("SE Method", "Weight", "n_original", "n_analysis"),
    Value = c("naive", "Weighted", n_original, n_analysis)
  )

  n_by_group <- data.frame(
    Group = names(table(data[[x]])),
    n = as.vector(table(data[[x]]))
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
###############################################################################



#library(RDSTools)
#rds_data <- RDSdata(data = RDSToolsToyData,
#                    unique_id = "ID",
#                    redeemed_coupon = "CouponR",
#                    issued_coupon = c("Coupon1",
#                                      "Coupon2",
#                                      "Coupon3"),
#                    degree = "Degree")

#fit = naive_wght_one_var_est(x = "Sex", data = rds_data, weight = 'DEGREE_IMP')
