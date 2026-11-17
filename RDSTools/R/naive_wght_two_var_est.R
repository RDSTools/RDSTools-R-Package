######## WEIGHTED PROPORTIONS AND NAIVE SE FOR A 2 WAY TABLE
naive_wght_two_var_est <- function(x, y, data, weight = NULL, margins = NULL){

  group_vars <- c(x, y)
  formula <- as.formula(paste("~", x, "+", y))

  w <- data[[weight]]

  if(!is.factor(data[[group_vars[1]]])){
    data[[group_vars[1]]] <- as.factor(data[[group_vars[1]]])
  }
  if(!is.factor(data[[group_vars[2]]])){
    data[[group_vars[2]]] <- as.factor(data[[group_vars[2]]])
  }

  n_original <- nrow(data)
  n_analysis <- nrow(data[complete.cases(data[[group_vars[1]]], data[[group_vars[2]]]),])

  formula_str <- paste(weight, "~", paste(group_vars, collapse = " + "))
  new_formula <- as.formula(formula_str)
  proportions.table <- xtabs(new_formula, data = data)

  row_var <- group_vars[1]
  col_var <- group_vars[2]
  rows <- levels(factor(data[[row_var]]))
  cols <- levels(factor(data[[col_var]]))
  nrow_ <- length(rows)
  ncol_ <- length(cols)

  prop_table_wght <- matrix(NA, nrow = nrow_, ncol = ncol_, dimnames = list(rows, cols))
  se_matrix <- matrix(NA, nrow = nrow_, ncol = ncol_, dimnames = list(rows, cols))

  for(i in seq_along(rows)){
    for(j in seq_along(cols)){
      indic <- (data[[row_var]]==rows[i]) & (data[[col_var]]==cols[j])
      indic[is.na(indic)] <- FALSE
      if (margins == 3){
        denom = sum(w)
        p <- sum(w[indic])/denom
        var_weights <- w
      } else if (margins == 2) {
        ind_col <- (data[[col_var]]==cols[j])
        denom <- sum(w[ind_col])
        p <- sum(w[indic])/denom
        var_weights <- w[ind_col]
        indic_col <- indic[ind_col]
      } else if (margins == 1) {
        ind_row <- (data[[row_var]]==rows[i])
        denom <- sum(w[ind_row])
        p <- sum(w[indic])/denom
        var_weights <- w[ind_row]
        indic_row <- indic[ind_row]
      } else {
        stop("Invalid margin value.")
      }

      prop_table_wght[i, j] <- p

      if(margins == 3){
        se <- sqrt(sum(w^2 * (indic - p)^2) / denom^2)
      } else if(margins == 2){
        se <- sqrt(sum(var_weights^2 * (indic_col - p)^2) / denom^2)
      } else if(margins == 1){
        se <- sqrt(sum(var_weights^2 * (indic_row - p)^2) / denom^2)
      }

      se_matrix[i, j] <- se
    }
  }

  prop_table_wght <- round(prop_table_wght, 3)
  se_table <- round(se_matrix, 3)

  results <- list(prop_table = prop_table_wght, se_table = se_table)

  additional_info <- data.frame(
    Metric = c("SE Method", "Weight", "n_original", "n_analysis", "margins"),
    Value = c("naive", "Weighted", n_original, n_analysis, margins)
  )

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
###############################################################################




#library(RDSTools)
#rds_data <- RDSdata(data = RDSToolsToyData,
#                    unique_id = "ID",
#                    redeemed_coupon = "CouponR",
#                    issued_coupon = c("Coupon1",
#                                      "Coupon2",
#                                      "Coupon3"),
#                    degree = "Degree")
#
#fit = naive_wght_two_var_est(x = "Sex", y = "Race", data = rds_data, weight = 'DEGREE_IMP', margins = 1)
