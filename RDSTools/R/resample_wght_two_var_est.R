######## RESAMPLE 2 WAY TABLE (6 resample methods)
resample_wght_two_var_est <- function(x, y, data, weight = NULL, var_est = NULL, boot_n = NULL,
                                      margins = NULL){

  group_vars <- c(x, y)
  formula <- as.formula(paste("~", x, "+", y))

  if(!is.factor(data[[group_vars[1]]])){
    data[[group_vars[1]]] <- as.factor(data[[group_vars[1]]])
  }
  if(!is.factor(data[[group_vars[2]]])){
    data[[group_vars[2]]] <- as.factor(data[[group_vars[2]]])
  }

  variable_one <- levels(data[[group_vars[1]]])
  variable_two <- levels(data[[group_vars[2]]])

  formula_str <- paste(weight, "~", paste(group_vars, collapse = " + "))
  new_formula <- as.formula(formula_str)

  n_original <- nrow(data)
  n_analysis <- nrow(data[complete.cases(data[, group_vars[1]], data[, group_vars[2]]),])

  data2 <- data
  boot.out <- RDSboot(respondent_id = data$ID, seed_id = data$S_ID,
                      seed = data$SEED, recruiter_id = data$R_ID, type = var_est,
                      boot_n = boot_n)
  boot.out <- merge(data2, boot.out, by = "ID")
  df_groups <- split(boot.out, boot.out$BOOT_N)

  if (margins == 3){
    proportions_table <- xtabs(new_formula, data = data)/sum(xtabs(new_formula, data = data))
    resamples <- lapply(df_groups, function(group) {
      group <- group[complete.cases(group[, group_vars]), ]
      tab <- xtabs(new_formula, data = group)
      s <- sum(tab)
      if(s == 0) return(NULL)
      tab / s
    })
  }
  else if (margins == 2){
    proportions_table <- prop.table(xtabs(new_formula, data = data), 2)
    resamples <- lapply(df_groups, function(group) {
      group <- group[complete.cases(group[, group_vars]), ]
      tab <- xtabs(new_formula, data = group)
      if(sum(tab) == 0) return(NULL)
      prop.table(tab, 2)
    })
  }
  else if (margins == 1){
    proportions_table <-  prop.table(xtabs(new_formula, data = data), 1)
    resamples <- lapply(df_groups, function(group) {
      group <- group[complete.cases(group[, group_vars]), ]
      tab <- xtabs(new_formula, data = group)
      if(sum(tab) == 0) return(NULL)
      prop.table(tab, 1)
    })
  }
  else {
    stop("Invalid margin value; please use 1 for column totals, 2 for row totals, or 3 for cell totals.")
  }

  resamples <- Filter(Negate(is.null), resamples)
  n_iterations_used <- length(resamples)

  resample_se <- matrix(0, nrow = length(variable_one), ncol = length(variable_two))

  for (i in 1:length(variable_one)) {
    for (j in 1:length(variable_two)) {
      resample_se[i, j] <- sd(sapply(resamples, function(mat) mat[i, j]))
    }
  }

  proportions <- proportions_table

  row.names(resample_se) <- variable_one
  colnames(resample_se) <- variable_two

  resample_se <- round(resample_se, 3)
  proportions <- round(proportions, 3)
  resample_est <- do.call(rbind, resamples)
  n.samples <- as.data.frame(table(boot.out$BOOT_N))
  summary_output <- resamples_summary_out(n.samples)

  weight_status <- if(is.null(weight)) "Not weighted" else "Weighted"

  results <- list(prop_table = proportions, se_table = resample_se)

  additional_info <- data.frame(
    Metric = c("SE Method", "Weight", "n_original", "n_analysis", "n_iterations", "margins"),
    Value = c(var_est, weight_status, n_original, n_analysis, n_iterations_used, margins)
  )

  n_by_group <- as.data.frame(table(data[[group_vars[1]]], data[[group_vars[2]]]))
  colnames(n_by_group) <- c(group_vars[1], group_vars[2], "n")

  final_results <- list(
    formula = formula,
    results = results,
    additional_info = additional_info,
    n_by_group = n_by_group,
    resample_summary = summary_output,
    resample_estimates = resample_est
  )

  class(final_results) <- "RDStable.out"
  print(final_results)
  invisible(final_results)
}
###################################################################################


#library(RDSTools)
#rds_data <- RDSdata(data = RDSToolsToyData,
#                    unique_id = "ID",
#                    redeemed_coupon = "CouponR",
#                    issued_coupon = c("Coupon1",
#                                      "Coupon2",
#                                       "Coupon3"),
#                    degree = "Degree")

#fit = resample_wght_two_var_est("Sex", "Race", data = rds_data, weight = 'DEGREE_IMP',
#                                      var_est = 'chain1', boot_n = 100, margins = 1)
#fit$prop_table
