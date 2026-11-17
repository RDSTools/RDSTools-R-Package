#######################################################################
###### RESAMPLE 1 WAY TABLE (6 resample methods)
resample_wght_one_var_est <- function(x, data, weight = NULL, var_est = NULL, boot_n = NULL){

  formula <- as.formula(paste("~", x))
  group_vars <- x

  if(!is.factor(data[[group_vars]])){
    data[[group_vars]] <- as.factor(data[[group_vars]])
  }

  variable_one <- levels(data[[group_vars]])

  n_original <- nrow(data)
  n_analysis <- nrow(data[complete.cases(data[[group_vars]]),])

  formula_str <- paste(weight, "~", group_vars)
  new_formula <- as.formula(formula_str)

  data2 <- data
  boot.out <- RDSboot(respondent_id = data$ID, seed_id = data$S_ID,
                      seed = data$SEED, recruiter_id = data$R_ID, type = var_est,
                      boot_n = boot_n)
  boot.out <- merge(data2, boot.out, by = "ID")
  df_groups <- split(boot.out, boot.out$BOOT_N)

  resamples <- lapply(df_groups, function(group) {
    group <- group[complete.cases(group[, group_vars]), ]
    tab <- xtabs(new_formula, data = group)
    s <- sum(tab)
    if(s == 0) return(NULL)
    tab / s
  })
  resamples <- Filter(Negate(is.null), resamples)
  n_iterations_used <- length(resamples)

  resample_se <- matrix(0, nrow = length(variable_one))

  for (i in 1:length(variable_one)) {
    resample_se[i] <- sd(sapply(resamples, function(mat) mat[i]))
  }

  proportions <- xtabs(new_formula, data = data)/sum(xtabs(new_formula, data = data))

  row.names(resample_se) <- variable_one

  resample_se <- round(t(resample_se), 3)
  proportions <- as.matrix(round(t(proportions), 3))
  resample_est <- do.call(rbind, resamples)
  n.samples <- as.data.frame(table(boot.out$BOOT_N))
  summary_output <- resamples_summary_out(n.samples)

  weight_status <- if(is.null(weight)) "Not weighted" else "Weighted"

  # Create results list
  results <- list(prop_table = proportions, se_table = resample_se)

  # Create additional_info data frame
  additional_info <- data.frame(
    Metric = c("SE Method", "Weight", "n_original", "n_analysis", "n_iterations"),
    Value = c(var_est, weight_status, n_original, n_analysis, n_iterations_used)
  )

  # Create n_by_group data frame
  n_by_group <- data.frame(
    Group = names(table(data[[group_vars]])),
    n = as.vector(table(data[[group_vars]]))
  )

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
#                                      "Coupon3"),
#                    degree = "Degree")

#fit = resample_wght_one_var_est(x = "Sex", data = rds_data, weight = 'DEGREE_IMP', var_est = 'chain1', boot_n = 100)
