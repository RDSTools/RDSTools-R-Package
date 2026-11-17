generate_output <- function(method, n_analysis, n_original, n_iterations = NULL,
                           n_iterations_dropped = NULL, weight) {
  point.est <- if (!is.null(weight)) {"Weighted"} else {"Not weighted"}
  metrics <- c("Weight", "SE Method", "n_original", "n_analysis")
  values <- c(point.est, method, n_original, n_analysis)
  
  if (!is.null(n_iterations)) {
    metrics <- c(metrics, "n_iterations_used", "n_iterations_dropped")
    values  <- c(values, n_iterations,
                 ifelse(is.null(n_iterations_dropped), 0, n_iterations_dropped))
  }
  
  data.frame(Metric = metrics, Value = values)
}
