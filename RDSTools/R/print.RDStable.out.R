#' @export
#'
print.RDStable.out <- function(x, ...) {
  # resample_methods <- c("chain1", "chain2", "tree_uni1",
  #                       "tree_uni2", "tree_bi1", "tree_bi2")
  resample_methods <- c("chain", "tree_uni", "tree_bi")

  # Extract from reorganized structure
  results <- x$results
  additional_info <- x$additional_info
  n_by_group <- x$n_by_group
  resample_summary <- x$resample_summary
  formula <- x$formula
  prop_table <- results$prop_table
  se_table <- results$se_table

  # Extract from additional_info data frame
  std_error_method <- additional_info$Value[additional_info$Metric == "SE Method"]
  weight.info <- additional_info$Value[additional_info$Metric == "Weight"]
  n_original <- additional_info$Value[additional_info$Metric == "n_original"]
  n_analysis <- additional_info$Value[additional_info$Metric == "n_analysis"]

  # Check if margins exists in additional_info
  margins_row <- which(additional_info$Metric == "margins")
  margins <- if(length(margins_row) > 0) {
    as.integer(additional_info$Value[margins_row])
  } else {
    3  # default
  }

  # Determine table type based on dimensions
  type <- if(is.matrix(prop_table) && length(dim(prop_table)) == 2 &&
             dim(prop_table)[1] > 1 && dim(prop_table)[2] > 1) {
    "Two-Way Table"
  } else {
    "One-Way Table"
  }

  cat("Call:\n")
  cat(deparse(formula), "\n")

  if (type == "Two-Way Table") {
    # Convert n_by_group to matrix format if it's a data frame
    if(is.data.frame(n_by_group)) {
      # Reshape from long to wide format
      group_vars <- names(n_by_group)[1:2]
      n_matrix <- xtabs(as.formula(paste("n ~", paste(group_vars, collapse = " + "))),
                        data = n_by_group)
      n_by_group <- as.matrix(n_matrix)
    } else {
      n_by_group <- as.matrix(n_by_group)
    }

    row_labs <- rownames(n_by_group)
    col_labs <- colnames(n_by_group)
    row_n_totals <- rowSums(n_by_group)
    col_n_totals <- colSums(n_by_group)
    total_n <- sum(n_by_group)
    row_pct_totals <- rowSums(prop_table) * 100
    col_pct_totals <- colSums(prop_table) * 100
    total_pct <- sum(prop_table) * 100

    ncol <- length(col_labs)
    nrow <- length(row_labs)

    slot_width <- 8
    block_width <- slot_width * 3
    n_label_width <- max(nchar(c(row_labs, "Total"))) + 2

    total_head_width <- if (margins %in% c(1,2,3)) 2*slot_width else 0
    line_width <- n_label_width + ncol * block_width + total_head_width

    ## ------- Header: top - col names + "Total" ----- ##
    cat("\n")
    cat(strrep('-', line_width), "\n")
    cat(sprintf("%-*s", n_label_width, ""))
    for (cl in col_labs)
      cat(sprintf("%-*s", block_width, cl))
    if (margins %in% c(1,2,3))
      cat(sprintf("%-*s", total_head_width, "Total"))
    cat("\n")

    cat(sprintf("%-*s", n_label_width, ""))
    for (j in seq_along(col_labs))
      cat(sprintf("%-*s%-*s%-*s", slot_width, "n", slot_width, "%", slot_width, "SE"))
    if (margins %in% c(1,2,3)) {
      cat(sprintf("%-*s%-*s", slot_width, "n", slot_width, "%"))
    }
    cat("\n")

    ## ------- Table Body --------- ##
    for (i in seq_along(row_labs)) {
      cat(sprintf("%-*s", n_label_width, row_labs[i]))
      for (j in seq_along(col_labs)) {
        nval <- as.integer(n_by_group[i, j])
        pval <- prop_table[i, j] * 100
        seval <- se_table[i, j] * 100
        cat(sprintf("%-*d%-*.2f%-*.2f", slot_width, nval, slot_width, pval, slot_width, seval))
      }
      if (margins %in% c(1,2,3)) {
        if (margins == 2) {
          cat(sprintf("%-*s%-*s", slot_width, "", slot_width, ""))
        } else {
          cat(sprintf("%-*d%-*.2f", slot_width, row_n_totals[i], slot_width, row_pct_totals[i]))
        }
      }
      cat("\n")
    }
    cat(strrep('-', line_width), "\n")

    ## ------- Totals Row --------- ##
    cat(sprintf("%-*s", n_label_width, "Total"))
    for (j in seq_along(col_labs)) {
      if (margins %in% c(2,3)) {
        cat(sprintf("%-*d%-*.2f%-*s", slot_width, col_n_totals[j], slot_width, col_pct_totals[j], slot_width, ""))
      } else {
        cat(sprintf("%-*s%-*s%-*s", slot_width, "", slot_width, "", slot_width, ""))
      }
    }
    if (margins %in% c(1,2,3)) {
      if (margins == 3) {
        cat(sprintf("%-*d%-*.2f", slot_width, total_n, slot_width, total_pct))
      } else if (margins == 2) {
        cat(sprintf("%-*s%-*s", slot_width, "", slot_width, ""))
      } else {
        cat(sprintf("%-*d%-*s", slot_width, total_n, slot_width, ""))
      }
    }
    cat("\n")
    cat(strrep('-', line_width), "\n")
  }

  if (type == "One-Way Table") {
    # Handle n_by_group as data frame
    if(is.data.frame(n_by_group)) {
      group_names <- n_by_group$Group
      ngroup <- n_by_group$n
    } else {
      ngroup <- as.vector(n_by_group)
      group_names <- names(n_by_group)
    }

    pct <- as.vector(prop_table) * 100
    se <- as.vector(se_table) * 100
    if(is.null(group_names)) group_names <- names(pct)
    total_n <- sum(ngroup)
    total_pct <- sum(pct)

    g_label_width <- max(nchar(c(group_names, "Total"))) + 2
    n_width <- 6
    pct_width <- 8
    se_width <- 6
    table_width <- g_label_width + n_width + pct_width + se_width

    cat("\n", strrep('-', table_width), "\n", sep = "")
    cat(sprintf("%-*s%-*s%-*s%-*s\n",
                g_label_width, "",
                n_width, "n",
                pct_width, "%",
                se_width, "SE"))
    for(i in seq_along(group_names)) {
      cat(sprintf("%-*s%-*d%-*s%-*s\n",
                  g_label_width, group_names[i],
                  n_width, ngroup[i],
                  pct_width, formatC(pct[i], digits=2, format="f"),
                  se_width, formatC(se[i], digits=2, format="f")))
    }
    cat(strrep('-', table_width), "\n")
    cat(sprintf("%-*s%-*d%-*s\n",
                g_label_width, "Total",
                n_width, total_n,
                pct_width, formatC(total_pct, digits=2, format="f")))
    cat(strrep('-', table_width), "\n")
  }

  cat("Data_n:", n_original, "\n")
  if(std_error_method == 'naive') {
    cat("Analysis_n:", n_analysis, "\n")
  }
  cat("Weight:", weight.info, "\n")
  cat("SE Method:", std_error_method, "\n")

  if(any(std_error_method %in% resample_methods) && !is.null(resample_summary)) {
    n_iterations <- additional_info$Value[additional_info$Metric == "n_iterations"]

    cat("\n")
    cat('- Resample Summary -')
    cat("\n")
    cat("Iteration_n:", n_iterations, "\n")
    cat(sprintf("%-12s\t%-7s\t%-4s\n", "Resample_n", "Mean", "SD"))
    cat(sprintf("%-12s\t%-7.1f\t%-7.2f\n", "", resample_summary[6,2], resample_summary[7,2]))
    cat(sprintf("%16s%-4s\t%-4s\t%-4s\t%-4s\t%-4s\n", "", "Min", "1Q", "Med", "3Q", "Max"))
    cat(sprintf("%16s%-4.0f\t%-4.0f\t%-4.0f\t%-4.0f\t%-4.0f\n",
                "",
                resample_summary[1,2], resample_summary[2,2],
                resample_summary[3,2], resample_summary[4,2], resample_summary[5,2]))
  }
  cat("\n")
}
