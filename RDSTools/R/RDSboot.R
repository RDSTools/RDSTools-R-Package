#' Bootstrap Resampling for Respondent Driven Sampling (RDS)
#'
#' @description
#' This function performs the resampling RDS sample data by bootstrapping edges
#' in recruitment trees or bootstrapping recruitment chains as a whole.
#'
#' @usage
#' RDSboot(
#'    respondent_id,
#'    seed_id,
#'    seed,
#'    recruiter_id,
#'    type,
#'    boot_n
#'    )
#'
#' @param respondent_id Vector (character or numeric); A variable indicating
#'   respondent ID
#' @param seed_id Vector (character or numeric); A variable indicating seed ID
#' @param seed Vector (character or numeric); A variable indicating whether a
#'   respondent is seed or not
#' @param recruiter_id Vector (character or numeric); A variable indicating
#'   recruiter ID
#' @param type Character; One of the three types of bootstrap methods: (1)
#'   ‘tree_uni’, (2) ‘tree_bi’, (3) ‘chain’
#'
#' @param boot_n Scalar; A specified number of bootstrap resamples
#'
#'@details
#'   In the ‘tree_uni’ method, \eqn{s} seeds are selected using Simple Random
#'   Sampling with Replacement (SRSWR) from all seeds. For each selected seed,
#'   this method (A) checks its recruit counts, (B) selects SRSWR of the
#'   recruits counts from all recruits identified in Step A, and
#'   (C) this method repeats Steps A and B for each sampled recruit in Step B. (D) Steps A, B, and C
#'   continue until reaching the last wave of each chain.
#'
#'   ‘tree_bi’ selects \eqn{s} nodes using SRSWR from anywhere in all
#'   recruitment chains as seeds. For each selected node, it (A) checks its
#'   connected nodes (i.e., both recruiters and recruits) and their count, (B) selects SRSWR of the
#'   same node count from all connected nodes identified in Step A, and (C) the method repeats
#'   Steps A and B for each selected node in Step B, but does not resample already resampled nodes.
#'   (D) Steps A, B, and C are repeated until reaching the end point of each chain (i.e., either the seed or the recruits of the last wave).
#'
#'   ‘chain’ selects \eqn{s} seeds using SRSWR from all seeds in the original
#'   sample, and then retains all nodes in the chains created by each of the
#'   resampled seeds.
#'
#'@return A data frame consisting of the following elements:
#'\describe{
#'   \item{ID}{Character vector; A variable indicating respondent ID}
#'   \item{BOOT_N}{Numeric vector; An indicator variable for each resample
#'     iteration}
#'}
#'
#' @examples
#' \dontrun{
#' data('RDSToolsToyData')
#'
#' # Preprocess data with RDSdata function
#' rds_data <- RDSdata(data = RDSToolsToyData,
#'                     unique_id = "ID",
#'                     redeemed_coupon = "CouponR",
#'                     issued_coupon = c("Coupon1",
#'                                       "Coupon2",
#'                                       "Coupon3"),
#'                     degree = "Degree")
#'
#' # Run RDSboot with rds_data
#' out <- RDSboot(respondent_id = rds_data$ID,
#'                seed_id = rds_data$S_ID,
#'                seed = rds_data$SEED,
#'                recruiter_id = rds_data$R_ID,
#'                type = 'chain',
#'                boot_n = 100)
#' out
#' }
#' @export


RDSboot <- function(respondent_id,
                    seed_id,
                    seed,
                    recruiter_id,
                    type,
                    boot_n) {
  data.boot <- as.data.frame(cbind(respondent_id, seed_id, seed,
                                   recruiter_id))
  results_bootstrap_RDS <- vector(mode = "list", boot_n)
  if (type == "chain") {
    chain <- function(data.boot) {
      empty.list <- list()
      df <- data.boot[which(data.boot$seed == 1), ]
      seed_id <- sample(df$respondent_id, nrow(df), replace = T)
      for (i in 1:length(seed_id)) {
        empty.list[[i]] <- data.boot[data.boot$seed_id ==
                                       seed_id[i], ]
      }
      data.df <- do.call(rbind, empty.list)
      return(data.df)
    }
    for (i in seq_len(boot_n)) {
      results_bootstrap_RDS[[i]] <- chain(data.boot)
    }
  }
  else if (type == "chain2") {
    chain2 <- function(data.boot) {
      bootstrap_list <- list()
      seeds_df <- data.boot[data.boot$seed == 1, ]
      if (nrow(seeds_df) == 0) {
        stop("There are no records where seed equals 1.")
      }
      data_df <- data.frame()
      i <- 1
      while (nrow(data_df) < nrow(data.boot)) {
        selected_seed <- sample(seeds_df$respondent_id,
                                1, replace = TRUE)
        bootstrap_list[[i]] <- data.boot[data.boot$seed_id ==
                                           selected_seed, ]
        data_df <- do.call(rbind, bootstrap_list)
        i <- i + 1
      }
      return(data_df)
    }
    for (i in seq_len(boot_n)) {
      results_bootstrap_RDS[[i]] <- chain2(data.boot)
    }
  }
  else if (type == "tree_uni") {
    tree_uni <- function(data.boot) {
      all_seeds <- data.boot[which(data.boot$seed == 1),
      ]
      seed_ids <- sample(all_seeds$respondent_id, size = nrow(all_seeds),
                         replace = TRUE)
      results <- list()
      for (i in 1:length(seed_ids)) {
        seed_recruits <- data.boot[data.boot$recruiter_id %in%
                                     seed_ids[i], ]
        r.recruits <- sample(seed_recruits$respondent_id,
                             size = nrow(seed_recruits), replace = TRUE)
        recruit_index_list <- match(r.recruits, seed_recruits$respondent_id) #
        results[[i]] <- seed_recruits[recruit_index_list,
        ] # this is needed to preserve duplicates
      }
      results <- do.call(rbind, results)
      full_recruitment_data <- results
      current_wave_ids <- full_recruitment_data$respondent_id
      while (length(current_wave_ids) > 0) {

        recruits_df <- list()
        # For each id in current wave, extract corresponding recruits, previously extracted without diplicates
        # This is important since sampling of the previous wave respondents is with replacement
        # data.boot[data.boot$recruiter_id %in% current_wave_ids, ] - this filters out only unique elements
        for (i in 1:length(current_wave_ids)) {
          recruits_df[[i]] <- data.boot[data.boot$recruiter_id %in% current_wave_ids[i], ]
        }
        # Combine all the data frames in the list into a single data frame
        recruits_df <- do.call(rbind, recruits_df)

        if (nrow(recruits_df) > 0) {
          r.recruits <- sample(recruits_df$respondent_id,
                               size = nrow(recruits_df), replace = TRUE)
          recruit_index_list <- match(r.recruits, recruits_df$respondent_id)
          new_recruits <- recruits_df[recruit_index_list,
          ]
          if (nrow(new_recruits) > 0) {
            full_recruitment_data <- rbind(full_recruitment_data,
                                           new_recruits)
            current_wave_ids <- new_recruits$respondent_id
          }
          else {
            current_wave_ids <- NULL
          }
        }
        else {
          current_wave_ids <- NULL
        }
      }
      seed_id <- list()
      for (i in 1:length(seed_ids)) {
        seed_id[[i]] <- data.boot[data.boot$respondent_id %in%
                                    seed_ids[i], ]
      }
      seed_id <- do.call(rbind, seed_id)
      results <- rbind(seed_id, full_recruitment_data)
      return(results)
    }
    for (i in seq_len(boot_n)) {
      results_bootstrap_RDS[[i]] <- tree_uni(data.boot)
    }
  }
  else if (type == "tree_uni2") {
    tree_uni2 <- function(data.boot) {
      all_seeds <- data.boot[which(data.boot$seed == 1), ] # to work with seeds separately

      results <- data.frame()   # Initialize an empty data frame for results


      while(nrow(results) < nrow(data.boot)) {  # Perform resampling until the total number of rows is at least that of the original data
        # Sample a seed ID

        # step 1 - SRSWR of 1 seed with replacement
        seed_ids <- sample(all_seeds$respondent_id, size = 1, replace = TRUE)

        # step 2 - finding first wave of recruits
        iteration_results <- list()
        for (i in 1:length(seed_ids)) {
          seed_recruits <- data.boot[data.boot$recruiter_id %in% seed_ids[i], ]
          r.recruits <- sample(seed_recruits$respondent_id, size = nrow(seed_recruits), replace = TRUE)
          recruit_index_list <- match(r.recruits, seed_recruits$respondent_id)
          iteration_results[[i]] <- seed_recruits[recruit_index_list, ]
        }
        full_recruitment_data <- do.call(rbind, iteration_results)

        # step 3 - finding recruits of the 1st wave recruits
        current_wave_ids <- full_recruitment_data$respondent_id # pass current recruits' IDs to a vector

        while (length(current_wave_ids) > 0) { # resample from the chain untill the current_wave_ids are exhausted
          # the functions essentially performs step 2 for each recruit and appends the resutls
          recruits_df <- list()
          for (i in 1:length(current_wave_ids)) {
            recruits_df[[i]] <- data.boot[data.boot$recruiter_id %in% current_wave_ids[i], ]
          }
          recruits_df <- do.call(rbind, recruits_df)

          if (nrow(recruits_df) > 0) {
            r.recruits <- sample(recruits_df$respondent_id, size = nrow(recruits_df), replace = TRUE)
            recruit_index_list <- match(r.recruits, recruits_df$respondent_id)
            new_recruits <- recruits_df[recruit_index_list, ]
            if (nrow(new_recruits) > 0) {
              full_recruitment_data <- rbind(full_recruitment_data, new_recruits)
              current_wave_ids <- new_recruits$respondent_id
            } else {
              current_wave_ids <- NULL
            }
          } else {
            current_wave_ids <- NULL
          }
        }
        seed_id_data <- data.boot[data.boot$respondent_id %in% seed_ids, ]
        iteration_results <- rbind(seed_id_data, full_recruitment_data)

        results <- rbind(results, iteration_results)
      }

      return(results)
    }
    for (i in seq_len(boot_n)) {
      results_bootstrap_RDS[[i]] <- tree_uni2(data.boot)
    }
  }
  else if (type == "tree_bi") {
    tree_bi <- function(data.boot) {
      # Step 1. Select first nodes, 10 by default, but can be a different number
      seeds_df <- data.boot[data.boot$seed == 1, ]
      starting_ids <- sample(data.boot$respondent_id, nrow(seeds_df), replace = TRUE)
      chains <- vector("list", length(starting_ids))
      names(chains) <- starting_ids

      # Step 2. For each ID find its connected IDs and perform SRSWR
      for (i in seq_along(starting_ids)) {
        current_ids <- starting_ids[i]
        previous_ids <- NULL
        chain <- c(current_ids)

        while (length(current_ids) > 0) {
          # Find all nodes connected to the current nodes
          forward_nodes <- c()
          backward_nodes <- c()

          # We need the loop here to find connected nodes, when we have similar nodes resulting from sampling with replacement
          # %in% operator returns only one match for a vector of duplicates
          # match operator returns an index - inconvenient
          # loop complicates the code, but returns connected node for each node in the current nodes, works with diplicated nodes

          # vector of previous_ids is completely refreshed for each subsequent  <<< current_ids = starting_ids[i] >>>>

          for (current_id in current_ids) {
            forward_nodes <- c(forward_nodes, data.boot[data.boot$recruiter_id == current_id, "respondent_id", drop = TRUE]) # forward nodes
            backward_nodes <- c(backward_nodes, data.boot[data.boot$respondent_id == current_id, "recruiter_id", drop = TRUE]) # backward nodes
          }

          connected_nodes <- c(forward_nodes, backward_nodes) # THIS HELPS TO GET RID OF ALREADY VISITED NODES

          next_nodes <- setdiff(connected_nodes, c(chain, previous_ids)) # THIS HELPS TO GET RID OF ALREADY VISITED NODES
          next_nodes <- next_nodes[!is.na(next_nodes)] # filter out NA chains

          if (length(next_nodes) == 0) break

          # Sample next nodes
          sampled_nodes <- sample(next_nodes, size = length(next_nodes), replace = TRUE)
          chain <- c(chain, sampled_nodes)

          # Update previous nodes
          previous_ids <- current_ids
          current_ids <- sampled_nodes
        }

        chains[[i]] <- chain
      }

      chains_df <- data.frame(chain_id = integer(), respondent_id = integer(), stringsAsFactors = FALSE)
      for (i in seq_along(chains)) {
        single_chain_df <- data.frame(chain_id = rep(names(chains)[i], length(chains[[i]])),
                                      respondent_id = chains[[i]], stringsAsFactors = FALSE)
        chains_df <- rbind(chains_df, single_chain_df)
      }
      results <- merge(chains_df, data.boot, by = "respondent_id")

      return(results)
    }

    for (i in seq_len(boot_n)) {
      results_bootstrap_RDS[[i]] <- tree_bi(data.boot)
    }
  }
  else if (type == "tree_bi2") {
    tree_bi2 = function(data.boot) {
      ### Step 1. INITIALIZE AN EMPTY DF Initialize and empty DF
      chains_df <- data.frame(chain_id = integer(), respondent_id = integer(), stringsAsFactors = FALSE)

      ### Step 2. Keep resampling untill n reaches the size of original data
      while(nrow(chains_df) < nrow(data.boot)) {
        starting_ids <- sample(data.boot$respondent_id, 1, replace = TRUE) ## sample one respondent
        chains <- vector("list", length(starting_ids))
        names(chains) <- starting_ids

        for (i in seq_along(starting_ids)) {
          current_ids <- starting_ids[i]
          previous_ids <- NULL
          chain <- c(current_ids)

          while (length(current_ids) > 0) {
            forward_nodes <- c()
            backward_nodes <- c()

            # We need the loop here to find connected nodes, when we have similar nodes resulting from sampling with replacement
            # %in% operator returns only one match for a vector of duplicates
            # match operator returns an index - inconvenient
            # loop complicates the code, but returns connected node for each node in the current nodes, works with diplicated nodes

            # vector of previous_ids is completely refreshed for each subsequent  <<< current_ids = starting_ids[i] >>>>

            for (current_id in current_ids) {
              forward_nodes <- c(forward_nodes, data.boot[data.boot$recruiter_id == current_id, "respondent_id", drop = TRUE]) # forward nodes
              backward_nodes <- c(backward_nodes, data.boot[data.boot$respondent_id == current_id, "recruiter_id", drop = TRUE]) # backward nodes
            }
            connected_nodes <- c(forward_nodes, backward_nodes) # THIS HELPS TO GET RID OF ALREADY VISITED NODES

            next_nodes <- setdiff(connected_nodes, c(chain, previous_ids)) # THIS HELPS TO GET RID OF ALREADY VISITED NODES
            next_nodes <- next_nodes[!is.na(next_nodes)]

            if (length(next_nodes) == 0) break

            # Sample next nodes
            sampled_nodes <- sample(next_nodes, size = length(next_nodes), replace = TRUE)
            chain <- c(chain, sampled_nodes)

            # Update previous nodes
            previous_ids <- current_ids
            current_ids <- sampled_nodes
          }

          chains[[i]] <- chain
        }

        for (i in seq_along(chains)) {
          single_chain_df <- data.frame(chain_id = rep(names(chains)[i], length(chains[[i]])),
                                        respondent_id = chains[[i]], stringsAsFactors = FALSE)
          chains_df <- rbind(chains_df, single_chain_df)
        }
      }
      results <- merge(chains_df, data.boot, by = "respondent_id")
      return(results)
    }
    for (i in seq_len(boot_n)) {
      results_bootstrap_RDS[[i]] <- tree_bi2(data.boot)
    }
  }
  else {
    warning("Specifcy one of six boostrap types")
  }
  results_bootstrap_RDS <- lapply(seq(results_bootstrap_RDS),
                                  function(x) `[[<-`(results_bootstrap_RDS[[x]], paste0("BOOT_N"),
                                                     value = x))
  results_bootstrap_RDS <- lapply(results_bootstrap_RDS, function(df) {
    data.frame(ID = df$respondent_id, BOOT_N = df$BOOT_N)
  })
  results_bootstrap_RDS <- do.call(rbind, results_bootstrap_RDS)
  return(results_bootstrap_RDS)
}




