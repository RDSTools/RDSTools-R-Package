#' Visualization of Recruitment Chains/Networks in Respondent Driven Sampling (RDS) Sample Data
#'
#' @description
#' This function creates a network graph visualization of RDS recruitment
#' chains, displaying seeds and recruits as nodes connected by edges. Nodes are
#' colored by a categorical variable to visualize group patterns within the
#' recruitment network.
#'
#' @usage
#' RDSnetgraph(
#'    data,
#'    variable,
#'    title = NULL,
#'    vertex_size_seed = 8,
#'    vertex_size = 5,
#'    edge_width = 2,
#'    legend_cex = 1.3,
#'    legend_pt_cex = 2,
#'    x.intersp = 0.8,
#'    y.intersp = 0.8,
#'    КВcolors = NULL
#'    )
#'
#' @param data Data frame; The output from RDSdata
#' @param variable Character vector; Categorical variable of interest. For
#'   space considerations, make sure to use short character values for the
#'   categories.
#' @param title Character vector; A user-specified title for the network plot.
#'   The default is an empty title.
#' @param vertex_size_seed Numeric scalar; Size of the vertices representing
#'   seeds in the plot. The default is 8.
#' @param vertex_size Numeric scalar; Size of non-seed vertices in the plot.
#'   The default is 5.
#' @param edge_width Numeric scalar; Thickness of edges (connections) in the
#'   plot. The default is 2.
#' @param legend_cex Numeric scalar; Legend text size. The default is 1.3.
#' @param legend_pt_cex Numeric scalar; Legend symbol size. The default is 2.
#' @param x.intersp Numeric scalar; Horizontal spacing between legend symbols
#'   and their labels, as well as between symbols. The default is 0.8.
#' @param y.intersp Numeric scalar; Vertical spacing between legend rows. The
#'   default is 0.8.
#' @param color Character vector; Group colors. If not specified, then,
#'   depending on the number of groups, default colors are selected.
#'
#' @return An igraph plot object visualizing the recruitment network where
#'   nodes represent participants (colored by the specified variable), with
#'   larger nodes indicating seeds, smaller nodes indicating recruits, and
#'   edges showing recruitment connections.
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
#' # Construct a netgraph by group using data preprocessed by RDSdata
#' out <- RDSnetgraph(rds_data,
#'                    Sex,
#'                    title = 'Recruitment Chain by Sex',
#'                    vertex_size_seed = 8,
#'                    vertex_size = 5,
#'                    edge_width = 2,
#'                    legend_cex = 1.3,
#'                    legend_pt_cex = 2,
#'                    x.intersp = 0.8,
#'                    y.intersp = 0.8,
#'                    colors = c('Red', 'Blue'))
#' out
#' }
#' @export


RDSnetgraph <- function (
   data,
   variable,
   title = NULL,
   vertex_size_seed = 8,
   vertex_size = 5,
   edge_width = 2,
   legend_cex = 1.3,
   legend_pt_cex = 2,
   x.intersp = 0.8,
   y.intersp = 0.8,
   colors = NULL
) {
  variable <- deparse(substitute(variable))
  plot_df <- data[,c('R_ID', 'ID', 'ID', 'SEED', variable)]
  colnames(plot_df) <- c('from', 'to', 'id', 'seed', 'factor')

  na_count <- sum(is.na(plot_df$factor))
  levels <- plot_df$factor[!is.na(plot_df$factor)] |> unique() |> na.omit() |> sort()

  if (is.null(colors)) {
    color_mapping <- brewer.pal(max(3, length(levels)+1), "Set1")[1:length(levels)]
  } else {
    if (length(colors) != length(levels)) {
      stop(paste0('Number of colors (', length(colors),
                  ') must equal number of factor levels (', length(levels),
                  '). Factor levels are: ', paste(levels, collapse = ', ')))
    }
    color_mapping <- colors
  }

  if (length(levels) > 4) {
    stop('RDSplot does not accept factor variables with more than 4 categories')
  } else {
    opar <- par(family = "serif")

    edges <- plot_df[, c("from", "to")]
    edges <- na.omit(edges)
    vertices <- plot_df[, c("id", "seed", "factor")]

    p <- graph_from_data_frame(d = edges, vertices = vertices, directed = FALSE) %>%
      plot(
        ., main = title,
        vertex.label = NA,
        vertex.size = ifelse(V(.)$seed == 1, vertex_size_seed, vertex_size),
        vertex.color = factor(
          V(.)$factor,
          levels = levels,
          labels = color_mapping
        ) |> as.character(),
        edge.color = "black",
        edge.width = edge_width
      )
    legend(
      x = -1.2, y = -0.7,
      xjust = 0.5, yjust = 0.5,
      legend = if(length(levels) == 1) c("Seed", "Not seed") else levels,
      pch = 21,
      col = "black",
      pt.bg = color_mapping,
      pt.cex = legend_pt_cex,
      cex = legend_cex,
      bty = "n",
      ncol = 1,
      x.intersp = x.intersp,
      y.intersp = y.intersp
    )
    return(p)
  }
}






