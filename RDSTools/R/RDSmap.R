#' Mapping Respondent Locations in Respondent Driven Sampling (RDS) Sample Data Overlaying with Recruitment Chains
#'
#' @description
#' This function creates an interactive Leaflet map that displays RDS
#' recruitment chains by plotting seed participants and their recruits with
#' connecting lines.
#'
#' @usage
#' RDSmap(
#'     data,
#'     lat,
#'     long,
#'     wave = NULL,
#'     seed_color = "navy",
#'     seed_radius = 3,
#'     recruit_color = "darkorange",
#'     recruit_radius = 3,
#'     line_color = "black",
#'     line_weight = 1,
#'     line_type = NULL,
#'     legend = FALSE,
#'     legend_title = NULL
#'    )
#'
#' @param data Data frame; The output from RDSdata with geographic coordinates
#'   (latitude and longitude) of respondents.
#' @param Latitude Numeric vector; Latitude coordinates
#' @param Longitude Numeric vector; Longitude coordinates
#' @param wave Numeric vector; Recruitment waves to display. The default is all
#'   waves, starting from wave 0.
#' @param n.seeds Numeric scalar; The number of seeds to display. The default
#'   is all seeds.
#' @param seed_color Character; Color of seed circle markers. The default is
#'   navy.
#' @param seed_radius Numeric scalar; Size of seed circle markers. The default
#'   is 5.
#' @param recruit_color Character; Color of recruit circle markers. The default
#'   is darkorange.
#' @param recruit_radius Numeric scalar; Size of recruit circle markers. The
#'   default is 3.
#' @param line_color Character; Color of edges (i.e., lines connecting seeds
#'   and recruits). The default is black.
#' @param line_weight Numeric scalar; Thickness of edges. The default is 5.
#' @param line_type Character; Style of edges. The default is dashArray.
#' @param legend Logical; If TRUE, displays a legend showing seed and recruit
#'   colors. The default is FALSE.
#' @param legend_title Character; Title for the legend when legend = TRUE. If
#'   NULL, defaults to "RDS Map". Ignored when legend = FALSE.
#'
#' @return A Leaflet map with seeds and recruits. Recruits from each seed are
#'   connected by black lines.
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
#' # Build a map using data preprocessed by RDSdata
#' out <- RDSmap(rds_data,
#'               Latitude,
#'               Longitude,
#'               wave = c(1:3),
#'               seed_color = "navy",
#'               seed_radius = 3,
#'               recruit_color = "darkorange",
#'               recruit_radius = 3,
#'               line_color = "black",
#'               line_weight = 1,
#'               line_type = '5,6',
#'               legend = TRUE,
#'               legend_title = "New Name")
#' out
#' }
#' @export



RDSmap <- function(
    data,
    lat,
    long,
    wave = NULL,
    seed_color = "navy",
    seed_radius = 3,
    recruit_color = "darkorange",
    recruit_radius = 3,
    line_color = "black",
    line_weight = 1,
    line_type = NULL,
    legend = FALSE,
    legend_title = NULL
) {
  latitude <- deparse(substitute(lat))
  longitude <- deparse(substitute(long))

  if (is.null(wave)) {
    wave <- c(0:max(data$WAVE))
  }

  seeds <- data[!duplicated(data$S_ID), ]

  wave_respondents <- data[data$WAVE %in% wave, ]

  wave_respondents <- wave_respondents[wave_respondents$WAVE > 0, ] # prevents overlapping

  map <- leaflet() %>%
    addTiles()

  for (seed in 1:nrow(seeds)) {
    seed_lat <- seeds[seed, latitude]
    seed_lon <- seeds[seed, longitude]
    seed_id <- seeds[seed, "S_ID"]
    wave_recruits <- wave_respondents[wave_respondents$S_ID == seed_id, ]

    for (recruit in 1:nrow(wave_recruits)) {
      recruit_lat <- wave_recruits[recruit, latitude]
      recruit_lon <- wave_recruits[recruit, longitude]

      map = map %>%
        addPolylines(
          lat = c(seed_lat, recruit_lat),
          lng = c(seed_lon, recruit_lon),
          color = line_color,
          weight = line_weight,
          opacity = 1,
          dashArray = line_type
        )
    }
  }

  map <- map %>%
    addCircleMarkers(
      data = seeds,
      lat = ~get(latitude),
      lng = ~get(longitude),
      fillColor = seed_color,
      fillOpacity = 1,
      radius = seed_radius,
      stroke = FALSE,
      weight = 0,
      opacity = 0,
      color = seed_color,
      label = ~paste("Seed", S_ID)
    )

  map <- map %>%
    addCircleMarkers(
      data = wave_respondents,
      lat = ~get(latitude),
      lng = ~get(longitude),
      fillColor = recruit_color,
      fillOpacity = 1,
      radius = recruit_radius,
      stroke = FALSE,
      label = ~paste("Seed", S_ID, "- Respondent", R_ID)
    )

  # Add legend only if legend = TRUE
  if (legend) {
    # Set default title if not provided
    if (is.null(legend_title)) {
      legend_title <- "RDS Map"
    }

    only_seeds <- nrow(wave_respondents) == 0

    if (only_seeds) {
      # Legend with seeds only, helpful when wave = 0
      map <- map %>%
        addLegend(
          position = "topright",
          colors = seed_color,
          labels = "Seeds",
          title = legend_title,
          opacity = 1
        ) %>%
        prependContent(tags$style("
          .info.legend { font-size: 18px !important; padding: 12px 18px !important; }
          .info.legend i {
            width: 28px !important;
            height: 28px !important;
            border-radius: 50% !important;
          }
        "))
    } else {
      # Legend with both seeds and recruits
      map <- map %>%
        addLegend(
          position = "topright",
          colors = c(seed_color, recruit_color),
          labels = c("Seeds", "Recruits"),
          title = legend_title,
          opacity = 1
        ) %>%
        prependContent(tags$style("
          .info.legend { font-size: 18px !important; padding: 12px 18px !important; }
          .info.legend i {
            width: 28px !important;
            height: 28px !important;
            border-radius: 50% !important; # legend - seed\recruit symbols
          }
        "))
    }
  }

  return(map)
}

