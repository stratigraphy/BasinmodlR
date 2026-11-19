# greenhouses.R -- open greenhouse locations for the Netherlands
#
# Top10NL (Kadaster, open data via PDOK) maps every glasshouse as a building polygon with
# typegebouw = "kas, warenhuis".  CBS used the same selection for its national glasshouse gas
# study (13.0 thousand ha in 2022, 3.9 billion m3 natural gas in 2021).  These helpers download
# the polygons for an area, merge neighbouring glasshouses into holdings (the 2018 report used
# a 15 m buffer) and give each holding a heat demand from its glass area.

#' Greenhouse polygons from Top10NL (PDOK, open data)
#'
#' Pages through the PDOK OGC API (\code{gebouw_vlak}) for a bounding box and keeps the buildings of
#' type \dQuote{kas, warenhuis}.  The API cannot filter on building type, so every building in the box is
#' transferred (about 25 thousand per 0.15 x 0.1 degrees in the Westland): keep the box to the
#' areas you need.  Needs internet access and the packages \pkg{sf} and \pkg{jsonlite}.
#' @param bbox \code{c(xmin, ymin, xmax, ymax)} in lon/lat (WGS84).
#' @param max_pages safety limit (1000 buildings per page).
#' @param verbose print progress.
#' @return an \code{sf} data frame (RD New, EPSG:28992) with \code{id}, \code{typegebouw}, \code{area_m2}.
#' @export
read_top10nl_greenhouses <- function(bbox, max_pages = 400, verbose = FALSE) {
  .need("sf")
  .need("jsonlite")
  url <- sprintf("https://api.pdok.nl/brt/top10nl/ogc/v1/collections/gebouw_vlak/items?f=json&limit=1000&bbox=%s",
                 paste(bbox, collapse = ","))
  out <- list()
  k <- 0
  while (!is.null(url) && k < max_pages) {
    txt <- paste(readLines(url, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    k <- k + 1
    meta <- jsonlite::fromJSON(txt, simplifyVector = FALSE)
    if (length(meta$features)) {
      tf <- tempfile(fileext = ".geojson")
      writeLines(txt, tf, useBytes = TRUE)
      g <- sf::read_sf(tf, quiet = TRUE)
      unlink(tf)
      g <- g[!is.na(g$typegebouw) & grepl("^kas", g$typegebouw), c("lokaal_id", "typegebouw")]
      if (nrow(g)) {
        out[[length(out) + 1]] <- g
      }
    }
    is_next <- logical(length(meta$links))
    for (j in seq_along(meta$links)) {
      is_next[j] <- identical(meta$links[[j]]$rel, "next")
    }
    nx <- meta$links[which(is_next)]
    url <- if (length(nx)) { nx[[1]]$href } else { NULL }
    if (verbose) {
      n_poly <- integer(length(out))
      for (j in seq_along(out)) {
        n_poly[j] <- nrow(out[[j]])
      }
      message(sprintf("page %d, %d greenhouse polygons so far", k, sum(n_poly)))
    }
  }
  if (k >= max_pages && !is.null(url)) {
    warning("max_pages reached; the box was not fully read.")
  }
  if (!length(out)) {
    return(sf::st_sf(id = character(), typegebouw = character(), area_m2 = numeric(), geometry = sf::st_sfc(crs = 28992)))
  }
  g <- do.call(rbind, out)
  g <- g[!duplicated(g$lokaal_id), ]
  g <- sf::st_transform(sf::st_set_crs(g, 4326), 28992)
  names(g)[names(g) == "lokaal_id"] <- "id"
  g$area_m2 <- as.numeric(sf::st_area(g))
  g
}

#' Heat demand of a greenhouse from its glass area
#'
#' Screening benchmark built from two open CBS numbers: 3.9 billion m3 natural gas for glasshouse horticulture in
#' 2021 and 13.0 thousand ha of glasshouse footprint (Top10NL, 2022), i.e. about 30 m3 gas per m2 of mapped
#' footprint, times the gas heating value (31.65 MJ/m3) and a boiler efficiency.  The footprint includes unheated
#' and warehouse glass, the gas includes combined heat and power, and the two years differ, so this is an
#' AVERAGE over the sector, not a figure for any holding: replace it with metered data where you have it.
#' @param area_m2 footprint area of the glass (m2).
#' @param gas_m3_per_m2 gas use per m2 of mapped footprint.
#' @param lhv_mj_m3 lower heating value of the gas (MJ/m3).
#' @param efficiency heat delivered per unit of fuel energy (default 0.9).
#' @return annual heat demand (MWh).
#' @export
greenhouse_heat_demand <- function(area_m2, gas_m3_per_m2 = 3.9e9 / 13.0e7, lhv_mj_m3 = 31.65, efficiency = 0.9) {
  area_m2 * gas_m3_per_m2 * lhv_mj_m3 * efficiency / 3600
}

#' Greenhouse holdings: merge neighbouring glasshouses and estimate their demand
#'
#' Glasshouses closer than \code{merge_m} are one holding (the 2018 report used a 15 m buffer); each holding is
#' a point (centroid of the merged footprint) with glass area, number of buildings and heat demand.
#' @param gh output of \code{\link{read_top10nl_greenhouses}}.
#' @param merge_m merge distance (m).
#' @param min_area_m2 holdings with less glass are dropped (default 2000 m2).
#' @param ... passed to \code{\link{greenhouse_heat_demand}}.
#' @return an \code{sf} point layer with \code{id, n_buildings, area_m2, annual_MWh}, usable as \code{clients} in
#'   \code{\link{screen_clients_gis}} (\code{demand_field = "annual_MWh"}).
#' @export
greenhouse_holdings <- function(gh, merge_m = 15, min_area_m2 = 2000, ...) {
  .need("sf")
  b <- sf::st_cast(sf::st_union(sf::st_buffer(sf::st_geometry(gh), merge_m / 2)), "POLYGON")
  grp <- sf::st_intersects(sf::st_centroid(sf::st_geometry(gh)), b)
  gid <- integer(length(grp))
  for (k in seq_along(grp)) {
    i <- grp[[k]]
    gid[k] <- if (length(i)) { i[1] } else { NA_integer_ }
  }
  by_gid <- split(gh$area_m2, gid)
  area <- numeric(length(by_gid))
  nb <- integer(length(by_gid))
  for (k in seq_along(by_gid)) {
    area[k] <- sum(by_gid[[k]])
    nb[k] <- length(by_gid[[k]])
  }
  names(area) <- names(by_gid)
  names(nb) <- names(by_gid)
  cen <- sf::st_centroid(b[as.integer(names(area))])
  d <- sf::st_sf(id = sprintf("GH%05d", seq_along(area)), n_buildings = as.integer(nb), area_m2 = as.numeric(area), geometry = cen)
  d$annual_MWh <- greenhouse_heat_demand(d$area_m2, ...)
  d[d$area_m2 >= min_area_m2, ]
}
