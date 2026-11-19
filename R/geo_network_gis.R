# network_gis.R -- couple surface heat demand to the subsurface from GIS layers
#
# Buildings (polygons or points) and a street layer in, a routed network
# client out; screen_prospects() then couples it to every prospect.  The
# results (prospects, connected buildings, distribution network, transmission
# mains) go back to QGIS as GeoPackage layers.

#' Default building classes and demand coefficients
#'
#' Used by \code{\link{network_client_gis}} when the buildings carry no demand of their own.
#' Specific demand (kWh/m2 floor area/yr), storeys, domestic-hot-water share and the probability
#' that a building of the class connects. Illustrative Dutch-style values: replace them with local ones.
#' @return a data frame.
#' @export
network_demand_defaults <- function() {
  data.frame(class = c("house", "apartment", "commercial", "public"),
             specific_demand = c(125, 105, 95, 110), levels = c(2, 4, 1, 2),
             dhw_fraction = c(0.18, 0.22, 0.06, 0.10), heated_fraction = c(0.85, 0.85, 0.80, 0.85),
             connect_probability = c(0.40, 0.85, 0.55, 0.90))
}

#' Default capital cost and finance assumptions of a network client
#' @param what \code{"capex"} or \code{"finance"}.
#' @return a named list; override single entries via the \code{capex}/\code{finance} arguments of
#'   \code{\link{network_client_gis}}.
#' @export
network_cost_defaults <- function(what = c("capex", "finance")) {
  what <- match.arg(what)
  if (what == "capex") {
    list(c_hx = 100, c_boiler = 75, c_building = 1.5e6, c_substation_fixed = 3500,
        c_substation_per_kW = 80, c_metering = 800, c_internal_works = 1200, contingency = 0.15,
        development = 0.08, esp_cost = 500e3, testing_cost = 400e3, exploration_cost = 1.0e6)
  } else {
    list(lifetime_years = 30, drilling_years = 2, lagging_years = 1, heat_price = 30,
        electricity_price = 0.20, opex_fixed_rate = 0.03, pump_refurbishment = 0.3,
        pump_replacement_years = 6, tax_rate = 0.258, discount_rate = 0.05, depreciation_years = 15,
        subsidy_rate = 0, fuel_price = 45, boiler_efficiency = 0.92, carbon_price = 80,
        emission_factor = 0.20)
  }
}

#' Heat-network client from GIS building and street layers
#'
#' The surface side of the coupling, end to end: building demand is estimated (or read from a field),
#' the network is routed on the street layer and pruned to the clients a doublet can serve, and the
#' distribution network is designed and costed. \code{\link{screen_prospects}} then connects every
#' prospect to the energy centre with a routed transmission main, matches production temperature to the
#' network supply temperature, sizes the doublet to the demand it can carry and builds the cost bottom-up
#' (wells, plant, network by pipe diameter, transmission, connections).
#'
#' Demand: if \code{demand_field} is given (annual MWh per building) it is used as is. Otherwise buildings
#' are classified from the OSM-style fields (\code{building, amenity, shop}; untyped ones by footprint size),
#' floor area from footprint and storeys, demand from the class coefficients
#' (\code{\link{network_demand_defaults}}) and, if a construction year is present, scaled by age.
#' @param buildings,streets paths or \code{sf} objects (buildings polygons or points; streets lines).
#' @param crs projected CRS in metres, e.g. \code{"EPSG:28992"}; must be the CRS of the prospects.
#' @param plant energy centre: \code{c(x, y)}, an \code{sf} point, or \code{NULL} for the demand-weighted
#'   centre of the densest quartile.
#' @param fields named vector mapping standard names (\code{building, amenity, shop, levels, height,
#'   start_date, footprint_m2}) to your field names.
#' @param demand_field optional field with annual heat demand (MWh/yr) per building.
#' @param demand table of class coefficients (\code{\link{network_demand_defaults}}).
#' @param t_mean,t_amplitude,t_design climate: annual mean and amplitude of air temperature and the design
#'   temperature (degC).
#' @param t_supply,t_return,hx_approach,t_ground network temperatures (degC, K).
#' @param design_capacity_kW doublet capacity the market is cut to (see \code{\link{client_heat_network}}); \code{NULL}
#'   uses a linear-heat-density threshold instead.
#' @param geo_fraction,min_demand_MWh,max_distance_m,lhd_threshold market selection (see \code{\link{client_heat_network}}).
#' @param cost_a,cost_b,service_cost_per_m trench cost per metre = a + b * DN; service pipe per metre.
#' @param capex,finance lists overriding entries of \code{\link{network_cost_defaults}}.
#' @param name client name.
#' @param ... further arguments of \code{\link{client_heat_network}}.
#' @return a \code{gx_client_network} with attribute \code{crs}.
#' @export
network_client_gis <- function(buildings, streets, crs, plant = NULL, fields = character(),
                               demand_field = NULL, demand = network_demand_defaults(),
                               t_mean = 10.5, t_amplitude = 7.5, t_design = -10,
                               t_supply = 75, t_return = 40, hx_approach = 4, t_ground = 10,
                               design_capacity_kW = NULL, geo_fraction = 0.55,
                               min_demand_MWh = 10, max_distance_m = 2000, lhd_threshold = 1,
                               cost_a = 900, cost_b = 3.2, service_cost_per_m = 450,
                               capex = list(), finance = list(), name = "GIS heat network", ...) {
  .need("sf")
  crs <- sf::st_crs(crs)
  bl <- if (inherits(buildings, "sf")) { buildings } else { .st_read2(buildings, NULL) }
  outl <- NULL
  b <- buildings_from_gis(bl, crs = crs, fields = fields)
  outl <- attr(b, "outlines")
  if (!is.null(outl)) {
    names(outl)[names(outl) == "id"] <- "osm_id"
  }
  st <- streets_from_gis(if (inherits(streets, "sf")) { streets } else { .st_read2(streets, NULL) }, crs = crs)
  b$footprint_m2[is.na(b$footprint_m2)] <- 100
  num <- function(v) suppressWarnings(as.numeric(v))
  b$levels <- num(b$levels)
  b$height <- num(b$height)
  b$start_date <- num(substr(as.character(b$start_date), 1, 4))
  if (!is.null(demand_field)) {
    at <- sf::st_drop_geometry(bl)
    if (!demand_field %in% names(at)) {
      stop("Field `", demand_field, "` not found in the buildings layer.")
    }
    b$class <- "given"
    b$demand_MWh_yr <- num(at[[demand_field]])
    b$connect_probability <- 1
    b$demand_MWh_yr[!is.finite(b$demand_MWh_yr)] <- 0
    b$demand_contracted_MWh_yr <- b$demand_MWh_yr
    dhw <- 0.2
  } else {
    b$building[is.na(b$building)] <- "yes"
    b <- classify_buildings(
      b, rules = list(house = c("house", "terrace", "detached", "semidetached_house", "bungalow"),
                      apartment = c("apartments", "residential", "dormitory"),
                      commercial = c("commercial", "retail", "office", "industrial", "warehouse",
                                     "supermarket", "hotel", "manufacture"),
                      public = c("school", "kindergarten", "hospital", "church", "civic", "public",
                                 "government", "sports_hall", "college", "university")),
      amenity_rules = list(public = c("school", "kindergarten", "hospital", "community_centre",
                                      "place_of_worship", "library", "townhall", "nursing_home")),
      shop_class = "commercial", default = "unknown",
      exclude = c("houseboat", "garage", "garages", "shed", "roof", "carport", "hut", "container",
                  "construction", "transformer_tower"))
    b <- infer_class_by_size(b, "unknown", breaks = c(150, 600), classes = c("house", "apartment", "commercial"))
    dt <- do.call(demand_table, as.list(demand))
    b <- estimate_demand(b, dt)
    if (any(is.finite(b$start_date))) {
      b <- adjust_demand_by_age(b, breaks = c(1945, 1975, 1992, 2006, 2015),
                              factors = c(1.15, 1.00, 0.80, 0.62, 0.48, 0.35))
    }
    dhw <- stats::weighted.mean(demand$dhw_fraction[match(b$class, demand$class)], b$demand_MWh_yr, na.rm = TRUE)
    if (!is.finite(dhw)) {
      dhw <- 0.2
    }
  }
  b <- b[is.finite(b$demand_MWh_yr) & b$demand_MWh_yr > 0, , drop = FALSE]
  if (!"demand_contracted_MWh_yr" %in% names(b)) {
    NULL
  }
  pxy <- if (is.null(plant)) { NULL } else if (inherits(plant, "sf"))
    { unname(sf::st_coordinates(sf::st_transform(sf::st_geometry(plant)[1], crs))[1, 1:2]) } else { as.numeric(plant)[1:2] }
  cap <- utils::modifyList(network_cost_defaults("capex"), capex)
  fin <- utils::modifyList(network_cost_defaults("finance"), finance)
  cl <- client_heat_network(name, b, st, outl,
          climate = climate_spec(t_mean = t_mean, t_amplitude = t_amplitude, t_heating_limit = 15,
                                 t_design = t_design, t_daily_amplitude = 3, synoptic_sd = 3.4),
          dhw_fraction = dhw, t_supply = t_supply, t_return = t_return, hx_approach = hx_approach,
          t_ground = t_ground, plant_xy = pxy, min_demand_MWh = min_demand_MWh,
          max_distance_m = max_distance_m, lhd_threshold = lhd_threshold, individual_flh = 1800,
          cost_a = cost_a, cost_b = cost_b, service_cost_per_m = service_cost_per_m,
          capex = cap, finance = fin, geo_fraction = geo_fraction,
          design_capacity_kW = design_capacity_kW, ...)
  attr(cl, "crs") <- crs$wkt
  cl
}

#' Write the results of a network screening for QGIS
#'
#' One GeoPackage with the layers \code{prospects} (ranked results), \code{clients} (the connected
#' buildings with demand), \code{network} (distribution pipes with diameter and load), \code{transmission}
#' (routed main from each of the best \code{top_n} prospects to the energy centre) and \code{plant}.
#' @param screen a ranked \code{gx_screen} from \code{\link{screen_prospects}} on a network client.
#' @param file output \code{.gpkg}.
#' @param top_n number of best prospects whose transmission main is written.
#' @return the file path, invisibly.
#' @export
write_network_results_gis <- function(screen, file, top_n = 3) {
  .need("sf")
  cl <- screen$client
  crs <- sf::st_crs(attr(cl, "crs"))
  if (is.na(crs)) {
    stop("The client has no CRS; build it with network_client_gis().")
  }
  unlink(file)
  r <- screen$results
  pts <- sf::st_as_sf(r, coords = c("x", "y"), crs = crs, remove = FALSE)
  sf::st_write(pts, file, layer = "prospects", quiet = TRUE)
  c0 <- cl$clients
  keep <- intersect(c("osm_id", "class", "footprint_m2", "demand_MWh_yr", "demand_contracted_MWh_yr", "peak_kW"), names(c0))
  sf::st_write(sf::st_as_sf(c0[, c(keep, "x", "y")], coords = c("x", "y"), crs = crs), file, layer = "clients", quiet = TRUE, append = TRUE)
  e <- cl$network$edges
  if (nrow(e)) {
    ln <- vector("list", nrow(e))
    for (i in seq_len(nrow(e))) {
      ln[[i]] <- sf::st_linestring(matrix(c(e$x0[i], e$x1[i], e$y0[i], e$y1[i]), 2))
    }
    ed <- e[, intersect(c("length_m", "highway", "load_kW", "n_clients", "dn_mm", "velocity_ms", "mass_flow_kg_s"), names(e))]
    sf::st_write(sf::st_sf(ed, geometry = sf::st_sfc(ln, crs = crs)), file, layer = "network", quiet = TRUE, append = TRUE)
  }
  ok <- r[!is.na(r$rank), ]
  ok <- ok[order(ok$rank), ]
  ok <- utils::head(ok, top_n)
  tl <- list()
  ti <- list()
  for (i in seq_len(nrow(ok))) {
    rt <- screen$details[[ok$id[i]]]$route
    if (is.null(rt)) {
      next
    }
    sg <- rt$segments
    for (k in seq_len(nrow(sg))) {
      tl[[length(tl) + 1]] <- sf::st_linestring(matrix(c(sg$x0[k], sg$x1[k], sg$y0[k], sg$y1[k]), 2))
      ti[[length(ti) + 1]] <- data.frame(prospect = ok$id[i], rank = ok$rank[i], length_m = rt$length_m)
    }
  }
  if (length(tl)) {
    sf::st_write(sf::st_sf(do.call(rbind, ti), geometry = sf::st_sfc(tl, crs = crs)), file,
                               layer = "transmission", quiet = TRUE, append = TRUE)
  }
  sf::st_write(sf::st_as_sf(data.frame(name = cl$name, x = cl$plant_xy[1], y = cl$plant_xy[2]),
                            coords = c("x", "y"), crs = crs), file, layer = "plant", quiet = TRUE, append = TRUE)
  invisible(file)
}
