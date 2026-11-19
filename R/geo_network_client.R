# network_client.R -- a heat-network client built from real buildings and
# streets, coupled to each prospect through the surface model in
# the doublet engine (demand estimation, street routing, pipe sizing,
# subsurface/surface coupling and design-driven CAPEX).
#
# What changes compared with client_heat_demand():
# * demand comes from a building stock, not from a peak and an annual total
# * the network is ROUTED on the street graph and pruned by linear heat
# density, so pipe length is a result, not an assumption
# * the geothermal site is NOT the energy centre: each prospect gets a
# transmission main routed through the streets to the energy centre
# * cost is built bottom-up (wells, plant, network by diameter,
# transmission, connections) and then feeds the cash flow

.req_names <- function(x, need, what) {
  miss <- setdiff(need, names(x))
  if (length(miss)) {
    stop("`", what, "` is missing: ", paste(miss, collapse = ", "), call. = FALSE)
  }
}

#' Heat-network client from a building stock and a street network
#'
#' Prepares everything that does not depend on where the doublet is: it
#' selects and routes the clients, prunes the network to a minimum linear heat
#' density, builds the hourly load profile, designs and costs the distribution
#' network, and stores the street graph so that every prospect can later be
#' connected to the energy centre by a routed transmission main.
#'
#' Buildings must already carry demand (see
#' \code{classify_buildings}, \code{estimate_demand}), i.e.
#' columns \code{x, y, class, demand_MWh_yr, connect_probability}. Streets need
#' \code{osm_id, seq, x, y}. All coordinates are projected metres in ONE CRS,
#' the same CRS as the prospects. \code{\link{buildings_from_gis}} and
#' \code{\link{streets_from_gis}} produce these from QGIS layers.
#'
#' @param name client name.
#' @param buildings,streets,outlines the building stock (with demand), street
#'   centrelines, and optional building polygons (\code{osm_id, x, y}) for maps.
#' @param climate a \code{climate_spec}.
#' @param dhw_fraction share of demand that is domestic hot water.
#' @param t_supply,t_return,hx_approach,t_ground network temperatures and
#'   heat-exchanger approach (degC, K); see \code{surface_spec}.
#' @param plant_xy energy-centre location; \code{NULL} sites it automatically
#'   at the demand-weighted centroid of the densest quartile of 100 m cells.
#' @param min_demand_MWh,max_distance_m candidate-client filters.
#' @param lhd_threshold minimum linear heat density for pruning (MWh/(m yr)).
#' @param individual_flh full-load hours of a single connection.
#' @param cost_a,cost_b,service_cost_per_m trench cost per m = a + b * DN, and
#'   service-pipe cost per metre.
#' @param capex named list with \code{c_hx, c_boiler, c_building,
#'   c_substation_fixed, c_substation_per_kW, c_metering, c_internal_works,
#'   contingency, development, esp_cost, testing_cost, exploration_cost}.
#' @param finance named list with \code{lifetime_years, drilling_years,
#'   lagging_years, heat_price, electricity_price, opex_fixed_rate,
#'   pump_refurbishment, pump_replacement_years, tax_rate, discount_rate,
#'   depreciation_years, subsidy_rate, fuel_price, boiler_efficiency,
#'   carbon_price, emission_factor}.
#' @param design_capacity_kW optional. If given, the market is chosen to match one doublet of this
#'   thermal capacity (densest clients first) instead of a fixed density threshold: use it where the
#'   heat market is much larger than the reservoir can serve (e.g. Dutch cities).
#' @param geo_fraction geothermal capacity the doublet is sized to, as a
#'   fraction of the system design peak (the pump pressure is solved for it,
#'   within the design's pressure bracket).
#' @param detour_factor multiplier on straight-line length for the part of a
#'   transmission route that is NOT on the street graph.
#' @param max_snap_m a prospect further than this from the nearest street node
#'   has its off-graph leg inflated by \code{detour_factor}.
#' @param transmission_basis \code{"system_peak"} (series arrangement: the whole
#'   network flow passes the wellsite exchanger, as assumed by the coupling) or
#'   \code{"geo_capacity"} (parallel: only the geothermal flow is piped).
#' @param transmission_surface_factor multiplier on transmission trench cost
#'   (e.g. 0.7 in open country, 1.6 under asphalt).
#' @param min_geo_share minimum geothermal share of annual heat for a prospect
#'   to \code{meets_criteria}.
#' @return a \code{gx_client_network}.
#' @export
client_heat_network <- function(name, buildings, streets, outlines = NULL, climate,
                                dhw_fraction, t_supply, t_return, hx_approach, t_ground,
                                plant_xy = NULL, min_demand_MWh, max_distance_m,
                                lhd_threshold, individual_flh,
                                cost_a, cost_b, service_cost_per_m,
                                capex, finance, geo_fraction,
                                detour_factor = 1.3, max_snap_m = 300,
                                transmission_basis = c("system_peak", "geo_capacity"),
                                transmission_surface_factor = 1,
                                min_geo_share = 0.5, design_capacity_kW = NULL) {
  transmission_basis <- match.arg(transmission_basis)
  .req_names(capex, c("c_hx", "c_boiler", "c_building", "c_substation_fixed",
                      "c_substation_per_kW", "c_metering", "c_internal_works",
                      "contingency", "development", "esp_cost", "testing_cost",
                      "exploration_cost"), "capex")
  .req_names(finance, c("lifetime_years", "drilling_years", "lagging_years", "heat_price",
                        "electricity_price", "opex_fixed_rate", "pump_refurbishment",
                        "pump_replacement_years", "tax_rate", "discount_rate",
                        "depreciation_years", "subsidy_rate", "fuel_price",
                        "boiler_efficiency", "carbon_price", "emission_factor"), "finance")
  .req_names(buildings, c("x", "y", "class", "demand_MWh_yr", "connect_probability"), "buildings")
  stopifnot(geo_fraction > 0, geo_fraction <= 1)

  surf <- surface_spec(t_supply, t_return, hx_approach, t_ground,
                       boiler_efficiency = finance$boiler_efficiency)
  dn <- dn_series_en253()

  # Energy centre
  if (is.null(plant_xy)) {
    dens <- rasterise_sum(buildings$x, buildings$y, buildings$demand_MWh_yr, cell = 100)
    thr <- stats::quantile(dens$z[dens$z > 0], 0.75)
    hot <- which(dens$z >= thr, arr.ind = TRUE)
    wt <- dens$z[dens$z >= thr]
    plant_xy <- c(sum(dens$xs[hot[, 1]] * wt) / sum(wt), sum(dens$ys[hot[, 2]] * wt) / sum(wt))
  }

  # Candidates, routing and density pruning
  cand <- select_clients(buildings, min_demand_MWh = min_demand_MWh,
                         plant_xy = plant_xy, max_distance_m = max_distance_m)
  if (!nrow(cand)) {
    stop("No candidate clients within reach of the energy centre.")
  }
  g <- graph_largest_component(build_street_graph(streets))
  snap_c <- snap_to_graph(cand$x, cand$y, g)
  snap_p <- snap_to_graph(plant_xy[1], plant_xy[2], g)
  if (is.null(design_capacity_kW)) {
    pr <- prune_network_by_density(g, snap_p$node, snap_c$node,
                                   cand$demand_contracted_MWh_yr, threshold = lhd_threshold)
  } else {
    # reservoir-limited market: serve the densest slice that one doublet of
    # `design_capacity_kW` can carry as `geo_fraction` of the design peak
    flh_sys <- heat_load_profile(1000, dhw_fraction, climate)$full_load_hours
    target_MWh <- design_capacity_kW / geo_fraction * flh_sys / 1000
    pr <- select_market_for_capacity(g, snap_p$node, snap_c$node,
                                     cand$demand_contracted_MWh_yr, annual_target_MWh = target_MWh)
    lhd_threshold <- pr$threshold
  }
  clients <- cand[pr$keep, , drop = FALSE]
  if (!nrow(clients)) {
    stop("Density pruning removed every client; lower `lhd_threshold`.")
  }
  clients$peak_kW <- client_peak_load(clients$demand_contracted_MWh_yr, individual_flh)

  annual <- sum(clients$demand_contracted_MWh_yr)
  load <- heat_load_profile(annual, dhw_fraction, climate)
  net <- design_network(streets, clients, clients$peak_kW, plant_xy,
                        delta_t = surf$delta_t, dn_series = dn,
                        cost_a = cost_a, cost_b = cost_b,
                        service_cost_per_m = service_cost_per_m, v_max = 2.5, r_max = 150)

  structure(list(
    type = "network", name = name,
    surface = surf, climate = climate, dhw_fraction = dhw_fraction,
    plant_xy = unname(plant_xy), plant_node_xy = c(g$nodes$x[snap_p$node], g$nodes$y[snap_p$node]),
    graph = g, plant_node = snap_p$node, sp = dijkstra(g, snap_p$node),
    buildings = buildings, streets = streets, outlines = outlines,
    candidates = cand, clients = clients, network = net, load = load, dn = dn,
    n_candidates = nrow(cand), n_clients = net$n_reached, annual_MWh = annual,
    lhd_threshold = lhd_threshold, prune = pr, individual_flh = individual_flh,
    cost_a = cost_a, cost_b = cost_b, service_cost_per_m = service_cost_per_m,
    capex = capex, finance = finance, geo_fraction = geo_fraction,
    detour_factor = detour_factor, max_snap_m = max_snap_m,
    transmission_basis = transmission_basis,
    transmission_surface_factor = transmission_surface_factor,
    min_geo_share = min_geo_share,
    heat_price = finance$heat_price
  ), class = c("gx_client_network", "gx_client"))
}

#' @export
print.gx_client_network <- function(x, ...) {
  cat(sprintf("<gx_client_network> %s\n", x$name))
  cat(sprintf("  network temperatures : %.0f / %.0f degC (HX approach %.0f K)\n",
              x$surface$t_supply, x$surface$t_return, x$surface$hx_approach))
  cat(sprintf("  clients              : %d of %d candidates (pruned at %.1f MWh/m/yr)\n",
              x$n_clients, x$n_candidates, x$lhd_threshold))
  cat(sprintf("  contracted demand    : %.0f MWh/yr, design peak %.2f MW\n",
              x$annual_MWh, x$load$peak_kW / 1000))
  cat(sprintf("  distribution network : %.1f km main + %.1f km service, %.2f M\n",
              x$network$trench_m / 1000, x$network$service_m / 1000, x$network$cost_total / 1e6))
  cat(sprintf("  energy centre        : x = %.0f, y = %.0f\n", x$plant_xy[1], x$plant_xy[2]))
  invisible(x)
}

# Transmission main from a prospect to the energy centre

#' Route a transmission main from a prospect to the energy centre
#'
#' Follows the shortest path along the street graph from the nearest street
#' node to the energy centre, plus the straight off-graph leg from the
#' prospect to that node (inflated by \code{detour_factor} when further than
#' \code{max_snap_m}).
#'
#' @param client a \code{gx_client_network}.
#' @param x,y prospect location (same CRS as the client).
#' @return a list with \code{length_m}, \code{on_graph_m}, \code{off_graph_m}
#'   and \code{segments} (a data frame of \code{x0,y0,x1,y1} for mapping).
#' @export
transmission_route <- function(client, x, y) {
  stopifnot(inherits(client, "gx_client_network"))
  g <- client$graph
  sn <- snap_to_graph(x, y, g)
  d_graph <- client$sp$dist[sn$node]
  off <- sn$service_m * (if (sn$service_m > client$max_snap_m) { client$detour_factor } else { 1 })
  seg <- data.frame(x0 = x, y0 = y, x1 = g$nodes$x[sn$node], y1 = g$nodes$y[sn$node])
  if (is.finite(d_graph)) {
    v <- sn$node
    while (!is.na(client$sp$prev[v])) {
      u <- client$sp$prev[v]
      seg <- rbind(seg, data.frame(x0 = g$nodes$x[v], y0 = g$nodes$y[v],
                                   x1 = g$nodes$x[u], y1 = g$nodes$y[u]))
      v <- u
    }
  } else {   # prospect snapped to a node unreachable from the plant
    d_graph <- 0
    off <- sqrt((x - client$plant_xy[1])^2 + (y - client$plant_xy[2])^2) * client$detour_factor
    seg <- data.frame(x0 = x, y0 = y, x1 = client$plant_xy[1], y1 = client$plant_xy[2])
  }
  list(length_m = d_graph + off, on_graph_m = d_graph, off_graph_m = off, segments = seg)
}

# Screening a prospect against a network client

.size_to_capacity <- function(d0, target_kW, design) {
  pmin_ <- bar_to_pa(design$p_min_bar)
  pmax_ <- bar_to_pa(design$p_max_bar)
  f <- function(pp) doublet_simulate(d0, pump_pressure = pp)$thermal_power_mw * 1000 - target_kW
  fl <- f(pmin_)
  fh <- f(pmax_)
  pp <- if (fl >= 0) { pmin_ } else if (fh <= 0) {
    pmax_
        } else { stats::uniroot(f, c(pmin_, pmax_), tol = 1e2)$root }
  d <- d0
  d$pump_pressure <- pp
  d
}

.screen_network <- function(row, client, design, assumptions, mc_n = 0, seed = 1) {
  s <- client
  fin <- s$finance
  cap <- s$capex
  surf <- s$surface
  fail <- function(msg) list(row = data.frame(id = row$id, x = row$x, y = row$y, status = msg,
                                              stringsAsFactors = FALSE),
                             result = NULL, econ = NULL, mc = NULL)
  inj_t <- surf$t_return + surf$hx_approach
  target_kW <- s$geo_fraction * s$load$peak_kW

  out <- try({
    spacing <- design$well_distance_m
    for (it in 1:3) {
      d0 <- .build_doublet(row, design, inj_t, spacing)
      d  <- .size_to_capacity(d0, target_kW, design)
      r  <- doublet_simulate(d)
      if (!design$auto_spacing) {
        break
      }
      q <- r$q_mass / r$density_at_pump
      need <- required_spacing(design$lifetime_years, row$thickness * row$ntg, q,
                               design$aquifer_rhoc, safety = design$spacing_safety)
      if (need <= spacing * 1.01) {
        break
      }
      spacing <- need
    }
    list(d = d, r = r, spacing = spacing)
  }, silent = TRUE)
  if (inherits(out, "try-error")) {
    return(fail(paste("model error:", conditionMessage(attr(out, "condition")))))
  }
  d <- out$d
  r <- out$r
  spacing <- out$spacing
  if (!isTRUE(r$converged)) {
    return(fail("did not converge"))
  }
  if (r$production_temp - surf$hx_approach <= surf$t_return) {
    return(fail("production temperature below network return"))
  }

  # Transmission main
  tr <- transmission_route(s, row$x, row$y)
  tl_kW <- if (s$transmission_basis == "system_peak") { s$load$peak_kW } else { target_kW }
  tsz <- size_pipe(tl_kW, surf$delta_t, s$dn, v_max = 2.5, r_max = 150,
                   t_mean = mean(c(surf$t_supply, surf$t_return)))
  trans_cost <- network_cost(tsz$dn_mm, tr$length_m, s$cost_a, s$cost_b,
                             s$transmission_surface_factor)[["total"]]

  net2 <- s$network
  net2$edges <- rbind(net2$edges[, c("dn_mm", "length_m", "gradient_Pa_m")],
                      data.frame(dn_mm = tsz$dn_mm, length_m = tr$length_m,
                                 gradient_Pa_m = tsz$gradient_Pa_m))
  cpl <- couple_doublet(d, surf, s$load, net2)

  # transmission pumping (the distribution pump in couple_doublet covers only
  # the street network): same flow, the transmission length in series.
  t_mean <- mean(c(surf$t_supply, surf$t_return))
  cp <- brine_heat_capacity(5e5, t_mean, 0)
  rho <- brine_density(5e5, t_mean, 0)
  q_m3s <- (s$load$peak_kW + cpl$network_loss_kW) * 1000 / (cp * surf$delta_t) / rho
  tp <- network_pump_power(tr$length_m, tsz$gradient_Pa_m, q_m3s,
                           dp_substation = 0, pump_efficiency = surf$network_pump_efficiency)
  cpl$electricity_MWh <- cpl$electricity_MWh + unname(tp["power_kW"]) * 8760 / 1000
  cpl$system_cop <- cpl$energy_total_MWh / cpl$electricity_MWh
  cpl$network_pump_kW <- cpl$network_pump_kW + unname(tp["power_kW"])

  # Design-driven CAPEX
  zmid <- row$top_depth + row$thickness / 2
  net <- s$network
  cx <- capex_build(
    subsurface = capex_subsurface(zmid, 2, assumptions$well_cost_coef,
                                  assumptions$well_cost_scaling, cap$esp_cost,
                                  cap$testing_cost, cap$exploration_cost),
    plant = capex_plant(cpl$geo_capacity_kW, cpl$peak_capacity_required_kW,
                        c_hx = cap$c_hx, c_boiler = cap$c_boiler, c_building = cap$c_building),
    network = c(mains = net$cost_main, services = net$cost_service, transmission = trans_cost),
    connections = capex_connections(net$n_reached, s$clients$peak_kW[net$reached],
                                    cap$c_substation_fixed, cap$c_substation_per_kW,
                                    cap$c_metering, cap$c_internal_works),
    contingency = cap$contingency, development = cap$development)
  eargs <- as_economics_capex(cx)
  eargs$capex_other <- eargs$capex_other + trans_cost * (cx$total / cx$direct) / 1e6

  br <- as_economics_result(cpl, basis = "delivered")
  fuel <- peak_fuel_opex_per_GJ(cpl, fin$fuel_price, fin$boiler_efficiency,
                                fin$carbon_price, fin$emission_factor)
  econ <- do.call(economics_spec, c(eargs, list(
    lifetime_years = fin$lifetime_years, drilling_years = fin$drilling_years,
    lagging_years = fin$lagging_years, full_load_hours = br$full_load_hours,
    heat_price = fin$heat_price, electricity_price = fin$electricity_price,
    opex_fixed_rate = fin$opex_fixed_rate, opex_variable_rate = fuel,
    pump_refurbishment = fin$pump_refurbishment,
    pump_replacement_years = fin$pump_replacement_years, n_pumps = 1,
    tax_rate = fin$tax_rate, discount_rate = fin$discount_rate,
    depreciation_years = fin$depreciation_years, loss_carry_forward_years = 0,
    investment_deduction = 0, subsidy = fin$subsidy_rate * cx$total / 1e6)))
  cf <- doublet_cashflow(br$result, econ)
  utc <- doublet_utc(br$result, econ)

  rr <- cpl$doublet_result
  tb <- breakthrough_years(spacing, row$thickness * row$ntg, rr$q_mass / rr$density_at_pump,
                           design$aquifer_rhoc)
  grp <- cx$by_group
  row_out <- data.frame(
    id = row$id, x = row$x, y = row$y, status = "ok", top_depth = row$top_depth,
    aquifer_temp = rr$aquifer_temp, production_temp = rr$production_temp,
    injection_temp = cpl$injection_temp, transmissivity_dm = rr$transmissivity_dm,
    flow_m3h = rr$q_vol_pump_m3h, power_mw = rr$thermal_power_mw,
    pump_kw = rr$pump_power_gross_kw, cop = rr$cop, pump_bar = pa_to_bar(d$pump_pressure),
    spacing_m = spacing, breakthrough_yr = tb,
    breakthrough_ok = tb >= design$lifetime_years * 0.999,
    capacity_limited = rr$thermal_power_mw * 1000 < 0.98 * target_kW,
    transmission_km = tr$length_m / 1000, transmission_on_graph_km = tr$on_graph_m / 1000,
    transmission_dn = tsz$dn_mm, transmission_cost = trans_cost,
    n_doublets = 1L, supply_ok = !cpl$temperature_limited,
    temp_margin = cpl$t_geo_to_network - surf$t_supply,
    n_clients = net$n_reached, network_km = net$trench_m / 1000,
    geo_capacity_mw = cpl$geo_capacity_kW / 1000,
    peak_boiler_mw = cpl$peak_capacity_required_kW / 1000,
    geothermal_share = cpl$geothermal_share, hours = cpl$geo_full_load_hours,
    heat_gwh = cpl$energy_total_MWh / 1000, geo_gwh = cpl$energy_geo_MWh / 1000,
    system_cop = cpl$system_cop,
    capex_total = cx$total, capex_subsurface = grp[["subsurface"]],
    capex_network = grp[["network"]], capex_connections = grp[["connections"]],
    capex_plant = grp[["plant"]], capex_indirect = grp[["indirect"]],
    utc_per_gj = unname(utc["per_GJ"]), npv_total = doublet_npv(cf),
    saving_per_gj = NA_real_, stringsAsFactors = FALSE)
  row_out$npv_doublet <- row_out$npv_total

  mc <- NULL
  if (mc_n > 0) {
    mi <- .mc_inputs(row, d, design)
    mc <- try(doublet_monte_carlo(d, n = mc_n, permeability = mi$permeability,
                                  thickness = mi$thickness, ntg = mi$ntg, seed = seed),
              silent = TRUE)
    if (inherits(mc, "try-error")) {
      mc <- NULL
    } else {
      sm <- summary(mc)
      row_out$mc_power_p90 <- sm["power_MW", "P90"]
      row_out$mc_power_p50 <- sm["power_MW", "P50"]
      row_out$mc_power_p10 <- sm["power_MW", "P10"]
      row_out$mc_p_capacity <- prob_exceeds(mc, "power_MW", 0.9 * target_kW / 1000)
    }
  }
  list(row = row_out, result = rr, econ = econ, mc = mc,
       capex = cx, coupled = cpl, route = tr, target_kW = target_kW)
}

# Reading buildings and streets from QGIS layers

#' Buildings from a GIS layer
#'
#' Reads building polygons (or points) from any OGR format, reprojects to
#' \code{crs}, and returns the table the demand tools need: centroid
#' \code{x, y}, \code{footprint_m2} (polygon area), and the tags
#' \code{building, amenity, shop, levels, height}. Field names can be mapped
#' with \code{fields}. Polygon outlines are returned as an attribute
#' \code{"outlines"} for mapping.
#'
#' @param x file path or \code{sf} object.
#' @param layer layer name (GeoPackages).
#' @param crs projected CRS in metres (e.g. \code{"EPSG:25833"}).
#' @param fields named character vector mapping standard names to your field
#'   names, e.g. \code{c(levels = "storeys", building = "typ")}.
#' @return a data frame with an \code{outlines} attribute.
#' @export
buildings_from_gis <- function(x, layer = NULL, crs, fields = character()) {
  .need("sf")
  v <- if (inherits(x, "sf")) { x } else { .st_read2(x, layer) }
  v <- sf::st_transform(v, sf::st_crs(crs))
  if (isTRUE(sf::st_is_longlat(v))) {
    stop("`crs` must be projected (metres).")
  }
  poly <- all(sf::st_geometry_type(v) %in% c("POLYGON", "MULTIPOLYGON"))
  area <- if (poly) { as.numeric(sf::st_area(v)) } else { rep(NA_real_, nrow(v)) }
  cen <- suppressWarnings(sf::st_coordinates(sf::st_centroid(sf::st_geometry(v))))
  at <- sf::st_drop_geometry(v)
  pick <- function(nm) {
    f <- if (nm %in% names(fields)) { fields[[nm]] } else { nm }
                         if (f %in% names(at)) {
                           at[[f]]
                         } else {
                           rep(NA, nrow(at))
                         }
  }
  b <- data.frame(osm_id = seq_len(nrow(v)), building = pick("building"), amenity = pick("amenity"),
                  shop = pick("shop"), levels = pick("levels"), height = pick("height"),
                  start_date = pick("start_date"),
                  footprint_m2 = if ("footprint_m2" %in% names(at)) { at$footprint_m2 } else { area },
                  x = cen[, 1], y = cen[, 2], stringsAsFactors = FALSE)
  if (poly) {
    pts <- vector("list", nrow(v))
    for (i in seq_len(nrow(v))) {
      m <- sf::st_coordinates(sf::st_geometry(v)[i])[, 1:2, drop = FALSE]
      pts[[i]] <- data.frame(osm_id = i, seq = seq_len(nrow(m)), x = m[, 1], y = m[, 2])
    }
    attr(b, "outlines") <- do.call(rbind, pts)
  }
  b
}

#' Streets from a GIS layer
#'
#' @param x file path or \code{sf} object with line geometries.
#' @param layer layer name (GeoPackages).
#' @param crs projected CRS in metres.
#' @param keep optional vector of values of \code{highway_field} to keep.
#' @param highway_field name of the road-class field.
#' @return a data frame \code{osm_id, seq, x, y} ready for the routing tools.
#' @export
streets_from_gis <- function(x, layer = NULL, crs, keep = NULL, highway_field = "highway") {
  .need("sf")
  v <- if (inherits(x, "sf")) { x } else { .st_read2(x, layer) }
  v <- sf::st_transform(v, sf::st_crs(crs))
  if (!is.null(keep) && highway_field %in% names(v)) {
    v <- v[v[[highway_field]] %in% keep, ]
  }
  v <- sf::st_cast(v, "LINESTRING", warn = FALSE)
  hw <- if (highway_field %in% names(v)) { as.character(v[[highway_field]]) } else { rep("residential", nrow(v)) }
  out <- vector("list", nrow(v))
  for (i in seq_len(nrow(v))) {
    m <- sf::st_coordinates(sf::st_geometry(v)[i])[, 1:2, drop = FALSE]
    out[[i]] <- data.frame(osm_id = i, highway = hw[i], seq = seq_len(nrow(m)), x = m[, 1], y = m[, 2])
  }
  do.call(rbind, out)
}

# The bundled demo: Neustadt-Glewe (OpenStreetMap, ODbL)

#' Demo town: building stock, streets and outlines (Neustadt-Glewe, Germany)
#'
#' Real building and street geometry from OpenStreetMap contributors (ODbL),
#' with illustrative demand coefficients. Coordinates are projected metres
#' relative to the centre of the extract. Buildings tagged only
#' \code{building=yes} (about 96 percent here) are classified by footprint
#' size, which is the dominant uncertainty of the demand estimate.
#'
#' @return a list with \code{buildings} (with demand), \code{streets},
#'   \code{outlines} and \code{ref}.
#' @export
demo_town <- function() {
  d <- system.file("extdata", package = "BasinmodlR")
  bld <- read_osm_buildings(file.path(d, "buildings.csv"))
  ref <- attr(bld, "ref")
  strt <- read_osm_streets(file.path(d, "streets.csv"), ref)
  outl <- read_osm_outlines(file.path(d, "building_outlines.csv"), ref)
  bld <- classify_buildings(
    bld,
    rules = list(apartment = c("apartments", "residential", "dormitory"),
                 house = c("house", "detached", "semidetached_house", "terrace", "bungalow"),
                 commercial = c("commercial", "retail", "office", "supermarket", "warehouse",
                                "industrial", "manufacture", "hotel"),
                 public = c("school", "kindergarten", "hospital", "civic", "public", "government",
                            "church", "chapel", "sports_hall", "university", "college")),
    amenity_rules = list(public = c("school", "kindergarten", "hospital", "townhall", "library",
                                    "community_centre", "place_of_worship", "nursing_home",
                                    "social_facility", "fire_station", "police"),
                         commercial = c("restaurant", "pub", "cafe", "bank", "fuel", "pharmacy")),
    shop_class = "commercial", default = "unknown")
  bld <- infer_class_by_size(bld, from = "unknown", breaks = c(70, 300, 1000),
                             classes = c("house", "house", "apartment", "commercial"))
  dt <- demand_table(class = c("apartment", "house", "commercial", "public"),
                     specific_demand = c(125, 150, 110, 120), levels = c(4, 2, 1, 2),
                     dhw_fraction = c(0.22, 0.16, 0.06, 0.10),
                     heated_fraction = c(0.85, 0.85, 0.80, 0.85),
                     connect_probability = c(0.80, 0.45, 0.55, 0.90))
  list(buildings = estimate_demand(bld, dt), streets = strt, outlines = outl, ref = ref)
}

#' Demo network client on the demo town
#'
#' Illustrative design choices and unit costs (placeholders, not
#' recommendations), the same as the doublet case study (\code{inst/scripts/doublet_case_study.R}).
#' @param t_return network return temperature (degC), the key coupling variable.
#' @param t_supply network supply temperature (degC).
#' @return a \code{gx_client_network}.
#' @export
demo_network_client <- function(t_return = 40, t_supply = 80) {
  tw <- demo_town()
  client_heat_network(
    "Neustadt-Glewe district heat", tw$buildings, tw$streets, tw$outlines,
    climate = climate_spec(t_mean = 9.0, t_amplitude = 9.5, t_heating_limit = 15, t_design = -12,
                           t_daily_amplitude = 3.2, synoptic_sd = 3.6),
    dhw_fraction = 0.19, t_supply = t_supply, t_return = t_return, hx_approach = 4, t_ground = 10,
    min_demand_MWh = 15, max_distance_m = 900, lhd_threshold = 1.0, individual_flh = 1800,
    cost_a = 450, cost_b = 2.6, service_cost_per_m = 320,
    capex = list(c_hx = 90, c_boiler = 70, c_building = 1.2e6, c_substation_fixed = 4500,
                 c_substation_per_kW = 85, c_metering = 900, c_internal_works = 1500,
                 contingency = 0.15, development = 0.08, esp_cost = 450e3,
                 testing_cost = 350e3, exploration_cost = 900e3),
    finance = list(lifetime_years = 30, drilling_years = 2, lagging_years = 1, heat_price = 28,
                   electricity_price = 0.22, opex_fixed_rate = 0.03, pump_refurbishment = 0.3,
                   pump_replacement_years = 6, tax_rate = 0.30, discount_rate = 0.055,
                   depreciation_years = 15, subsidy_rate = 0.40, fuel_price = 45,
                   boiler_efficiency = 0.92, carbon_price = 80, emission_factor = 0.20),
    geo_fraction = 0.55, min_geo_share = 0.7)
}

#' Demo prospects around the demo town
#'
#' A synthetic reservoir around Neustadt-Glewe: published-style Rhaetian
#' sandstone properties varying smoothly in space, on a regular grid in the
#' same local metres as \code{\link{demo_town}}. Not real geology away from
#' the single published well pair.
#' @param n cells per side.
#' @param half_width_m half the grid width (m).
#' @param seed random seed.
#' @return a \code{gx_prospects} table.
#' @export
demo_prospects_town <- function(n = 7, half_width_m = 9000, seed = 5) {
  set.seed(seed)
  g <- expand.grid(x = seq(-half_width_m, half_width_m, length.out = n),
                   y = seq(-half_width_m, half_width_m, length.out = n))
  sm <- function() {
    w <- min(5, nrow(g))
    z <- as.numeric(stats::filter(stats::rnorm(nrow(g)), rep(1/w, w), circular = TRUE))
    (z - mean(z)) / stats::sd(z)
  }
  g$top_depth <- round(2200 + 18 * g$x / 1000 - 10 * g$y / 1000 + 70 * sm())
  g$thickness <- round(pmax(25, 50 + 12 * sm()))
  g$permeability_md <- pmax(100, round(exp(log(600) + 0.45 * sm())))
  g$ntg <- round(pmin(1, pmax(0.5, 0.85 + 0.07 * sm())), 2)
  g$salinity_ppm <- 191000
  g$surface_temp <- 9
  g$gradient_c_km <- round(40.4 + 2.5 * sm(), 1)
  prospect_table(g)
}

# The Netherlands: Den Haag Zuid-West (HAL) with ThermoGIS layers

#' Den Haag Zuid-West town data (Netherlands)
#'
#' OpenStreetMap buildings with the Dutch BAG register (construction year), streets
#' and outlines around the Haagse Aardwarmte Leyweg (HAL) plant. Demand
#' coefficients are illustrative (1945-1974 stock, scaled by construction year).
#' @return list like \code{\link{demo_town}}, plus \code{plant_xy} (the HAL plant, local metres).
#' @export
demo_denhaag_town <- function() {
  d <- file.path(system.file("extdata", package = "BasinmodlR"), "denhaag")
  bld <- read_osm_buildings(file.path(d, "buildings.csv"))
  ref <- attr(bld, "ref")
  strt <- read_osm_streets(file.path(d, "streets.csv"), ref)
  outl <- read_osm_outlines(file.path(d, "building_outlines.csv"), ref)
  bld <- classify_buildings(
    bld,
    rules = list(house = c("house", "terrace", "detached", "semidetached_house", "bungalow"),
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
  bld <- infer_class_by_size(bld, "unknown", breaks = c(150, 600),
                             classes = c("house", "apartment", "commercial"))
  dt <- demand_table(class = c("house", "apartment", "commercial", "public"),
                     specific_demand = c(125, 105, 95, 110), levels = c(2, 4, 1, 2),
                     dhw_fraction = c(0.18, 0.22, 0.06, 0.10),
                     heated_fraction = c(0.85, 0.85, 0.80, 0.85),
                     connect_probability = c(0.40, 0.85, 0.55, 0.90))
  bld <- estimate_demand(bld, dt)
  bld <- adjust_demand_by_age(bld, breaks = c(1945, 1975, 1992, 2006, 2015),
                              factors = c(1.15, 1.00, 0.80, 0.62, 0.48, 0.35))
  pl <- project_lonlat(4.2766821, 52.0482961, ref$lon0, ref$lat0)
  list(buildings = bld, streets = strt, outlines = outl, ref = ref, plant_xy = c(pl$x, pl$y))
}

#' ThermoGIS layers shipped with the package (Delft Sandstone, SLDN_STACKED)
#'
#' ThermoGIS v3.0 grids from TNO-GDN (CC BY 4.0), RD New, 1 km cells. Point
#' \code{folder} at your own ThermoGIS download to use other aquifers.
#' @param folder folder with ThermoGIS NetCDF/ASCII layers.
#' @param aquifer aquifer code.
#' @export
denhaag_thermogis <- function(folder = file.path(system.file("extdata", package = "BasinmodlR"), "thermogis"),
                              aquifer = "SLDN_STACKED") {
  read_thermogis_aquifer(folder, aquifer)
}

#' Prospects from ThermoGIS grids
#'
#' Samples a square grid of ThermoGIS cells in RD New and returns a prospect table in the local
#' metres of a client's projection. ThermoGIS temperature is converted to a gradient at mid-aquifer.
#'
#' ThermoGIS values are regional averages: they can differ strongly from local measurements
#' (at HAL the v3.0 download gives about 95 C where about 76 C is measured). Use
#' \code{temp_offset} to calibrate and treat the output as a first screen.
#' @param tg a \code{gd_thermogis} from \code{\link{denhaag_thermogis}}.
#' @param ref projection reference of the client's buildings (\code{attr(demo_denhaag_client(), "ref")}).
#' @param centre_lonlat c(lon, lat) of the grid centre.
#' @param half_width_m half width of the grid (m).
#' @param n points per side.
#' @param salinity_ppm,surface_temp assumed (ThermoGIS does not publish its salinity rule).
#' @param temp_offset added to the ThermoGIS temperature (degC), e.g. -19 to match HAL.
#' @param perm_scale multiplier on ThermoGIS permeability (the v3.0 download is low at HAL).
#' @return a \code{gx_prospects} table with an \code{rd_x}, \code{rd_y} column.
#' @export
prospects_from_thermogis <- function(tg, ref, centre_lonlat = c(4.2766821, 52.0482961),
                                     half_width_m = 9000, n = 7, salinity_ppm = 100000,
                                     surface_temp = 10.5, temp_offset = 0, perm_scale = 1) {
  c_rd <- wgs84_to_rd(centre_lonlat[2], centre_lonlat[1])
  g <- expand.grid(dx = seq(-half_width_m, half_width_m, length.out = n),
                   dy = seq(-half_width_m, half_width_m, length.out = n))
  rx <- c_rd$x + g$dx
  ry <- c_rd$y + g$dy
  v <- thermogis_at(tg, rx, ry)
  ll <- rd_to_wgs84(rx, ry)
  loc <- project_lonlat(ll$lon, ll$lat, ref$lon0, ref$lat0)
  zmid <- v$depth + v$thickness_p50 / 2
  Tm <- v$temperature + temp_offset
  df <- data.frame(x = loc$x, y = loc$y, rd_x = rx, rd_y = ry,
                   top_depth = v$depth, thickness = v$thickness_p50,
                   permeability_md = v$permeability_p50 * perm_scale, ntg = v$net_to_gross,
                   salinity_ppm = salinity_ppm, surface_temp = surface_temp,
                   gradient_c_km = (Tm - surface_temp) / zmid * 1000,
                   thermogis_power_mw = v$power_p50, thermogis_temp = v$temperature)
  df <- df[stats::complete.cases(df[, c("top_depth", "thickness", "permeability_md", "ntg",
                                        "gradient_c_km")]), ]
  df <- df[df$gradient_c_km > 0 & df$ntg > 0, ]
  prospect_table(df)
}

#' Network client for Den Haag Zuid-West (HAL), reservoir-limited
#'
#' The street market within 1.6 km of the HAL plant is far larger than one doublet can serve,
#' so the market is cut to match a doublet of \code{design_capacity_kW} (default 7 MW, the rating
#' of HAL). All costs are illustrative.
#' @param t_return,t_supply network temperatures (degC).
#' @param design_capacity_kW doublet capacity the market is sized to.
#' @export
demo_denhaag_client <- function(t_return = 40, t_supply = 75, design_capacity_kW = 7000) {
  tw <- demo_denhaag_town()
  cl <- client_heat_network(
    "Den Haag Zuid-West (HAL area)", tw$buildings, tw$streets, tw$outlines,
    climate = climate_spec(t_mean = 10.5, t_amplitude = 7.5, t_heating_limit = 15, t_design = -10,
                           t_daily_amplitude = 3, synoptic_sd = 3.4),
    dhw_fraction = 0.20, t_supply = t_supply, t_return = t_return, hx_approach = 4, t_ground = 11,
    plant_xy = tw$plant_xy, min_demand_MWh = 10, max_distance_m = 1600,
    lhd_threshold = 1, individual_flh = 1800,
    cost_a = 900, cost_b = 3.2, service_cost_per_m = 450,
    capex = list(c_hx = 100, c_boiler = 75, c_building = 1.5e6, c_substation_fixed = 3500,
                 c_substation_per_kW = 80, c_metering = 800, c_internal_works = 1200,
                 contingency = 0.15, development = 0.08, esp_cost = 500e3,
                 testing_cost = 400e3, exploration_cost = 1.0e6),
    finance = list(lifetime_years = 30, drilling_years = 2, lagging_years = 1, heat_price = 30,
                   electricity_price = 0.20, opex_fixed_rate = 0.03, pump_refurbishment = 0.3,
                   pump_replacement_years = 6, tax_rate = 0.258, discount_rate = 0.05,
                   depreciation_years = 15, subsidy_rate = 0, fuel_price = 45,
                   boiler_efficiency = 0.92, carbon_price = 80, emission_factor = 0.20),
    geo_fraction = 0.55, min_geo_share = 0.5, design_capacity_kW = design_capacity_kW)
  attr(cl, "ref") <- tw$ref
  cl
}
