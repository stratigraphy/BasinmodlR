# The project chain: from basic observations to the value of one geothermal heat project
#
# Every step is an exported function with a plain data frame or list as output, so any step can be replaced by
# the user's own numbers: reservoir -> doublet -> demand -> network -> costs -> value.

# Reservoir ####

#' Step 1: reservoir properties at the project site
#'
#' Turns whatever subsurface information is available into one row per aquifer with depth, thickness,
#' permeability, net-to-gross, salinity and temperature (a prospect table, \code{\link{prospect_table}}):
#' \describe{
#'   \item{a basin model}{the result of \code{\link{run_basin_model}}: the present-day (or \code{age}) depth,
#'     thickness and temperature of each unit, the porosity at its maximum burial, and the permeability from the
#'     porosity (\code{\link{layers_from_basin_model}}, \code{\link{layers_to_prospects}}).}
#'   \item{a layer table}{\code{top_depth}, \code{thickness} and whatever else is known (lithology, porosity,
#'     permeability, temperature, uplift); missing properties come from the lithology relations
#'     (\code{\link{layers_to_prospects}}).}
#'   \item{a prospect table}{all properties given (\code{\link{prospect_table}}, \code{\link{prospect_site}},
#'     \code{\link{prospects_from_grid}}, \code{\link{prospects_from_boreholes}}).}
#' }
#' @param x a \code{basin_model}, a layer table or a prospect table.
#' @param site project location \code{c(x, y)} in metres (used for the pipeline length to the clients).
#' @param age age (Ma) of the basin-model snapshot; 0 is today.
#' @param units optional unit names (basin model) or ids to keep.
#' @param lithology optional named vector, unit name -> lithology, for the permeability relation.
#' @param ... passed to \code{\link{layers_to_prospects}} (e.g. \code{salinity_ppm}, \code{fit} for a
#'   well-calibrated porosity-permeability relation, \code{table} for your own lithology table).
#' @return a \code{gx_prospects} data frame, one row per aquifer, with the column \code{source}.
#' @examples
#' lay <- data.frame(id = c("upper sand", "lower sand"), top_depth = c(1800, 2400),
#'                   thickness = c(80, 120), lithology = "sandstone", temp_c = c(70, 88))
#' res <- project_reservoir(lay, site = c(0, 0))
#' res[, c("id", "top_depth", "thickness", "permeability_md", "porosity")]
#' @export
project_reservoir <- function(x, site = c(0, 0), age = 0, units = NULL, lithology = NULL, ...) {
  stopifnot(is.numeric(site), length(site) == 2)
  if (inherits(x, "basin_model")) {
    L <- layers_from_basin_model(x, age = age, lithology = lithology)
    k <- which.min(abs(x$ages - age))
    st <- if (!is.null(x$surface_temp)) { x$surface_temp[k] } else { 10 }
    if (!is.null(units)) {
      L <- L[L$id %in% units, , drop = FALSE]
    }
    # a unit that reaches the surface has no cover for a doublet
    L <- L[L$top_depth > 0, , drop = FALSE]
    if (!nrow(L)) {
      stop("No unit of the basin model lies below the surface.")
    }
    L$x <- site[1]
    L$y <- site[2]
    p <- layers_to_prospects(L, surface_temp = st, ...)
    p$source <- "basin model"
  } else if (inherits(x, "gx_prospects")) {
    p <- x
    if (!"source" %in% names(p)) {
      p$source <- "prospect table"
    }
  } else if (is.data.frame(x)) {
    if (all(c("permeability_md", "ntg", "salinity_ppm", "surface_temp", "gradient_c_km") %in% names(x))) {
      if (!all(c("x", "y") %in% names(x))) {
        x$x <- site[1]
        x$y <- site[2]
      }
      p <- prospect_table(x)
      p$source <- "prospect table"
    } else {
      if (!all(c("x", "y") %in% names(x))) {
        x$x <- site[1]
        x$y <- site[2]
      }
      p <- layers_to_prospects(x, ...)
      p$source <- "layer table"
    }
  } else {
    stop("`x` must be a basin model, a layer table or a prospect table.")
  }
  if (!is.null(units) && !inherits(x, "basin_model")) {
    p <- p[p$id %in% units, , drop = FALSE]
  }
  if (!nrow(p)) {
    stop("No aquifer left.")
  }
  p
}

# Doublet ####

#' Step 2: doublet performance for every aquifer at the site
#'
#' Runs the doublet model for each aquifer of \code{reservoir} with the well design and pump-pressure rule of
#' the set-up. \code{engine = "full"} uses the full doublet engine (\code{\link{doublet_simulate}}: well
#' hydraulics, brine properties, heat loss in the wells); \code{engine = "screen"} uses the closed-form screen
#' (\code{\link{screen_mwth}}) with an effective overpressure \code{alpha} times the pump pressure, which is
#' fast enough for thousands of cells.
#' @param reservoir output of \code{\link{project_reservoir}}.
#' @param setup a \code{\link{project_setup}}.
#' @param t_return return temperature of the heat users (degC); the brine is reinjected at
#'   \code{t_return + economics$hx_approach_k}.
#' @param engine \code{"full"} or \code{"screen"}.
#' @param alpha effective overpressure as a share of the pump pressure for \code{engine = "screen"} (0.31 is the
#'   value calibrated on the full engine for the 29 Dutch ThermoGIS aquifers).
#' @return a data frame, one row per aquifer: production and injection temperature, pump pressure, flow,
#'   thermal power, pump power, COP and a status.
#' @examples
#' res <- project_reservoir(data.frame(id = "sand", top_depth = 2000, thickness = 100, perm_md = 300,
#'                                     temp_c = 75))
#' project_doublet(res, project_setup("NL"), t_return = 40)
#' @export
project_doublet <- function(reservoir, setup, t_return, engine = c("full", "screen"), alpha = 0.31) {
  engine <- match.arg(engine)
  stopifnot(inherits(setup, "bm_setup"), is.numeric(t_return), length(t_return) == 1)
  p <- reservoir
  e <- setup$economics
  des <- setup$design
  n <- nrow(p)
  zmid <- p$top_depth + p$thickness / 2
  pbar <- if (identical(setup$pump_pressure, "design")) {
    pump_pressure_bar(zmid, "design", des)
  } else {
    pump_pressure_bar(zmid, setup$pump_pressure)
  }
  t_inj <- t_return + e$hx_approach_k
  out <- data.frame(id = p$id, x = p$x, y = p$y, top_depth = p$top_depth, thickness = p$thickness,
                    depth_mid = zmid, kh_dm = p$permeability_md / 1000 * p$thickness * p$ntg,
                    aquifer_temp = p$surface_temp + p$gradient_c_km * zmid / 1000,
                    production_temp = NA_real_, injection_temp = t_inj, pump_bar = pbar, q_m3h = NA_real_,
                    power_mw = NA_real_, pump_kw = NA_real_, cop = NA_real_, engine = engine,
                    status = "ok", stringsAsFactors = FALSE)
  if (engine == "full") {
    for (i in seq_len(n)) {
      if (out$aquifer_temp[i] <= t_inj + 1) {
        out$status[i] <- "aquifer not warmer than the injection temperature"
        next
      }
      d_i <- des
      d_i$operation <- "pressure"
      d_i$pump_pressure_bar <- pbar[i]
      r <- try(.simulate(.build_doublet(p[i, , drop = FALSE], d_i, t_inj, des$well_distance_m), d_i), silent = TRUE)
      if (inherits(r, "try-error")) {
        out$status[i] <- paste("doublet model failed:", trimws(sub(".*: ", "", conditionMessage(attr(r, "condition")))))
        next
      }
      out$production_temp[i] <- r$production_temp
      out$q_m3h[i] <- r$q_vol_pump_m3h
      out$power_mw[i] <- r$thermal_power_mw
      out$pump_kw[i] <- r$pump_power_gross_kw
      out$cop[i] <- r$cop
    }
  } else {
    skin <- mean(c(des$skin_prod, des$skin_inj))
    sc <- screen_mwth(p$top_depth, p$thickness, p$permeability_md, temp_c = out$aquifer_temp, ntg = p$ntg,
                      salinity = p$salinity_ppm / 1e6, t_inj = t_inj, spacing_m = des$well_distance_m, skin = skin,
                      dp_bar = alpha * pbar)
    out$q_m3h <- sc$q_m3h
    out$production_temp <- out$aquifer_temp
    out$power_mw <- pmax(e$rho_c * sc$q_m3h * (out$aquifer_temp - t_inj), 0)
    out$pump_kw <- .pump_kw(sc$q_m3h, e, pbar)
    out$cop <- ifelse(out$pump_kw > 0, out$power_mw * 1000 / out$pump_kw, NA_real_)
    out$status[out$aquifer_temp <= t_inj + 1] <- "aquifer not warmer than the injection temperature"
  }
  out$status[out$status == "ok" & !(is.finite(out$power_mw) & out$power_mw > 0)] <- "no power"
  out
}

# Demand ####

#' Step 3: the heat users of the project
#'
#' Brings the demand side into one table: one row per client with location, annual demand, full-load hours,
#' required supply temperature, return temperature and heat price. Accepts
#' \itemize{
#'   \item one or more \code{\link{client_layer}}s (any sector, read from GIS layers or tables);
#'   \item a data frame with \code{x}, \code{y} and \code{annual_MWh} (other columns optional, filled with the
#'     arguments below);
#'   \item buildings with estimated demand from \code{\link{estimate_demand}} (columns \code{x}, \code{y},
#'     \code{demand_MWh_yr}).
#' }
#' @param clients see above.
#' @param hours,min_temp_c,return_temp_c,price_eur_gj defaults for columns that are missing: full-load hours
#'   per year, required supply temperature (degC), return temperature (degC) and heat price (per GJ).
#' @param crs CRS for \code{\link{client_layer}} input.
#' @return a data frame \code{id, group, x, y, annual_MWh, hours, peak_mw, min_temp_c, return_temp_c, price_eur_gj}.
#' @examples
#' project_demand(data.frame(x = c(300, 900), y = c(0, 400), annual_MWh = c(20000, 35000)),
#'                hours = 4000, min_temp_c = 60, return_temp_c = 35, price_eur_gj = 12)
#' @export
project_demand <- function(clients, hours = 6000, min_temp_c = 60, return_temp_c = 35, price_eur_gj = 12,
                           crs = "EPSG:28992") {
  if (inherits(clients, "gx_client_layer") ||
      (is.list(clients) && !is.data.frame(clients) && length(clients) && inherits(clients[[1]], "gx_client_layer"))) {
    d <- client_table(clients, crs = crs)
  } else if (is.data.frame(clients)) {
    d <- as.data.frame(clients)
    if (!all(c("x", "y") %in% names(d))) {
      stop("The client table needs columns x and y.")
    }
    if (!"annual_MWh" %in% names(d)) {
      if ("demand_MWh_yr" %in% names(d)) {
        d$annual_MWh <- d$demand_MWh_yr
      } else if (all(c("demand_mw", "hours") %in% names(d))) {
        d$annual_MWh <- d$demand_mw * d$hours
      } else {
        stop("The client table needs annual_MWh (or demand_MWh_yr, or demand_mw and hours).")
      }
    }
  } else {
    stop("`clients` must be client_layer()s or a data frame.")
  }
  n <- nrow(d)
  fill <- function(nm, v) {
    if (!nm %in% names(d)) {
      d[[nm]] <<- rep(v, n)
    }
    d[[nm]][is.na(d[[nm]])] <<- v
  }
  fill("hours", hours)
  fill("min_temp_c", min_temp_c)
  fill("return_temp_c", return_temp_c)
  fill("price_eur_gj", price_eur_gj)
  if (!"id" %in% names(d)) {
    d$id <- sprintf("client-%d", seq_len(n))
  }
  if (!"group" %in% names(d)) {
    d$group <- "clients"
  }
  d$peak_mw <- d$annual_MWh / d$hours
  d <- d[is.finite(d$annual_MWh) & d$annual_MWh > 0, , drop = FALSE]
  if (!nrow(d)) {
    stop("No client with a positive demand.")
  }
  rownames(d) <- NULL
  d[, c("id", "group", "x", "y", "annual_MWh", "hours", "peak_mw", "min_temp_c", "return_temp_c", "price_eur_gj")]
}

# Network ####

#' Step 4: transport pipeline and heat network
#'
#' Lays out the surface connection between the doublet and its users, in one of three ways:
#' \describe{
#'   \item{straight lines (default)}{the transport pipeline runs straight from the site to the demand-weighted
#'     centre of the users, and the distribution network is the sum of the straight distances from that centre to
#'     each user; both are priced per metre in the cost basis (\code{pipe_eur_m}, \code{distribution_eur_m}).}
#'   \item{routed on streets}{give \code{streets} (for example from \code{\link{read_osm_streets}}): the network is
#'     routed from the doublet site to every user along the street graph, each section is sized for its
#'     diversified peak load and priced with the network cost curve of the set-up (\code{\link{design_network}}).
#'     The routed network starts at the site, so there is no separate transport pipeline.}
#'   \item{a network designed beforehand}{give \code{network}, a \code{gd_network} from \code{\link{design_network}}.}
#' }
#' @param demand output of \code{\link{project_demand}}.
#' @param site doublet location \code{c(x, y)}.
#' @param network optional \code{gd_network} from \code{\link{design_network}}.
#' @param streets optional street polylines (columns \code{osm_id}, \code{seq}, \code{x}, \code{y}, as from
#'   \code{\link{read_osm_streets}}) to route the network on.
#' @param setup a \code{\link{project_setup}} (network cost curve); needed with \code{streets}.
#' @param delta_t design temperature difference of the network (K); default the demand-weighted difference between
#'   the required supply and the return temperature of the users.
#' @param dn_series pipe diameters to choose from (\code{\link{dn_series_en253}}).
#' @return a list: \code{site}, \code{centre}, \code{pipe_m} (transport pipeline), \code{dist_to_centre} (per
#'   client), \code{routed} (logical), \code{network} and, for a routed network, \code{distribution_m} and
#'   \code{distribution_cost}.
#' @examples
#' dm <- project_demand(data.frame(x = c(300, 900), y = c(0, 400), annual_MWh = c(20000, 35000)))
#' project_network(dm, site = c(0, 0))$pipe_m
#' @export
project_network <- function(demand, site, network = NULL, streets = NULL, setup = NULL, delta_t = NULL,
                            dn_series = dn_series_en253()) {
  w <- demand$annual_MWh
  cx <- sum(demand$x * w) / sum(w)
  cy <- sum(demand$y * w) / sum(w)
  out <- list(site = site, centre = c(cx, cy), pipe_m = sqrt((site[1] - cx)^2 + (site[2] - cy)^2),
              dist_to_centre = sqrt((demand$x - cx)^2 + (demand$y - cy)^2), routed = FALSE, network = NULL)
  if (is.null(network) && !is.null(streets)) {
    if (is.null(setup)) {
      stop("Give `setup` (its network cost curve) to route a network on streets.")
    }
    if (is.null(delta_t)) {
      delta_t <- sum(w * (demand$min_temp_c - demand$return_temp_c)) / sum(w)
    }
    nc <- setup$network_cost
    network <- design_network(streets, demand, client_peak_kW = demand$peak_mw * 1000, plant_xy = site,
                              delta_t = delta_t, dn_series = dn_series, cost_a = nc$cost_a, cost_b = nc$cost_b,
                              service_cost_per_m = nc$service_cost_per_m)
    out$pipe_m <- 0
  }
  if (!is.null(network)) {
    if (!inherits(network, "gd_network")) {
      stop("`network` must be the result of design_network().")
    }
    out$routed <- TRUE
    out$network <- network
    out$distribution_m <- network$trench_m
    out$distribution_cost <- network$cost_total
  }
  out
}

# Costs ####

#' Step 5: heat sold, investment and running costs for every aquifer
#'
#' For each aquifer with a working doublet: the supply temperature (production temperature minus the heat
#' exchanger approach and the pipeline loss), the users whose required temperature is met, their demand-weighted
#' return temperature and the resulting power, the heat sold on their pooled load-duration curve (the base load
#' under the doublet's capacity), the investment (wells, pump and plant, transport pipeline, distribution network,
#' connections) and the running costs (fixed O&M and pumping electricity). The same cost rules as
#' \code{\link{couple_potential}} are used, so a single project and a national screen agree.
#' @param doublets output of \code{\link{project_doublet}}.
#' @param demand output of \code{\link{project_demand}}.
#' @param network output of \code{\link{project_network}}.
#' @param setup a \code{\link{project_setup}}.
#' @param ldc_n resolution of the load-duration curve.
#' @return a data frame, one row per aquifer, with the cost items, \code{capex} (after any investment grant),
#'   \code{opex}, \code{heat_sold_mwh} and \code{price_eur_gj}.
#' @export
project_costs <- function(doublets, demand, network, setup, ldc_n = 96) {
  e <- setup$economics
  grant <- .setup_grant(setup)
  n <- nrow(doublets)
  Lu <- .ldc_matrix(demand$peak_mw, demand$hours, ldc_n)
  rows <- vector("list", n)
  for (i in seq_len(n)) {
    d <- doublets[i, ]
    row <- data.frame(id = d$id, depth = d$top_depth, depth_mid = d$depth_mid, production_temp = d$production_temp,
                      q_m3h = d$q_m3h, t_supply = NA_real_, users = 0L, t_return = NA_real_, power_mw = NA_real_,
                      demand_mwh = NA_real_, heat_sold_mwh = NA_real_, coverage = NA_real_, capacity_factor = NA_real_,
                      capex_wells = NA_real_, capex_plant_pump = NA_real_, capex_pipeline = NA_real_,
                      capex_distribution = NA_real_, capex_connections = NA_real_, capex_gross = NA_real_,
                      grant = 0, capex = NA_real_, opex_fixed = NA_real_, opex_pumping = NA_real_, opex = NA_real_,
                      price_eur_gj = NA_real_, status = d$status, stringsAsFactors = FALSE)
    if (d$status != "ok") {
      rows[i] <- list(row)
      next
    }
    t_sup <- d$production_temp - e$hx_approach_k - e$pipe_loss_k_per_km * network$pipe_m / 1000
    u <- demand$min_temp_c <= t_sup
    row$t_supply <- t_sup
    row$users <- sum(u)
    if (!any(u)) {
      row$status <- sprintf("supply temperature %.0f degC too low for every client", t_sup)
      rows[i] <- list(row)
      next
    }
    w <- demand$annual_MWh[u]
    t_ret <- sum(w * demand$return_temp_c[u]) / sum(w)
    pw <- e$rho_c * d$q_m3h * max(d$production_temp - t_ret, 0)
    if (pw <= 0) {
      row$status <- "no power at the users' return temperature"
      rows[i] <- list(row)
      next
    }
    Lt <- colSums(Lu[u, , drop = FALSE])
    cap <- pw * e$availability
    sold <- mean(pmin(Lt, cap)) * 8760
    cx_wells <- .well_capex(d$depth_mid, e)
    cx_plant <- e$pump_capex + e$plant_per_mw * pw
    cx_pipe <- e$pipe_eur_m * network$pipe_m
    cx_distr <- if (isTRUE(network$routed)) { network$distribution_cost } else { e$distribution_eur_m * sum(network$dist_to_centre[u]) }
    cx_conn <- e$connection_per_mw * min(sum(demand$peak_mw[u]), pw)
    gross <- cx_wells + cx_plant + cx_pipe + cx_distr + cx_conn
    gr <- if (!is.null(grant)) { min(grant$share * gross, grant$cap) } else { 0 }
    capex <- gross - gr
    elec <- d$pump_kw / 1000 * sold / pw * e$elec_price
    opex_fix <- e$fixed_om * gross + (if (is.null(e$fixed_om_per_kw)) { 0 } else { e$fixed_om_per_kw }) * 1000 * pw
    row$t_return <- t_ret
    row$power_mw <- pw
    row$demand_mwh <- sum(w)
    row$heat_sold_mwh <- sold
    row$coverage <- sold / sum(w)
    row$capacity_factor <- sold / (pw * 8760)
    row$capex_wells <- cx_wells
    row$capex_plant_pump <- cx_plant
    row$capex_pipeline <- cx_pipe
    row$capex_distribution <- cx_distr
    row$capex_connections <- cx_conn
    row$capex_gross <- gross
    row$grant <- gr
    row$capex <- capex
    row$opex_fixed <- opex_fix
    row$opex_pumping <- elec
    row$opex <- opex_fix + elec
    row$price_eur_gj <- sum(w * demand$price_eur_gj[u]) / sum(w)
    rows[i] <- list(row)
  }
  do.call(rbind, rows)
}

# Value ####

#' Step 6: cash flow and value for every aquifer
#'
#' The nominal annual cash flow of the investor in the set-up (\code{\link{investor_profile}}): heat sales with
#' price escalation, the production subsidy, operating costs with inflation, an annuity loan, depreciation,
#' the investment deduction and corporate tax with group relief or loss carry-forward, and the geological
#' probability of success. Returns the decision NPV (equity or project, as the investor decides), the minimum
#' debt-service cover ratio, feasibility, the internal rate of return, the levelised cost of heat and the
#' break-even heat price.
#' @param costs output of \code{\link{project_costs}}.
#' @param setup a \code{\link{project_setup}}.
#' @return \code{costs} with the value columns added; attribute \code{flows} holds the year-by-year cash flow of
#'   every evaluated aquifer (not for the \code{"pretax"} investor).
#' @export
project_value <- function(costs, setup) {
  e <- setup$economics
  inv <- setup$investor
  sde <- .setup_sde(setup)
  out <- costs
  out$npv <- NA_real_
  out$npv_equity <- NA_real_
  out$npv_project <- NA_real_
  out$min_dscr <- NA_real_
  out$feasible <- FALSE
  out$sde_year1 <- NA_real_
  out$irr <- NA_real_
  out$lcoh_eur_gj <- NA_real_
  out$breakeven_eur_gj <- NA_real_
  flows <- vector("list", nrow(out))
  names(flows) <- out$id
  AF <- .af(e$discount_rate, e$lifetime)
  pv_rep <- .pv_repl(e)
  for (i in seq_len(nrow(out))) {
    o <- out[i, ]
    if (o$status != "ok") {
      next
    }
    f <- .finance(o$capex, o$opex, o$heat_sold_mwh, o$price_eur_gj, o$power_mw, o$depth, e, inv, sde,
                  keep_flows = inv$decision != "pretax")
    out$npv[i] <- f$npv
    out$npv_equity[i] <- f$npv_equity
    out$npv_project[i] <- f$npv_project
    out$min_dscr[i] <- f$min_dscr
    out$feasible[i] <- f$feasible
    out$sde_year1[i] <- f$sde_year1
    out$irr[i] <- .irr_fin(o, e, inv, sde)
    out$lcoh_eur_gj[i] <- (o$capex + o$opex * AF + e$pump_capex * pv_rep) / (o$heat_sold_mwh * 3.6 * AF)
    g <- function(pr) {
      .finance(o$capex, o$opex, o$heat_sold_mwh, pr, o$power_mw, o$depth, e, inv, sde)$npv
    }
    out$breakeven_eur_gj[i] <- tryCatch(stats::uniroot(g, c(-50, 300))$root, error = function(err) NA_real_)
    if (!is.null(f$flows)) {
      flows[i] <- list(f$flows)
    }
  }
  attr(out, "flows") <- flows
  out
}

# Whole chain ####

#' A geothermal heat project from observations to value
#'
#' Runs the whole chain for one site and one set of heat users and picks the aquifer that gives the best
#' project for the investor of the set-up:
#' \enumerate{
#'   \item \code{\link{project_reservoir}}: aquifer properties from a basin model, a layer table or a prospect
#'     table;
#'   \item \code{\link{project_doublet}}: flow, temperature and power of a doublet in each aquifer;
#'   \item \code{\link{project_demand}}: the heat users, any sector;
#'   \item \code{\link{project_network}}: transport pipeline and distribution network (straight-line or routed
#'     on streets with \code{\link{design_network}});
#'   \item \code{\link{project_costs}}: heat sold, investment and running costs;
#'   \item \code{\link{project_value}}: cash flow, NPV, debt cover, IRR and break-even price for the investor.
#' }
#' What differs between countries and companies (costs, subsidies, tax, financing, well design) sits in the
#' \code{setup} (\code{\link{project_setup}}); each step can also be called on its own and its output edited.
#' @param reservoir a basin model, layer table or prospect table (see \code{\link{project_reservoir}}).
#' @param demand clients (see \code{\link{project_demand}}).
#' @param setup a \code{\link{project_setup}}.
#' @param site doublet location \code{c(x, y)}; default the location of the reservoir table.
#' @param network optional routed network from \code{\link{design_network}}.
#' @param streets optional street polylines to route the heat network on (see \code{\link{project_network}}).
#' @param engine \code{"full"} doublet engine or the fast \code{"screen"}, see \code{\link{project_doublet}}.
#' @param ... passed to \code{\link{project_reservoir}}.
#' @return an object of class \code{bm_project}: \code{setup}, \code{reservoir}, \code{doublets}, \code{demand},
#'   \code{network}, \code{options} (every aquifer, all costs and values), \code{best} (the chosen aquifer) and
#'   \code{cashflow} (its year-by-year cash flow).
#' @examples
#' layers <- data.frame(id = c("upper sand", "lower sand"), top_depth = c(1800, 2400),
#'                      thickness = c(80, 120), lithology = "sandstone", perm_md = c(250, 400),
#'                      temp_c = c(70, 88))
#' users <- data.frame(x = c(1500, 1800, 2100), y = c(200, -300, 400),
#'                     annual_MWh = c(40000, 25000, 30000))
#' p <- geothermal_project(layers, project_demand(users, hours = 5000, price_eur_gj = 14),
#'                         project_setup("NL"), site = c(0, 0))
#' p
#' @export
geothermal_project <- function(reservoir, demand, setup = project_setup("NL"), site = NULL, network = NULL,
                               streets = NULL, engine = c("full", "screen"), ...) {
  engine <- match.arg(engine)
  stopifnot(inherits(setup, "bm_setup"))
  if (is.null(site)) {
    site <- if (is.data.frame(reservoir) && all(c("x", "y") %in% names(reservoir))) { c(reservoir$x[1], reservoir$y[1]) } else { c(0, 0) }
  }
  res <- project_reservoir(reservoir, site = site, ...)
  dem <- if (all(c("annual_MWh", "peak_mw", "min_temp_c", "return_temp_c", "price_eur_gj") %in% names(demand))) {
    demand
  } else {
    project_demand(demand)
  }
  t_ret <- sum(dem$annual_MWh * dem$return_temp_c) / sum(dem$annual_MWh)
  dbl <- project_doublet(res, setup, t_return = t_ret, engine = engine)
  net <- project_network(dem, site, network = network, streets = streets, setup = setup)
  cst <- project_costs(dbl, dem, net, setup)
  val <- project_value(cst, setup)
  ok <- which(val$status == "ok")
  best <- NULL
  flows <- NULL
  if (length(ok)) {
    score <- ifelse(val$feasible[ok], val$npv[ok], val$npv[ok] - 1e15)
    b <- ok[which.max(score)]
    best <- val[b, ]
    flows <- attr(val, "flows")[[b]]
  }
  structure(list(setup = setup, reservoir = res, doublets = dbl, demand = dem, network = net, options = val,
                 best = best, cashflow = flows), class = "bm_project")
}

#' @export
print.bm_project <- function(x, ...) {
  cur <- x$setup$currency
  cat(sprintf("Geothermal project (set-up '%s', investor %s)\n", x$setup$name, x$setup$investor$type))
  cat(sprintf("  %d aquifer(s) from %s; %d client(s), %.1f GWh/yr; transport pipeline %.0f m%s\n",
              nrow(x$reservoir), x$reservoir$source[1], nrow(x$demand), sum(x$demand$annual_MWh) / 1000,
              x$network$pipe_m, if (x$network$routed) { ", routed network" } else { "" }))
  o <- x$options
  tab <- data.frame(aquifer = o$id, depth_m = round(o$depth), T_C = round(o$production_temp, 1),
                    flow_m3h = round(o$q_m3h), MW = round(o$power_mw, 2), sold_GWh = round(o$heat_sold_mwh / 1000, 1),
                    capex_M = round(o$capex / 1e6, 1), npv_M = round(o$npv / 1e6, 1), dscr = round(o$min_dscr, 2),
                    breakeven = round(o$breakeven_eur_gj, 1), status = o$status, stringsAsFactors = FALSE)
  print(tab, row.names = FALSE)
  if (is.null(x$best)) {
    cat("  no aquifer gives a working project\n")
  } else {
    b <- x$best
    cat(sprintf("  best: %s, %.1f MW, %.0f GWh/yr sold, investment %.1f M%s, decision NPV %.1f M%s -> %s\n",
                b$id, b$power_mw, b$heat_sold_mwh / 1000, b$capex / 1e6, cur, b$npv / 1e6, cur,
                if (b$feasible) { "feasible" } else { "not feasible" }))
  }
  invisible(x)
}

#' @export
summary.bm_project <- function(object, ...) {
  object$options
}
