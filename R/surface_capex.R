# 11-capex.R -- design-driven capital cost build-up
#
# Bottom-up build cost for the whole scheme, assembled from the design
# rather than from a lump-sum assumption: wells sized from the drilled
# depth, surface plant from the installed capacities, network from the
# routed trench and its actual diameters, connections from the client list.
#
# The result plugs straight into the cash-flow model in 05-economics.R via
# `as_economics_capex()`, so the two costing routes agree by construction:
# design -> CAPEX -> NPV / UTC.
#
# Every unit rate is a required argument. Construction cost is the most
# location- and time-specific quantity in the whole model; a table of Dutch
# 2012 rates would be actively misleading somewhere else in 2026.

#' Capital cost of the surface energy centre
#'
#' @param geo_capacity_kW installed geothermal capacity at the heat exchanger.
#' @param peak_capacity_kW installed peak-boiler capacity.
#' @param hp_capacity_kW installed heat-pump capacity (0 if none).
#' @param c_hx cost per kW of geothermal heat exchanger and its pipework.
#' @param c_boiler cost per kW of installed peak boiler.
#' @param c_heat_pump cost per kW of installed heat pump.
#' @param c_building fixed cost of the energy-centre building, civils,
#'   electrical supply, controls and connection to the grid.
#' @return a named vector of cost items (currency units).
#' @export
capex_plant <- function(geo_capacity_kW, peak_capacity_kW,
                        hp_capacity_kW = 0,
                        c_hx, c_boiler, c_heat_pump = 0, c_building) {
  c(heat_exchanger = geo_capacity_kW * c_hx,
    peak_boiler    = peak_capacity_kW * c_boiler,
    heat_pump      = hp_capacity_kW * c_heat_pump,
    energy_centre  = c_building)
}

#' Capital cost of the subsurface
#'
#' @param depth_md drilled measured depth of one well (m).
#' @param n_wells number of wells (2 for a doublet).
#' @param well_cost_coef length-3 polynomial coefficients, see
#'   \code{\link{well_cost_polynomial}}; cost in MILLION currency units.
#' @param well_cost_scaling market and contingency multiplier.
#' @param esp_cost cost of the downhole production pump and its completion.
#' @param testing_cost well testing, logging and stimulation.
#' @param exploration_cost seismic, permitting and pre-drill studies.
#' @return a named vector of cost items (currency units, not millions).
#' @export
capex_subsurface <- function(depth_md, n_wells = 2, well_cost_coef,
                             well_cost_scaling = 1, esp_cost = 0,
                             testing_cost = 0, exploration_cost = 0) {
  per_well <- well_cost_polynomial(depth_md, well_cost_coef,
                                   well_cost_scaling) * 1e6
  c(wells = n_wells * per_well,
    downhole_pump = esp_cost,
    well_testing = testing_cost,
    exploration = exploration_cost)
}

#' Capital cost of client connections
#'
#' @param n_clients number of connections.
#' @param peak_kW vector of client peak loads (kW).
#' @param c_substation_fixed fixed cost per substation.
#' @param c_substation_per_kW cost per kW of substation capacity.
#' @param c_metering cost per connection for metering and controls.
#' @param c_internal_works optional cost per connection for work inside the
#'   building (replacing emitters, removing the old boiler).
#' @return a named vector of cost items.
#' @export
capex_connections <- function(n_clients, peak_kW, c_substation_fixed,
                              c_substation_per_kW, c_metering = 0,
                              c_internal_works = 0) {
  c(substations = n_clients * c_substation_fixed +
                  sum(peak_kW) * c_substation_per_kW,
    metering = n_clients * c_metering,
    internal_works = n_clients * c_internal_works)
}

#' Assemble the full project CAPEX
#'
#' @param subsurface,plant,network,connections named numeric vectors of cost
#'   items; \code{network} is typically
#'   \code{c(mains = net$cost_main, services = net$cost_service)}.
#' @param contingency fraction added to the sum of all direct costs.
#' @param development fraction added for design, project management,
#'   permitting and financing fees.
#' @return an object of class \code{gd_capex}: an itemised data frame plus
#'   group and grand totals.
#' @export
capex_build <- function(subsurface, plant, network, connections,
                        contingency = 0.15, development = 0.08) {
  grp <- function(v, g) data.frame(group = g, item = names(v),
                                   cost = as.numeric(v),
                                   stringsAsFactors = FALSE)
  items <- rbind(grp(subsurface, "subsurface"), grp(plant, "plant"),
                 grp(network, "network"), grp(connections, "connections"))
  items <- items[items$cost > 0, , drop = FALSE]
  direct <- sum(items$cost)
  items <- rbind(items,
                 data.frame(group = "indirect", item = "contingency",
                            cost = direct * contingency),
                 data.frame(group = "indirect", item = "development",
                            cost = direct * development))
  total <- sum(items$cost)
  structure(list(items = items, direct = direct, total = total,
                 by_group = .group_stat(items$cost, items$group, sum),
                 contingency = contingency, development = development),
            class = "gd_capex")
}

#' @export
print.gd_capex <- function(x, ...) {
  cat("<gd_capex> capital cost build-up\n")
  it <- x$items[order(-x$items$cost), ]
  for (i in seq_len(nrow(it))) {
    cat(sprintf("  %-12s %-18s %12s\n", it$group[i], it$item[i],
              format(round(it$cost[i]), big.mark = " ")))
  }
  cat(sprintf("  %-31s %12s\n", "TOTAL",
              format(round(x$total), big.mark = " ")))
  invisible(x)
}

#' Convert a design-driven CAPEX into cash-flow model inputs
#'
#' Maps the itemised build cost onto the four capital arguments of
#' \code{\link{economics_spec}}, converting to millions and spreading the
#' indirect costs pro rata across the direct items so that nothing is lost.
#'
#' @param x a \code{gd_capex}.
#' @return a named list with \code{capex_wells}, \code{capex_heat_exchanger},
#'   \code{capex_pumps} and \code{capex_other}, in millions.
#' @examples
#' \dontrun{
#'   cx <- capex_build(sub, plant, net, conn)
#'   args <- as_economics_capex(cx)
#'   econ <- do.call(economics_spec, c(args, list(lifetime_years = 30, ...)))
#' }
#' @export
as_economics_capex <- function(x) {
  stopifnot(inherits(x, "gd_capex"))
  uplift <- x$total / x$direct
  pick <- function(items) {
    s <- sum(x$items$cost[x$items$item %in% items])
    s * uplift / 1e6
  }
  list(capex_wells = pick(c("wells", "well_testing", "exploration")),
       capex_heat_exchanger = pick(c("heat_exchanger", "energy_centre",
                                     "peak_boiler", "heat_pump")),
       capex_pumps = pick(c("downhole_pump")),
       capex_other = pick(c("mains", "services", "substations", "metering",
                            "internal_works")))
}

#' Specific cost indicators
#'
#' The numbers a developer or a lender actually compares between schemes.
#'
#' @param capex a \code{gd_capex}.
#' @param coupled a \code{gd_coupled} from \code{\link{couple_doublet}}.
#' @param network a \code{gd_network}.
#' @param n_clients number of connections.
#' @return a named vector of specific costs.
#' @export
capex_indicators <- function(capex, coupled, network, n_clients) {
  c(total = capex$total,
    per_kW_geo = capex$total / coupled$geo_capacity_kW,
    per_MWh_delivered_yr = capex$total / coupled$energy_total_MWh,
    per_connection = capex$total / n_clients,
    per_m_trench = capex$total / network$trench_m,
    network_share = unname(capex$by_group[["network"]] / capex$total),
    subsurface_share = unname(capex$by_group[["subsurface"]] / capex$total),
    linear_heat_density = coupled$energy_total_MWh / network$trench_m)
}
