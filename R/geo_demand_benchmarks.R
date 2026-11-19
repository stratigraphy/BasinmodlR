# demand_benchmarks.R -- demand estimates when no energy data exist
# (Arts 2018: offices from footprint and height, industry from CO2,
# utilities from a measured base-load fraction)

#' Floors of a building from its height
#'
#' @param height_m building height above ground (m): top minus ground level (the
#'   Dutch 3D height maps are relative to NAP, so subtract the minimum first).
#' @param floor_height_m storey height.  The thesis uses 3.7 m for offices; its own
#'   table of 47 Dutch towers (>100 m) has median 3.63 m and mean 3.69 m, which is
#'   a tall-building value, so check it for low-rise stock.
#' @return number of floors (at least 1).
#' @export
floors_from_height <- function(height_m, floor_height_m = 3.7) {
  pmax(1, round(height_m / floor_height_m))
}

#' Gas use of offices by size class (ECN benchmark, Sipma 2016)
#'
#' m3 natural gas per m2 floor area per year for the size classes of the thesis'
#' table 11: 12.6 (<500 m2) falling to 7.2 (>20,000 m2).  Dutch benchmark; replace
#' for other countries.
#' @param floor_area_m2 total floor area of the building (m2).
#' @return m3 gas per m2 per year.
#' @export
office_gas_intensity <- function(floor_area_m2) {
  br <- c(0, 500, 1000, 2000, 5000, 10000, 20000, Inf)
  v <- c(12.6, 11.1, 10.1, 9.7, 9.2, 7.4, 7.2)
  v[findInterval(floor_area_m2, br, left.open = TRUE, rightmost.closed = TRUE)]
}

#' Office heat demand from footprint and height
#'
#' @param footprint_m2 footprint area (m2).
#' @param height_m height above ground (m); \code{NULL} gives a single floor.
#' @param floor_height_m storey height.
#' @param kwh_per_m3_gas energy content of the gas (the thesis uses 9.77 kWh/m3, higher
#'   heating value of Dutch G-gas is about 9.8).
#' @return data frame: \code{floors, floor_area_m2, gas_m3_yr, demand_MWh_yr, mean_MW}.
#' @details The thesis' QGIS expression divides only the minimum height by the floor
#'   height (a misplaced parenthesis); here the whole height difference is divided.
#' @export
office_heat_demand <- function(footprint_m2, height_m = NULL, floor_height_m = 3.7,
                               kwh_per_m3_gas = 9.77) {
  fl <- if (is.null(height_m)) { rep(1, length(footprint_m2)) } else { floors_from_height(height_m, floor_height_m) }
  fa <- footprint_m2 * fl
  gas <- fa * office_gas_intensity(fa)
  mwh <- gas * kwh_per_m3_gas / 1000
  data.frame(floors = fl, floor_area_m2 = fa, gas_m3_yr = gas,
             demand_MWh_yr = mwh, mean_MW = mwh / 8760)
}

#' Heat demand implied by reported CO2 emissions
#'
#' If a site's CO2 comes from burning gas, \eqn{GJ = t_{CO2} / EF}.  Valid only
#' for fuel combustion, not for process emissions.
#' @param t_co2 tonnes CO2 per year.
#' @param ef_kg_per_gj emission factor (natural gas about 56.1 kg/GJ).
#' @param boiler_efficiency fraction of fuel energy that became useful heat.
#' @return data frame with \code{fuel_GJ, heat_MWh_yr, mean_MW}.
#' @export
heat_from_co2 <- function(t_co2, ef_kg_per_gj = 56.1, boiler_efficiency = 0.9) {
  fuel <- t_co2 * 1000 / ef_kg_per_gj
  mwh <- fuel * boiler_efficiency / 3.6
  data.frame(fuel_GJ = fuel, heat_MWh_yr = mwh, mean_MW = mwh / 8760)
}

#' Base load a measured load-duration curve gives for a client
#'
#' The thesis averaged five utility buildings' hourly data and read the level exceeded
#' for 6000 h: 3.67e-5 of the annual energy per hour (so a base load covering about
#' 22 % of annual heat).  That value is Dutch utility-building specific.
#' @param annual_MWh annual heat demand.
#' @param frac_per_hour load exceeded for \code{hours} h/yr, as fraction of annual energy per hour.
#' @param hours duration at which the fraction was read (default 6000).
#' @return data frame with \code{base_MW} and \code{base_coverage} (share of annual heat the base load covers).
#' @export
utility_base_load <- function(annual_MWh, frac_per_hour = 3.67e-5, hours = 6000) {
  data.frame(base_MW = annual_MWh * frac_per_hour,
             base_coverage = frac_per_hour * hours)
}
