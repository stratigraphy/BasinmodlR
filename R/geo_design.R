# design.R -- well design / operation and economic assumptions
# (the parts of the problem that belong to the developer, not the client
# and not the geology)

#' Well design and operating strategy
#'
#' A depth-scalable vertical doublet design: the production casing runs to
#' the mid-point of the aquifer, with a liner section below the shoe.  The shoe
#' depth is \code{shoe_fraction} of the target depth but never shallower than
#' \code{pump_depth + 100} m.  Engineering geometry arguments carry generic
#' defaults; skin, efficiency and operating strategy are your choice.
#'
#' @param operation \code{"pressure"} (fixed pump pressure \code{pump_pressure_bar})
#'   or \code{"cop"} (adjust pump pressure to \code{cop_target} within
#'   \code{p_min_bar}..\code{p_max_bar}).
#' @param pump_pressure_bar fixed pump pressure (bar) if \code{operation = "pressure"}.
#' @param cop_target,p_min_bar,p_max_bar COP operation settings.
#' @param skin_prod,skin_inj skin factors.
#' @param pump_depth,pump_efficiency pump setting depth (m) and efficiency.
#' @param well_distance_m initial well spacing at reservoir level (m).
#' @param auto_spacing if \code{TRUE}, increase spacing when needed so the
#'   thermal front does not reach the producer within \code{lifetime_years}.
#' @param spacing_safety multiplier (>= 1) on the required spacing.
#' @param lifetime_years project life used for the breakthrough check.
#' @param aquifer_rhoc volumetric heat capacity of the saturated aquifer
#'   (J/m3/K), used in the Gringarten breakthrough estimate.
#' @param shoe_fraction,d_inner_in,roughness_milliinch,d_outer_in,segment_length_m generic well geometry.
#' @param mc_perm_factor,mc_thick_rel,mc_ntg_halfrange fall-back Monte Carlo
#'   spreads used when a prospect lacks its own uncertainty columns:
#'   P90 = k / factor, P10 = k * factor; thickness +/- relative SD; NTG +/- range.
#' @return a \code{gx_design} list.
#' @export
well_design <- function(operation = c("pressure", "cop"),
                        pump_pressure_bar = 20, cop_target = 20,
                        p_min_bar = 2, p_max_bar = 60,
                        skin_prod = 2, skin_inj = 0.5,
                        pump_depth = 500, pump_efficiency = 0.6,
                        well_distance_m = 1500, auto_spacing = TRUE,
                        spacing_safety = 1.2, lifetime_years = 30,
                        aquifer_rhoc = 2.6e6,
                        shoe_fraction = 0.3, d_inner_in = c(9.625, 7),
                        roughness_milliinch = 1.38, d_outer_in = 8.5,
                        segment_length_m = 100,
                        mc_perm_factor = 2, mc_thick_rel = 0.15,
                        mc_ntg_halfrange = 0.1) {
  structure(list(operation = match.arg(operation),
                 pump_pressure_bar = pump_pressure_bar, cop_target = cop_target,
                 p_min_bar = p_min_bar, p_max_bar = p_max_bar,
                 skin_prod = skin_prod, skin_inj = skin_inj,
                 pump_depth = pump_depth, pump_efficiency = pump_efficiency,
                 well_distance_m = well_distance_m, auto_spacing = auto_spacing,
                 spacing_safety = spacing_safety, lifetime_years = lifetime_years,
                 aquifer_rhoc = aquifer_rhoc, shoe_fraction = shoe_fraction,
                 d_inner_in = d_inner_in, roughness_milliinch = roughness_milliinch,
                 d_outer_in = d_outer_in, segment_length_m = segment_length_m,
                 mc_perm_factor = mc_perm_factor, mc_thick_rel = mc_thick_rel,
                 mc_ntg_halfrange = mc_ntg_halfrange),
            class = "gx_design")
}

#' Economic assumptions that scale with the prospect
#'
#' Wraps everything \code{economics_spec} needs except the
#' items the client or the prospect fix (heat price, running hours, well cost
#' at depth, heat-exchanger size).  All values are mandatory: use
#' \code{\link{example_assumptions}} only as a template.
#'
#' @param well_cost_coef length-3 coefficients, see \code{well_cost_polynomial}.
#' @param well_cost_scaling market multiplier on the cost curve.
#' @param hx_fixed,hx_per_mw heat-exchanger capex: fixed (million) plus per MW.
#' @param capex_pumps,capex_other pump and other capital cost (million);
#'   \code{capex_other} excludes any client pipeline (added automatically).
#' @param n_pumps,pump_refurbishment,pump_replacement_years pump economics.
#' @param opex_fixed_rate,opex_variable_rate OPEX parameters.
#' @param electricity_price per kWh.
#' @param tax_rate,discount_rate,depreciation_years,loss_carry_forward_years,investment_deduction,subsidy fiscal
#'   parameters.
#' @param lifetime_years,drilling_years,lagging_years timing.
#' @return a \code{gx_assumptions} list.
#' @export
econ_assumptions <- function(well_cost_coef, well_cost_scaling,
                             hx_fixed, hx_per_mw, capex_pumps, capex_other,
                             n_pumps, pump_refurbishment, pump_replacement_years,
                             opex_fixed_rate, opex_variable_rate,
                             electricity_price, tax_rate, discount_rate,
                             depreciation_years, loss_carry_forward_years,
                             investment_deduction, subsidy,
                             lifetime_years, drilling_years, lagging_years) {
  stopifnot(length(well_cost_coef) == 3)
  structure(as.list(environment()), class = "gx_assumptions")
}

#' Illustrative economic assumptions (template only)
#'
#' The values are the generic worked example from the doublet demo script (\code{inst/scripts/doublet_example_run.R}).
#' They are placeholders to be replaced with local costs and fiscal terms.
#' @return a \code{gx_assumptions}.
#' @export
example_assumptions <- function() {
  econ_assumptions(well_cost_coef = c(2.2e-7, 7.0e-4, 2.5e-2),
                   well_cost_scaling = 1.5, hx_fixed = 0.3, hx_per_mw = 0.1,
                   capex_pumps = 0.5, capex_other = 1.0, n_pumps = 1,
                   pump_refurbishment = 0.25, pump_replacement_years = 5,
                   opex_fixed_rate = 0.05, opex_variable_rate = 0,
                   electricity_price = 0.10, tax_rate = 0.25, discount_rate = 0.07,
                   depreciation_years = 10, loss_carry_forward_years = 0,
                   investment_deduction = 0, subsidy = 0,
                   lifetime_years = 30, drilling_years = 2, lagging_years = 0)
}
