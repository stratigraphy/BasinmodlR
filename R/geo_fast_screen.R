# fast_screen.R -- closed-form map screening (MWth and UTC per cell)
#
# A vectorised version of the screening model in Arts (2018, MSc thesis,
# Utrecht University / Nuon), itself built on Van Wees et al. (2012).  It is
# meant for the MAP stage: thousands of cells in a fraction of a second,
# to find where the full doublet engine is worth running.  It is NOT a
# replacement for screen_prospects(): no wellbore traverse, no pump curve,
# no breakthrough, no network.

#' Brine viscosity of the screening model (Van Wees et al. 2012, eq. 4)
#'
#' @param temp_c temperature (degC).
#' @param salinity mass fraction (0.07 = 70,000 ppm).
#' @return viscosity in centipoise.
#' @export
screen_viscosity_cp <- function(temp_c, salinity) {
  s <- salinity
  0.1 + 0.333 * s + (1.65 + 91.9 * s^3) *
    exp(-(0.42 * (s^0.8 - 0.17)^2 + 0.045) * pmax(temp_c, 0)^0.8)
}

#' Maximum admissible overpressure between the wells
#'
#' Two forms occur in the thesis: the body text gives \code{0.029 * depth} bar,
#' the appendix \dQuote{standard input} gives \code{0.0122 * depth + 28} bar
#' (both from the NLOG geomechanics sheet).  They agree near 1.5 km and differ
#' by 10 % at 3 km.  The appendix form is the default because it is the one the
#' QGIS model was run with.  Both are Dutch regulatory/geomechanical choices: set
#' \code{dp_bar} yourself elsewhere.
#' @param depth_m depth (m).
#' @param rule \code{"linear"} (0.0122 z + 28) or \code{"proportional"} (0.029 z).
#' @return bar.
#' @export
admissible_overpressure_bar <- function(depth_m, rule = c("linear", "proportional")) {
  rule <- match.arg(rule)
  if (rule == "linear") {
    0.0122 * depth_m + 28
  } else {
    0.029 * depth_m
  }
}

#' Closed-form doublet power for map cells
#'
#' \eqn{Q = \Delta p \cdot 2\pi k H / (\mu (\ln(L/R_w) + S))},
#' \eqn{P = \Delta T \cdot Q \cdot 1.2\times 10^{-3}} (Q in m3/h, P in MWth),
#' with the flow capped at \code{q_max} (the thesis uses 300 m3/h) and zero where
#' the producer is not hotter than the injection temperature.
#'
#' Skin enters with its physical sign (\eqn{+S}): a positive skin reduces the flow.
#' @param depth_m aquifer top depth (m TVD).
#' @param thickness_m gross thickness (m).
#' @param perm_md permeability (mD).
#' @param temp_c aquifer temperature (degC); if \code{NULL} it is computed from
#'   \code{gradient_c_km} and \code{surface_temp} at mid-aquifer.
#' @param ntg net-to-gross (default 1: ThermoGIS-type thickness and permeability
#'   maps are often already net).
#' @param salinity mass fraction.
#' @param t_inj injection temperature (degC).
#' @param spacing_m well distance (m).
#' @param rw_m well radius (m).
#' @param skin skin factor.
#' @param q_max flow cap (m3/h).
#' @param dp_bar overpressure between the wells (bar); default from
#'   \code{\link{admissible_overpressure_bar}} at mid-aquifer.
#' @param dp_rule rule passed to \code{admissible_overpressure_bar}.
#' @param gradient_c_km,surface_temp used only when \code{temp_c} is \code{NULL}.
#' @return data frame: \code{temp_c, dp_bar, visc_cp, q_m3h, kg_s, mwth, capped}.
#' @export
screen_mwth <- function(depth_m, thickness_m, perm_md, temp_c = NULL, ntg = 1,
                        salinity = 0.07, t_inj = 30, spacing_m = 1500, rw_m = 0.1,
                        skin = 2, q_max = 300, dp_bar = NULL, dp_rule = "linear",
                        gradient_c_km = 31, surface_temp = 10) {
  zmid <- depth_m + thickness_m / 2
  if (is.null(temp_c)) {
    temp_c <- surface_temp + gradient_c_km * zmid / 1000
  }
  if (is.null(dp_bar)) {
    dp_bar <- admissible_overpressure_bar(zmid, dp_rule)
  }
  mu <- screen_viscosity_cp(temp_c, salinity) / 1000            # Pa s
  k <- perm_md * 9.869233e-16
  den <- mu * (log(spacing_m / rw_m) + skin)
  q <- dp_bar * 1e5 * 2 * pi * k * thickness_m * ntg / den * 3600   # m3/h
  q[!is.finite(q) | q < 0] <- 0
  capped <- q > q_max
  q <- pmin(q, q_max)
  dT <- temp_c - t_inj
  p <- ifelse(dT > 0, dT * q * 1.2e-3, 0)
  data.frame(temp_c = temp_c, dp_bar = dp_bar, visc_cp = mu * 1000, q_m3h = q,
             kg_s = q / 3.6, mwth = p, capped = capped)
}

#' Add the closed-form screening columns to a prospect table
#' @param prospects a \code{gx_prospects}.
#' @param ... passed to \code{\link{screen_mwth}} (e.g. \code{t_inj}, \code{spacing_m}).
#' @return the table with columns prefixed \code{fast_}.
#' @export
fast_screen_prospects <- function(prospects, ...) {
  a <- list(...)
  base <- list(depth_m = prospects$top_depth, thickness_m = prospects$thickness,
               perm_md = prospects$permeability_md, ntg = prospects$ntg,
               salinity = prospects$salinity_ppm / 1e6,
               gradient_c_km = prospects$gradient_c_km, surface_temp = prospects$surface_temp)
  r <- do.call(screen_mwth, utils::modifyList(base, a))
  names(r) <- paste0("fast_", names(r))
  cbind(prospects, r)
}

#' Thesis-style unit technical cost (levelised cost) for map cells
#'
#' Reproduces the QGIS UTC chain of the thesis: capex from a depth polynomial,
#' debt/equity split with an annuity loan, inflating OPEX and periodic pump
#' replacement, tax on (costs + interest + depreciation), everything discounted
#' at the required return on equity, and
#' \eqn{UTC = (equity + \sum PV(costs + debt service - tax)) / \sum PV(GJ)}.
#'
#' It is a levelised cost with the cost of capital in it, so it is NOT the same
#' number as the break-even price from \code{doublet_utc}.
#' Cells with no power (or a UTC at or below zero) return \code{NA}: the thesis
#' needed a correction step because a negative power gave a negative, i.e.
#' falsely attractive, UTC.
#'
#' Defaults are the thesis' Table 3 (TNO/Vattenfall style Dutch values,
#' illustrative elsewhere).
#' @param mwth power (MWth), vector.
#' @param depth_m well depth (m).
#' @param financing \code{"loan"} (80 \% debt) or \code{"internal"} (Vattenfall:
#'   no debt, equity share 100 \%).
#' @param well_cost_coef coefficients of \eqn{c_2 z^2 + c_1 z + c_0} (EUR per well).
#' @param well_cost_scaling,stimulation,n_wells,pump_capex well and pump capex inputs (EUR).
#' @param heat_plant_per_mw direct heat plant capex (EUR per MWth).
#' @param elec_price EUR per MWh electricity.
#' @param cop pumping COP.
#' @param full_load_hours,lifetime,fixed_om,inflation,loan_rate,required_return,equity_share,tax,loan_term,depreciation_years,pump_interval
#'   financial inputs.
#' @return numeric vector, EUR per GJ.
#' @export
screen_utc <- function(mwth, depth_m, financing = c("loan", "internal"),
                       well_cost_coef = c(0.2, 700, 250000), well_cost_scaling = 1.2,
                       stimulation = 0, n_wells = 2, pump_capex = 5e5,
                       heat_plant_per_mw = 150000, elec_price = 80, cop = 17,
                       full_load_hours = 6000, lifetime = 30, fixed_om = 0.02,
                       inflation = 0.02, loan_rate = 0.05, required_return = 0.15,
                       equity_share = 0.20, tax = 0.255, loan_term = 30,
                       depreciation_years = 7, pump_interval = 5) {
  financing <- match.arg(financing)
  n <- max(length(mwth), length(depth_m))
  mwth <- rep_len(mwth, n)
  depth_m <- rep_len(depth_m, n)
  well <- well_cost_scaling * (well_cost_coef[1] * depth_m^2 + well_cost_coef[2] * depth_m +
                                 well_cost_coef[3])
  sub_capex <- (stimulation + well) * n_wells + pump_capex
  heat_capex <- mwth * heat_plant_per_mw
  inv <- sub_capex + heat_capex
  eq_sh <- if (financing == "internal") { 1 } else { equity_share }
  equity <- eq_sh * inv
  debt <- inv - equity
  pay <- if (loan_rate > 0 && loan_term > 0) { debt * loan_rate / (1 - (1 + loan_rate)^(-loan_term)) } else { 0 * debt }
  opex0 <- mwth * full_load_hours * elec_price / cop + fixed_om * inv
  gj <- mwth * full_load_hours * 3.6
  resid <- debt
  pv_cost <- 0
  pv_gj <- 0
  for (y in seq_len(lifetime)) {
    interest <- resid * loan_rate
    repay <- if (y <= loan_term) { pay - interest } else { 0 }
    cost <- opex0 * (1 + inflation)^(y - 1) +
      if (y %% pump_interval == 0 && y < lifetime) { pump_capex } else { 0 }
    dep <- if (y <= depreciation_years) { inv / depreciation_years } else { 0 }
    tax_y <- tax * (cost + interest + dep)          # shield on costs, thesis convention
    pv_cost <- pv_cost + (cost + (if (y <= loan_term) { pay } else { 0 }) - tax_y) / (1 + required_return)^y
    pv_gj <- pv_gj + gj / (1 + required_return)^y
    resid <- pmax(resid - repay, 0)
  }
  u <- (equity + pv_cost) / pv_gj
  u[!is.finite(u) | mwth <= 0 | u <= 0] <- NA_real_
  u
}

#' Thesis (TNO/Vattenfall style) Dutch financial defaults, as an assumption set
#'
#' Table 3 of Arts (2018): 30 years, well cost scaling 1.2, pump 500 kEUR, direct
#' heat plant 150 kEUR/MWth, 2 % fixed O&M, 25.5 % tax, 7 years depreciation, discount
#' 15 %, electricity 80 EUR/MWh.  Mapped onto the full-model
#' \code{\link{econ_assumptions}} (well cost polynomial 0.2 z^2 + 700 z + 250,000 EUR in
#' million via 1e-6).  Illustrative Dutch values: replace for other settings.
#' @return a \code{gx_assumptions}.
#' @export
thesis_assumptions <- function() {
  econ_assumptions(well_cost_coef = c(2e-7, 7e-4, 0.25), well_cost_scaling = 1.2,
                   hx_fixed = 0, hx_per_mw = 0.15, capex_pumps = 0.5, capex_other = 0,
                   n_pumps = 1, pump_refurbishment = 1, pump_replacement_years = 5,
                   opex_fixed_rate = 0.02, opex_variable_rate = 0,
                   electricity_price = 0.08, tax_rate = 0.255, discount_rate = 0.15,
                   depreciation_years = 7, loss_carry_forward_years = 0,
                   investment_deduction = 0, subsidy = 0,
                   lifetime_years = 30, drilling_years = 1, lagging_years = 0)
}

#' Calibrate the closed-form screen against full-engine runs
#'
#' The closed-form screen uses an overpressure between the wells; the full engine
#' works at what the pump and the well hydraulics allow.  Choosing the single
#' effective \code{dp_bar} that best reproduces a set of full runs (least squares
#' on log power) turns the fast screen into a useful map filter for that basin and
#' design.  On the Den Haag grid the rank correlation rises from 0.63 (admissible
#' overpressure of about 50 bar) to 0.98 at the calibrated value.
#' @param screen a \code{gx_screen} (from \code{\link{screen_prospects}}).
#' @param prospects the prospect table that was screened.
#' @param dp_range search range (bar).
#' @param min_mw ignore cells whose full-engine power is below this (MW).
#' @param ... passed to \code{\link{fast_screen_prospects}} (injection temperature, spacing, skin ...).
#' @return list: \code{dp_bar}, \code{spearman}, \code{median_ratio}, \code{n}.
#' @export
calibrate_fast_screen <- function(screen, prospects, dp_range = c(2, 80), min_mw = 0.2, ...) {
  r <- screen$results[screen$results$status == "ok", c("id", "power_mw")]
  g <- seq(dp_range[1], dp_range[2], by = 0.5)
  pre <- merge(r, prospects, by = "id")
  pre <- pre[pre$power_mw >= min_mw, ]
  if (nrow(pre) < 5) {
    stop("Too few full-engine results above `min_mw` to calibrate.")
  }
  pre <- prospect_table(pre[, setdiff(names(pre), "power_mw")])
  full <- r$power_mw[match(pre$id, r$id)]
  sse <- numeric(length(g))
  for (i in seq_along(g)) {
    f <- fast_screen_prospects(pre, dp_bar = g[i], ...)$fast_mwth
    ok <- f > 0
    if (sum(ok) < 5) {
      sse[i] <- Inf
    } else {
      sse[i] <- mean((log(f[ok]) - log(full[ok]))^2)
    }
  }
  best <- g[which.min(sse)]
  f <- fast_screen_prospects(pre, dp_bar = best, ...)$fast_mwth
  list(dp_bar = best, spearman = suppressWarnings(stats::cor(f, full, method = "spearman")),
       median_ratio = stats::median(f / full), n = nrow(pre))
}
