# 10-surface.R -- surface plant and subsurface/surface coupling
#
# This is the piece the original DoubletCalc does not have. DoubletCalc
# takes the injection temperature as a free user input and reports a
# thermal power; it has no idea whether a heat network can actually run at
# that temperature, nor what the resulting flow does to pipe sizes.
#
# The coupling runs the other way round, as it does in reality:
#
# network return temperature  ->  brine injection temperature
# brine production temperature ->  achievable network supply temperature
# network design delta-T       ->  circulating flow -> pipe diameters
# pipe diameters               ->  trench cost and pumping power
#
# Lowering the network return temperature raises the doublet's output (a
# larger brine delta-T for the same flow) AND shrinks the pipes (a larger
# network delta-T for the same heat). Both effects pull the same way, which
# is why return temperature is the single most valuable design variable in
# a geothermal heat network -- and why a subsurface-only tool systematically
# misses the best design.

#' Specify the surface energy centre and network temperatures
#'
#' @param t_supply network design flow temperature (degC). Must suit the
#'   connected buildings: roughly 70-90 degC for an unrenovated radiator
#'   stock, 55-70 degC after renovation, 35-45 degC for underfloor systems.
#' @param t_return network design return temperature (degC). Everything in
#'   the economics is sensitive to this; see \code{\link{optimise_return_temp}}.
#' @param hx_approach temperature approach across the brine/water heat
#'   exchanger (K), typically 3-5 K for a plate exchanger.
#' @param t_ground undisturbed ground temperature at pipe burial depth (degC).
#' @param boiler_efficiency thermal efficiency of the peak-load boiler.
#' @param network_pump_efficiency overall efficiency of the distribution pumps.
#' @param heat_pump optional list describing a heat pump placed on the brine
#'   side after the geothermal heat exchanger: \code{cop} (seasonal COP),
#'   \code{t_brine_out} (evaporator outlet, which becomes the reinjection
#'   temperature; must be below \code{t_return + hx_approach}) and \code{t_out}
#'   (condenser outlet temperature delivered to the network). The heat pump
#'   cools the brine further, so the doublet delivers more heat, and adds its
#'   compressor work on top. \code{NULL} for direct use only.
#' @return an object of class \code{gd_surface}.
#' @export
surface_spec <- function(t_supply, t_return, hx_approach = 4,
                         t_ground = 10, boiler_efficiency = 0.92,
                         network_pump_efficiency = 0.70,
                         heat_pump = NULL) {
  stopifnot(t_supply > t_return, hx_approach >= 0)
  if (!is.null(heat_pump)) {
    if (is.null(heat_pump$cop) || heat_pump$cop <= 1) {
      stop("heat_pump$cop must be given and greater than 1.")
    }
    if (is.null(heat_pump$t_brine_out)) {
      stop("heat_pump$t_brine_out (evaporator outlet = reinjection temperature) ",
         "is required.")
    }
    if (heat_pump$t_brine_out >= t_return + hx_approach) {
      stop("heat_pump$t_brine_out must be below t_return + hx_approach (",
         t_return + hx_approach, " degC), or the heat pump extracts nothing.")
    }
    if (is.null(heat_pump$t_out)) {
      heat_pump$t_out <- t_supply
    }
  }
  structure(list(t_supply = t_supply, t_return = t_return,
                 hx_approach = hx_approach, t_ground = t_ground,
                 boiler_efficiency = boiler_efficiency,
                 network_pump_efficiency = network_pump_efficiency,
                 heat_pump = heat_pump,
                 delta_t = t_supply - t_return),
            class = "gd_surface")
}

#' @export
print.gd_surface <- function(x, ...) {
  cat(sprintf("<gd_surface> %.0f/%.0f degC (dT %.0f K), HX approach %.1f K%s\n",
              x$t_supply, x$t_return, x$delta_t, x$hx_approach,
              if (is.null(x$heat_pump)) { "" } else
                { sprintf(", heat pump COP %.1f", x$heat_pump$cop) }))
  invisible(x)
}

#' Couple the doublet to the heat network
#'
#' Sets the brine injection temperature from the network return temperature,
#' re-solves the doublet, and works out how much of the hourly load the
#' geothermal source can actually carry.
#'
#' The geothermal contribution in any hour is
#' \deqn{P_{geo}(h) = \min\left(P_{load}(h)\frac{T_{geo}-T_{ret}}{T_{sup}-T_{ret}},\;
#'       P_{geo,max}\right)}
#' The first term is the temperature limit: with the geothermal heat exchanger
#' in series ahead of the peak boiler, geothermal preheats the full circulating
#' flow from the return temperature up to \eqn{T_{geo}}, and the boiler lifts it
#' the rest of the way. When the doublet is hot enough to reach the supply
#' temperature on its own the term becomes 1 and the familiar
#' \eqn{\min(\textrm{load}, \textrm{capacity})} base-load rule is recovered.
#'
#' @param doublet a \code{gd_doublet} (its \code{injection_temp} is overridden).
#' @param surface a \code{gd_surface}.
#' @param load a \code{gd_load} from \code{\link{heat_load_profile}}.
#' @param network optional \code{gd_network}; if given, its heat loss and
#'   pumping power are added to the load and to the parasitic electricity.
#' @param well_pump_exponent exponent relating well-pump power to the
#'   fraction of geothermal capacity in use at part load (2 for an
#'   aquifer-dominated doublet, nearer 3 if well friction dominates).
#' @param well_min_turndown lowest fraction of design flow the downhole pump
#'   runs at. Electric submersible pumps cannot throttle without limit; below
#'   this the pump still draws power for this fraction of flow. The default
#'   0.35 is the ratio reported for Neustadt-Glewe, whose deep pump runs at
#'   about 40 m3/h in summer against a 110 m3/h maximum.
#' @param network_min_flow lowest fraction of design flow the distribution
#'   pumps circulate (to keep the far end of the network warm).
#' @param ... passed to \code{\link{doublet_simulate}}.
#' @return an object of class \code{gd_coupled}. Note the two energy totals:
#'   \code{energy_total_MWh} is what the plant PRODUCES (including network
#'   losses), \code{energy_delivered_MWh} is what clients RECEIVE and pay for.
#' @export
couple_doublet <- function(doublet, surface, load, network = NULL,
                           well_pump_exponent = 2, well_min_turndown = 0.35,
                           network_min_flow = 0.30, ...) {
  stopifnot(inherits(surface, "gd_surface"), inherits(load, "gd_load"))
  hp <- surface$heat_pump
  using_hp <- !is.null(hp)

  # The network return temperature sets the injection temperature
  # Without a heat pump the brine leaves the heat exchanger one approach above
  # the network return. With one, the heat-pump evaporator cools it further,
  # to hp$t_brine_out, and THAT is what is reinjected.
  t_hx_out <- surface$t_return + surface$hx_approach
  t_inj <- if (using_hp) { hp$t_brine_out } else { t_hx_out }
  d <- doublet
  d$injection_temp <- t_inj
  res <- doublet_simulate(d, ...)

  # The production temperature sets what the network can be given
  t_geo_direct <- res$production_temp - surface$hx_approach
  p_brine_kW <- res$thermal_power_mw * 1000       # all heat taken from the brine

  if (using_hp) {
    # Split the brine's heat by temperature interval (cp is near-constant over
    # the range): above t_hx_out it goes straight to the network; between
    # t_hx_out and t_brine_out it feeds the evaporator.
    span <- res$production_temp - t_inj
    p_direct_kW <- p_brine_kW * max(0, res$production_temp - t_hx_out) / span
    p_evap_kW   <- p_brine_kW - p_direct_kW
    p_hp_out_kW <- p_evap_kW * hp$cop / (hp$cop - 1)   # evaporator + compressor
    hp_el_max_kW <- p_hp_out_kW / hp$cop
    p_geo_max_kW <- p_direct_kW + p_hp_out_kW
    t_geo <- max(t_geo_direct, hp$t_out)
  } else {
    p_direct_kW <- p_brine_kW
    p_hp_out_kW <- 0
    hp_el_max_kW <- 0
    p_geo_max_kW <- p_brine_kW
    t_geo <- t_geo_direct
  }

  # Network losses become extra load the plant must cover
  loss_kW <- 0
  net_fric_kW <- net_sub_kW <- 0
  if (!is.null(network)) {
    hl <- network_heat_loss(network$edges$dn_mm, network$edges$length_m,
                            surface$t_supply, surface$t_return,
                            surface$t_ground)
    loss_kW <- unname(hl["loss_kW"])
    tm <- mean(c(surface$t_supply, surface$t_return))
    cp <- brine_heat_capacity(5e5, tm, 0)
    rho <- brine_density(5e5, tm, 0)
    q_peak <- (load$peak_kW + loss_kW) * 1000 / (cp * surface$delta_t) / rho
    dp_sub <- 1e5
    pp <- network_pump_power(
      critical_path_m = 0.6 * network$trench_m,
      mean_gradient_Pa_m = stats::median(network$edges$gradient_Pa_m),
      flow_m3_s = q_peak, dp_substation = dp_sub,
      pump_efficiency = surface$network_pump_efficiency)
    # split peak pump power into the friction part (head ~ flow^2, so power
    # ~ flow^3) and the substation part (fixed head, power ~ flow)
    net_sub_kW  <- dp_sub * q_peak / surface$network_pump_efficiency / 1000
    net_fric_kW <- unname(pp["power_kW"]) - net_sub_kW
  }

  delivered_kW  <- load$load_kW                   # what clients receive and pay for
  plant_load_kW <- delivered_kW + loss_kW         # what the plant must produce

  # Hourly split between geothermal (incl. heat pump) and peak boiler
  frac_T <- min(1, max(0, (t_geo - surface$t_return) / surface$delta_t))
  p_geo_h  <- pmin(plant_load_kW * frac_T, p_geo_max_kW)
  p_peak_h <- plant_load_kW - p_geo_h

  e_plant     <- sum(plant_load_kW) / 1000
  e_delivered <- sum(delivered_kW) / 1000
  e_geo  <- sum(p_geo_h) / 1000
  e_peak <- sum(p_peak_h) / 1000

  # peak plant is sized at the DESIGN condition, not the largest hour of one
  # synthetic weather year, which may or may not contain a design cold snap
  design_plant_kW <- load$peak_kW + loss_kW
  design_geo_kW   <- min(design_plant_kW * frac_T, p_geo_max_kW)
  peak_cap_kW <- max(design_plant_kW - design_geo_kW, max(p_peak_h))

  # Parasitic electricity, at part load
  # The doublet is throttled to follow load. Its pressure losses are
  # dominated by Darcy flow in the aquifer (linear in rate), so pump power
  # falls roughly with the square of the rate; `well_pump_exponent` lets you
  # move this towards 3 for a friction-dominated well. Distribution pumps
  # are speed-controlled: friction power ~ flow^3, substation power ~ flow.
  # Charging every pump at full power for 8760 hours -- as the first version
  # of this function did -- overstated parasitic electricity several-fold.
  frac_geo <- if (p_geo_max_kW > 0) { p_geo_h / p_geo_max_kW } else { 0 * p_geo_h }
  frac_pump <- ifelse(frac_geo > 0, pmax(frac_geo, well_min_turndown), 0)
  el_well_h <- res$pump_power_gross_kw * frac_pump^well_pump_exponent
  el_hp_h   <- hp_el_max_kW * frac_geo
  fq <- pmax(plant_load_kW / design_plant_kW, network_min_flow)
  el_net_h  <- net_fric_kW * fq^3 + net_sub_kW * fq
  el_MWh <- (sum(el_well_h) + sum(el_hp_h) + sum(el_net_h)) / 1000

  structure(list(
    doublet_result = res,
    surface = surface, load = load, network = network,
    injection_temp = t_inj,
    production_temp = res$production_temp,
    t_geo_to_network = t_geo,
    temperature_limited = t_geo < surface$t_supply,
    temperature_fraction = frac_T,
    geo_capacity_kW = p_geo_max_kW,
    geo_direct_kW = p_direct_kW,
    heat_pump_kW = p_hp_out_kW,
    peak_capacity_required_kW = peak_cap_kW,
    network_loss_kW = loss_kW,
    network_pump_kW = net_fric_kW + net_sub_kW,
    hourly = list(plant_kW = plant_load_kW, delivered_kW = delivered_kW,
                  geo_kW = p_geo_h, peak_kW = p_peak_h,
                  electricity_kW = el_well_h + el_hp_h + el_net_h),
    energy_total_MWh = e_plant,
    energy_delivered_MWh = e_delivered,
    energy_loss_MWh = e_plant - e_delivered,
    energy_geo_MWh = e_geo,
    energy_peak_MWh = e_peak,
    geothermal_share = e_geo / e_plant,
    geo_full_load_hours = if (p_geo_max_kW > 0) { e_geo * 1000 / p_geo_max_kW } else { 0 },
    electricity_MWh = el_MWh,
    electricity_split_MWh = c(well = sum(el_well_h), heat_pump = sum(el_hp_h),
                              network = sum(el_net_h)) / 1000,
    system_cop = e_plant / el_MWh
  ), class = "gd_coupled")
}

#' @export
print.gd_coupled <- function(x, ...) {
  cat("<gd_coupled> subsurface + surface design\n")
  cat(sprintf("  network               : %.0f / %.0f degC\n",
              x$surface$t_supply, x$surface$t_return))
  cat(sprintf("  brine injection       : %.1f degC\n", x$injection_temp))
  cat(sprintf("  brine production      : %.1f degC\n", x$production_temp))
  cat(sprintf("  geothermal to network : %.1f degC%s\n", x$t_geo_to_network,
              if (x$temperature_limited) {
                sprintf("  (below supply, %.0f%% of lift)",
                      100 * x$temperature_fraction)
              } else { "  (meets supply)" }))
  cat(sprintf("  geothermal capacity   : %.2f MW\n", x$geo_capacity_kW / 1000))
  cat(sprintf("  peak plant required   : %.2f MW\n",
              x$peak_capacity_required_kW / 1000))
  if (x$heat_pump_kW > 0) {
    cat(sprintf("  of which heat pump    : %.2f MW (direct %.2f MW)\n",
              x$heat_pump_kW / 1000, x$geo_direct_kW / 1000))
  }
  cat(sprintf("  heat at plant         : %.0f MWh/yr (%.0f delivered, %.0f lost)\n",
              x$energy_total_MWh, x$energy_delivered_MWh, x$energy_loss_MWh))
  cat(sprintf("  geothermal share      : %.1f%% (%.0f full-load hours)\n",
              100 * x$geothermal_share, x$geo_full_load_hours))
  cat(sprintf("  parasitic electricity : %.0f MWh/yr, system COP %.1f\n",
              x$electricity_MWh, x$system_cop))
  invisible(x)
}

#' Bridge a coupled scheme into the cash-flow model
#'
#' \code{\link{doublet_cashflow}} was written for a bare doublet: it multiplies
#' a thermal power by full-load hours to get heat sold, and a pump power by
#' the same hours to get electricity bought. A whole scheme sells more heat
#' than the doublet produces (the peak boiler makes up the rest) and buys more
#' electricity than the well pump uses (distribution pumps, and a heat pump if
#' fitted). Feeding the raw doublet result into the cash flow while costing a
#' whole network is the easiest way to get a badly wrong NPV.
#'
#' This returns a small stand-in whose power and hours reproduce the scheme's
#' actual energy flows, so that the existing cash-flow code stays valid.
#'
#' @param coupled a \code{gd_coupled}.
#' @param basis \code{"delivered"} prices all heat delivered to clients;
#'   \code{"geothermal"} prices only the geothermal share, which is the right
#'   basis if the peak boiler is owned and billed by someone else.
#' @param full_load_hours hours used for the conversion; defaults to the load
#'   profile's own value so that power times hours reproduces annual energy.
#' @return a list with the stand-in \code{result}, the \code{full_load_hours}
#'   to pass to \code{\link{economics_spec}}, and the annual energy it implies.
#' @export
as_economics_result <- function(coupled,
                                basis = c("delivered", "geothermal"),
                                full_load_hours = NULL) {
  stopifnot(inherits(coupled, "gd_coupled"))
  basis <- match.arg(basis)
  flh <- if (is.null(full_load_hours)) {
    coupled$load$full_load_hours
  } else { full_load_hours }
  # Heat lost from the pipes is produced but never sold. The first version
  # priced plant output and so earned revenue on the network's heat losses.
  mwh <- switch(basis,
                delivered  = coupled$energy_delivered_MWh,
                geothermal = coupled$energy_geo_MWh *
                  coupled$energy_delivered_MWh / coupled$energy_total_MWh)
  list(result = list(thermal_power_mw = mwh / flh,
                     pump_power_gross_kw = coupled$electricity_MWh * 1000 / flh),
       full_load_hours = flh,
       annual_MWh = mwh)
}

#' Variable operating cost of the peak boiler, per GJ of heat sold
#'
#' Expressed per GJ so it can be added directly to
#' \code{economics_spec(opex_variable_rate = ...)}.
#'
#' @param coupled a \code{gd_coupled}.
#' @param fuel_price price of boiler fuel per MWh of fuel input.
#' @param boiler_efficiency thermal efficiency of the peak boiler.
#' @param carbon_price optional price per tonne CO2.
#' @param emission_factor emissions per MWh of fuel (t CO2 per MWh);
#'   about 0.20 for natural gas on a lower-heating-value basis.
#' @return cost per GJ of heat sold.
#' @export
peak_fuel_opex_per_GJ <- function(coupled, fuel_price, boiler_efficiency = 0.92,
                                  carbon_price = 0, emission_factor = 0) {
  fuel_MWh <- coupled$energy_peak_MWh / boiler_efficiency
  cost <- fuel_MWh * fuel_price + fuel_MWh * emission_factor * carbon_price
  cost / (coupled$energy_delivered_MWh * 3.6)    # per GJ actually SOLD
}

#' Scan the network return temperature
#'
#' Walks a range of return temperatures and reports, for each, the doublet
#' output, the geothermal share, the circulating flow, the pipe cost and the
#' delivered heat. This is the coupled trade-off: a lower return temperature
#' raises geothermal output and shrinks the pipes, but needs better-performing
#' buildings and bigger emitters, which the model cannot cost for you.
#'
#' @param doublet a \code{gd_doublet}.
#' @param surface a \code{gd_surface} giving the supply temperature and the
#'   rest of the plant configuration; its return temperature is replaced.
#' @param load a \code{gd_load}.
#' @param t_return_range numeric vector of return temperatures to test (degC).
#' @param network_fn optional function taking the design delta-T and returning
#'   a \code{gd_network}; supply this to include the pipe-cost effect.
#' @return a data frame, one row per return temperature.
#' @export
scan_return_temp <- function(doublet, surface, load, t_return_range,
                             network_fn = NULL) {
  rows <- vector("list", length(t_return_range))
  for (i in seq_along(t_return_range)) {
    tr <- t_return_range[[i]]
    s <- surface
    s$t_return <- tr
    s$delta_t <- s$t_supply - tr
    net <- if (is.null(network_fn)) { NULL } else { network_fn(s$delta_t) }
    cp <- try(couple_doublet(doublet, s, load, net), silent = TRUE)
    if (inherits(cp, "try-error")) {
      next
    }
    rows[i] <- list(data.frame(
      t_return = tr,
      delta_t = s$delta_t,
      injection_temp = cp$injection_temp,
      production_temp = cp$production_temp,
      doublet_MW = cp$doublet_result$thermal_power_mw,
      brine_m3h = cp$doublet_result$q_vol_pump_m3h,
      geo_capacity_MW = cp$geo_capacity_kW / 1000,
      geothermal_share = cp$geothermal_share,
      geo_MWh = cp$energy_geo_MWh,
      delivered_MWh = cp$energy_delivered_MWh,
      electricity_MWh = cp$electricity_MWh,
      peak_MWh = cp$energy_peak_MWh,
      network_loss_kW = cp$network_loss_kW,
      network_cost = if (is.null(net)) { NA_real_ } else { net$cost_total },
      max_dn = if (is.null(net)) { NA_real_ } else { max(net$edges$dn_mm) }))
  }
  do.call(rbind, rows)
}

#' Choose the return temperature that minimises cost per unit of geothermal heat
#'
#' @inheritParams scan_return_temp
#' @param well_cost capital cost of the subsurface, held constant across the
#'   scan (same currency units as \code{network_fn}'s cost).
#' @return a list with the full \code{scan} table and the \code{best} row.
#' @export
optimise_return_temp <- function(doublet, surface, load, t_return_range,
                                 network_fn, well_cost) {
  sc <- scan_return_temp(doublet, surface, load, t_return_range, network_fn)
  sc$capex_proxy <- well_cost + sc$network_cost
  sc$cost_per_geo_MWh <- sc$capex_proxy / pmax(sc$geo_MWh, 1e-9)
  list(scan = sc, best = sc[which.min(sc$cost_per_geo_MWh), , drop = FALSE])
}
