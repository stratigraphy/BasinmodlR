# 04-doublet.R -- the doublet system: assembly, pressure balance,
# rate solution and power output
#
# Ports tno.geoenergy.doubletcalc.TnoDoublet and TnoGeoThermalProject
# (deterministic part), and equations 1-6 and A1-A4 of
# Van Wees et al. (2012).
#
# The doublet is treated as a closed, steady-state loop at constant
# salinity.  Around the loop the sum of all pressure differences must
# vanish (Eq. A1/A4); the mass rate is the unknown that satisfies this at
# the given pump pressure.

#' Describe the aquifer
#'
#' All properties are mandatory: no basin-specific defaults are assumed, so the
#' same function serves a Rotliegend sandstone in the Netherlands, a Buntsandstein
#' reservoir in the Upper Rhine Graben, or a Malm carbonate in the Molasse Basin.
#' (For strongly karstified carbonates, note the caveat in the source paper: the
#' method targets clastic reservoirs with a meaningful porosity-permeability
#' relationship.)
#'
#' @param top_depth_prod aquifer top depth at the producer (m TVD below surface).
#' @param top_depth_inj aquifer top depth at the injector (m TVD below surface).
#' @param thickness aquifer thickness penetrated by the wells (m).
#' @param permeability horizontal permeability (m2); see \code{\link{mdarcy_to_m2}}.
#' @param ntg net-to-gross ratio (-), in (0, 1].
#' @param salinity formation-water salinity as a MASS FRACTION (kg/kg); see
#'   \code{\link{ppm_to_massfraction}}.
#' @param well_distance lateral distance between producer and injector at
#'   aquifer level (m). Must be large enough to avoid thermal breakthrough
#'   within the project lifetime (Gringarten, 1978); typically > 1000 m.
#' @param p_top_prod optional measured initial pressure at the producer
#'   (Pa). If \code{NULL} (default) it is computed from a hydrostatic column.
#' @param p_top_inj as above, for the injector.
#' @return an object of class \code{gd_aquifer}.
#' @export
aquifer_spec <- function(top_depth_prod, top_depth_inj, thickness,
                         permeability, ntg, salinity, well_distance,
                         p_top_prod = NULL, p_top_inj = NULL) {
  stopifnot(thickness > 0, permeability > 0, ntg > 0, ntg <= 1,
            salinity >= 0, salinity < 0.4, well_distance > 0)
  structure(list(top_depth_prod = top_depth_prod,
                 top_depth_inj  = top_depth_inj,
                 thickness = thickness, permeability = permeability,
                 ntg = ntg, salinity = salinity,
                 well_distance = well_distance,
                 p_top_prod = p_top_prod, p_top_inj = p_top_inj),
            class = "gd_aquifer")
}

#' Assemble a doublet
#'
#' @param aquifer a \code{gd_aquifer} from \code{\link{aquifer_spec}}.
#' @param producer,injector \code{gd_well} objects from \code{\link{well_spec}}.
#'   The producer is expected to carry the pump.
#' @param geotherm a \code{gd_geotherm} from \code{\link{geotherm}}.
#' @param injection_temp temperature of the brine leaving the heat exchanger
#'   and entering the injector (degC). This is the return temperature of the
#'   heat network and is the single most influential operating choice.
#' @param pump_pressure pump pressure difference applied to the loop (Pa); see
#'   \code{\link{bar_to_pa}}. If an injection pump is used as well, supply the
#'   sum of both, as in DoubletCalc.
#' @param temp_method \code{"implicit"} (default) solves the wellbore energy
#'   balance including heat exchange with the rock; \code{"explicit"} assumes an
#'   adiabatic well.
#' @param k_rock,alpha_rock thermal conductivity (W/(m K)) and diffusivity
#'   (m2/s) of the rock around the wells.
#' @param heat_time heat-exchange duration used in the line-source solution (s).
#' @param salinity_profile how the static salinity ramp used for the initial
#'   hydrostatic column is defined: \code{"doubletcalc"} scales linearly to the
#'   aquifer TOP depth (as the Java code does), \code{"paper"} scales to the
#'   aquifer MID depth (Eq. A19). The choice shifts static pressures by well
#'   under a bar in typical cases.
#' @return an object of class \code{gd_doublet}.
#' @export
doublet_spec <- function(aquifer, producer, injector, geotherm,
                         injection_temp, pump_pressure,
                         temp_method = c("implicit", "explicit"),
                         k_rock = 3, alpha_rock = 1.2e-6,
                         heat_time = GD_SECONDS_PER_YEAR,
                         salinity_profile = c("doubletcalc", "paper")) {
  stopifnot(inherits(aquifer, "gd_aquifer"),
            inherits(producer, "gd_well"), inherits(injector, "gd_well"),
            inherits(geotherm, "gd_geotherm"))
  structure(list(aquifer = aquifer, producer = producer, injector = injector,
                 geotherm = geotherm,
                 injection_temp = injection_temp,
                 pump_pressure = pump_pressure,
                 temp_method = match.arg(temp_method),
                 k_rock = k_rock, alpha_rock = alpha_rock,
                 heat_time = heat_time,
                 salinity_profile = match.arg(salinity_profile)),
            class = "gd_doublet")
}

#' Initialise a doublet: reservoir temperatures and static pressures
#'
#' Port of \code{TnoDoublet.Build()}.  Computes the aquifer temperature at the
#' producer and, unless measured pressures were supplied, the initial
#' hydrostatic pressure at each well by integrating a static, zero-flow column
#' with a depth-dependent temperature and salinity profile.
#'
#' @param d a \code{gd_doublet}.
#' @return the doublet with an added \code{state} element.
#' @export
doublet_build <- function(d) {
  stopifnot(inherits(d, "gd_doublet"))
  aq <- d$aquifer
  gt <- d$geotherm

  temp_top_prod <- temperature_at(gt, aq$top_depth_prod)
  temp_mid_prod <- temperature_at(gt, aq$top_depth_prod + 0.5 * aq$thickness)

  ref_depth <- switch(d$salinity_profile,
                      doubletcalc = aq$top_depth_prod,
                      paper       = aq$top_depth_prod + 0.5 * aq$thickness)

  static_pressure <- function(well, measured) {
    if (!is.null(measured)) {
      return(measured)
    }
    depth <- -well$z_node                                   # positive downwards
    tr <- well_traverse(well, q_mass = 0,
                        p_start = bar_to_pa(1), t_start = 0,
                        pump_pressure = 0,
                        direction = "begin_to_end",
                        temp_method = "explicit",
                        salinity = aq$salinity * depth / ref_depth,
                        temp_env = temperature_at(gt, depth),
                        temperature = temperature_at(gt, depth))
    tr$pressure[well$n_nodes]
  }

  d$state <- list(
    temp_top_prod = temp_top_prod,
    temp_mid_prod = temp_mid_prod,
    kh_net = transmissivity(aq$permeability, aq$thickness, aq$ntg),
    p_static_prod = static_pressure(d$producer, aq$p_top_prod),
    p_static_inj  = static_pressure(d$injector, aq$p_top_inj)
  )
  d
}

#' Pressure balance around the doublet loop
#'
#' Port of \code{TnoDoublet.CalcPressureBalance()}; equations A1-A4.  Starting
#' from the undisturbed aquifer pressure at the producer, it walks the six
#' elements of the loop (aquifer inflow, producer tubing, heat exchanger,
#' injector tubing, aquifer outflow, static head at the injector) and returns
#' the residual, which is zero at the correct mass rate.
#'
#' @param d a built \code{gd_doublet} (output of \code{\link{doublet_build}}).
#' @param q_mass trial mass rate (kg/s), positive.
#' @param pump_pressure pump pressure difference (Pa).
#' @return a list with \code{residual} (Pa), the node pressures and temperatures
#'   along the loop, and the two well traverses.
#' @export
doublet_pressure_balance <- function(d, q_mass, pump_pressure = d$pump_pressure) {
  aq <- d$aquifer
  st <- d$state
  gt <- d$geotherm

  node_names <- c("1 aquifer at producer", "2 producer bottomhole",
                  "5/6 producer top / heat exchanger in",
                  "7/9 heat exchanger out / injector top",
                  "10/11 injector bottomhole", "11 aquifer at injector",
                  "residual")
  p_node <- t_node <- numeric(7)

  p <- st$p_static_prod
  tmp <- st$temp_mid_prod
  p_node[1] <- p
  t_node[1] <- tmp

  # Aquifer -> producer (drawdown)
  rho <- brine_density(p, st$temp_top_prod, aq$salinity)
  mu  <- brine_viscosity(p, st$temp_top_prod, aq$salinity)
  p <- p - dp_well_aquifer(q_mass / rho, st$kh_net, aq$well_distance,
                           d$producer$r_outer, mu, d$producer$skin)
  p_node[2] <- p
  t_node[2] <- tmp

  # Producer tubing (upward flow)
  depth_p <- -d$producer$z_node
  tr_prod <- well_traverse(d$producer, q_mass = -q_mass,
                           p_start = p, t_start = tmp,
                           pump_pressure = pump_pressure,
                           direction = "end_to_begin",
                           temp_method = d$temp_method,
                           salinity = aq$salinity,
                           temp_env = temperature_at(gt, depth_p),
                           temperature = temperature_at(gt, depth_p),
                           k_rock = d$k_rock, alpha_rock = d$alpha_rock,
                           heat_time = d$heat_time)
  p   <- p   - tr_prod$dp_total
  tmp <- tmp - tr_prod$dt_total
  p_node[3] <- p
  t_node[3] <- tmp

  # Heat exchanger: no pressure loss, temperature set by the user
  tmp <- d$injection_temp
  p_node[4] <- p
  t_node[4] <- tmp

  # Injector tubing (downward flow)
  depth_i <- -d$injector$z_node
  tr_inj <- well_traverse(d$injector, q_mass = q_mass,
                          p_start = p, t_start = tmp,
                          pump_pressure = pump_pressure,
                          direction = "begin_to_end",
                          temp_method = d$temp_method,
                          salinity = aq$salinity,
                          temp_env = temperature_at(gt, depth_i),
                          temperature = temperature_at(gt, depth_i),
                          k_rock = d$k_rock, alpha_rock = d$alpha_rock,
                          heat_time = d$heat_time)
  p   <- p   + tr_inj$dp_total
  tmp <- tmp + tr_inj$dt_total
  p_node[5] <- p
  t_node[5] <- tmp

  # Injector -> aquifer (build-up)
  rho <- brine_density(p, tmp, aq$salinity)
  mu  <- brine_viscosity(p, tmp, aq$salinity)
  p <- p - dp_well_aquifer(q_mass / rho, st$kh_net, aq$well_distance,
                           d$injector$r_outer, mu, d$injector$skin)
  tmp <- st$temp_mid_prod
  p_node[6] <- p
  t_node[6] <- tmp

  # Subtract the undisturbed aquifer pressure at the injector
  p <- p - st$p_static_inj
  p_node[7] <- p
  t_node[7] <- tmp

  names(p_node) <- names(t_node) <- node_names
  list(residual = p, pressure = p_node, temperature = t_node,
       producer = tr_prod, injector = tr_inj)
}

#' Solve the doublet mass rate for a given pump pressure
#'
#' Port of \code{TnoDoublet.CalcMassRate()}.  The residual of
#' \code{\link{doublet_pressure_balance}} is driven to zero with the secant
#' method.  The first guess assumes that the aquifer plus skin losses account
#' for about 80 percent of the pump pressure, which is the rule of thumb used
#' by DoubletCalc and is usually within a few percent.
#'
#' @param d a built \code{gd_doublet}.
#' @param pump_pressure pump pressure difference (Pa).
#' @param tol residual tolerance (Pa).
#' @param max_iter maximum secant iterations.
#' @return a list with \code{q_mass} (kg/s), \code{converged}, \code{iterations}
#'   and the converged \code{balance}.
#' @export
doublet_solve_rate <- function(d, pump_pressure = d$pump_pressure,
                               tol = 10, max_iter = 100) {
  aq <- d$aquifer
  st <- d$state

  # first guess from the pressure drop at unit rate
  rho <- brine_density(st$p_static_prod, st$temp_top_prod, aq$salinity)
  mu  <- brine_viscosity(st$p_static_prod, st$temp_top_prod, aq$salinity)
  dp1 <- dp_well_aquifer(1 / rho, st$kh_net, aq$well_distance,
                         d$producer$r_outer, mu, d$producer$skin)
  rho <- brine_density(st$p_static_inj, d$injection_temp, aq$salinity)
  mu  <- brine_viscosity(st$p_static_inj, d$injection_temp, aq$salinity)
  dp1 <- dp1 + dp_well_aquifer(1 / rho, st$kh_net, aq$well_distance,
                               d$injector$r_outer, mu, d$injector$skin)

  q_k   <- 0.80 * pump_pressure / dp1
  q_km1 <- q_k * 0.99
  f_km1 <- doublet_pressure_balance(d, q_km1, pump_pressure)$residual

  converged <- FALSE
  k <- 0L
  while (!converged) {
    k <- k + 1L
    if (k > max_iter) {
      break
    }

    q_km2 <- q_km1
    f_km2 <- f_km1
    q_km1 <- q_k
    f_km1 <- doublet_pressure_balance(d, q_km1, pump_pressure)$residual

    dfdq <- (f_km2 - f_km1) / (q_km2 - q_km1)
    q_k  <- if (is.finite(dfdq) && dfdq != 0) { q_km1 - f_km1 / dfdq } else { q_km1 }
    if (q_k <= 0) {
      q_k <- 0.5 * q_km1
    }

    converged <- abs(f_km1) < tol
  }

  bal <- doublet_pressure_balance(d, q_k, pump_pressure)
  list(q_mass = q_k, converged = converged, iterations = k, balance = bal)
}

#' Geothermal power, pump power and coefficient of performance
#'
#' Equations 1 and 4-6 of Van Wees et al. (2012):
#' \deqn{P_{ww} = Q_m c_p \Delta T_{ww}}
#' \deqn{P_{pump,net} = Q_v \Delta p_{pump}, \quad
#'       P_{pump,gross} = P_{pump,net}/\eta, \quad
#'       COP = P_{ww}/P_{pump,gross}}
#'
#' @param d a built \code{gd_doublet}.
#' @param sol the output of \code{\link{doublet_solve_rate}}.
#' @return a list of performance indicators, all in SI unless noted.
#' @export
doublet_performance <- function(d, sol) {
  tr <- sol$balance$producer
  q_mass <- sol$q_mass

  p_head  <- tr$pressure[1]
  t_head  <- tr$temperature[1]                    # production temperature
  t_exit  <- d$injection_temp
  cp      <- brine_heat_capacity(p_head, t_head, d$aquifer$salinity)

  power_th <- q_mass * cp * (t_head - t_exit)     # W

  ps <- d$producer$pump_segment
  rho_pump <- 0.5 * (tr$density[ps] + tr$density[ps + 1])
  q_vol_pump <- abs(q_mass / rho_pump)            # m3/s at pump conditions

  pump_net   <- q_vol_pump * d$pump_pressure
  pump_gross <- pump_net / d$producer$pump_efficiency
  cop        <- power_th / pump_gross

  list(
    q_mass              = q_mass,                       # kg/s
    q_vol_pump          = q_vol_pump,                   # m3/s
    q_vol_pump_m3h      = q_vol_pump * 3600,            # m3/h
    production_temp     = t_head,                       # degC
    injection_temp      = t_exit,                       # degC
    delta_t             = t_head - t_exit,              # K
    aquifer_temp        = d$state$temp_mid_prod,        # degC
    heat_capacity       = cp,                           # J/(kg K)
    density_at_pump     = rho_pump,                     # kg/m3
    thermal_power       = power_th,                     # W
    thermal_power_mw    = power_th / 1e6,               # MW
    pump_power_net      = pump_net,                     # W
    pump_power_gross    = pump_gross,                   # W
    pump_power_gross_kw = pump_gross / 1e3,             # kW
    cop                 = cop,                          # -
    kh_net              = d$state$kh_net,               # m3
    transmissivity_dm   = m2_to_darcy(d$state$kh_net),  # D m
    p_aquifer_prod      = sol$balance$pressure[1],      # Pa
    p_aquifer_inj       = sol$balance$pressure[6],      # Pa
    drawdown_prod       = sol$balance$pressure[1] - sol$balance$pressure[2],
    buildup_inj         = sol$balance$pressure[5] - sol$balance$pressure[6],
    p_heat_exchanger    = sol$balance$pressure[3],      # Pa
    converged           = sol$converged && tr$converged &&
                          sol$balance$injector$converged
  )
}

#' Run a complete deterministic doublet simulation
#'
#' Convenience wrapper: build, solve for the mass rate, and evaluate performance.
#'
#' @param d a \code{gd_doublet} from \code{\link{doublet_spec}}.
#' @param pump_pressure optional override of the pump pressure (Pa).
#' @param ... passed to \code{\link{doublet_solve_rate}}.
#' @return an object of class \code{gd_result}: the performance list plus the
#'   solved doublet and the loop profiles.
#' @examples
#' \dontrun{
#'   res <- doublet_simulate(my_doublet)
#'   res$thermal_power_mw
#' }
#' @export
doublet_simulate <- function(d, pump_pressure = NULL, ...) {
  if (!is.null(pump_pressure)) {
    d$pump_pressure <- pump_pressure
  }
  d   <- doublet_build(d)
  sol <- doublet_solve_rate(d, d$pump_pressure, ...)
  out <- doublet_performance(d, sol)
  out$doublet <- d
  out$loop_pressure_bar <- pa_to_bar(sol$balance$pressure)
  out$loop_temperature  <- sol$balance$temperature
  structure(out, class = "gd_result")
}

#' @export
print.gd_result <- function(x, ...) {
  cat("<gd_result> geothermal doublet performance\n")
  cat(sprintf("  transmissivity kH(N/G) : %8.1f D m\n",  x$transmissivity_dm))
  cat(sprintf("  aquifer temperature    : %8.1f degC\n", x$aquifer_temp))
  cat(sprintf("  production temperature : %8.1f degC\n", x$production_temp))
  cat(sprintf("  injection temperature  : %8.1f degC\n", x$injection_temp))
  cat(sprintf("  mass rate              : %8.1f kg/s\n", x$q_mass))
  cat(sprintf("  volume rate at pump    : %8.1f m3/h\n", x$q_vol_pump_m3h))
  cat(sprintf("  thermal power          : %8.2f MW\n",   x$thermal_power_mw))
  cat(sprintf("  gross pump power       : %8.1f kW\n",   x$pump_power_gross_kw))
  cat(sprintf("  COP                    : %8.1f\n",      x$cop))
  if (!isTRUE(x$converged)) {
    cat("  ** WARNING: not fully converged **\n")
  }
  invisible(x)
}

#' Find the pump pressure that meets a target COP
#'
#' Deep doublets are normally operated at a target coefficient of performance
#' rather than at a fixed pump pressure, because parasitic power has to stay
#' economically bounded.  This routine brackets and bisects on pump pressure.
#'
#' Safety limits on applied pressure differ by jurisdiction and must be applied
#' by the user: set \code{p_max} to whatever the local regulator and the well
#' design allow (DoubletCalc's own 2/3-of-hydrostatic and 300 bar rules are
#' Dutch practice and are NOT imposed here).
#'
#' @param d a \code{gd_doublet}.
#' @param cop_target target COP (-).
#' @param p_min,p_max search bracket for pump pressure (Pa).
#' @param tol relative tolerance on COP.
#' @param max_iter maximum bisection steps.
#' @return the \code{gd_result} at the matching pump pressure.
#' @export
doublet_match_cop <- function(d, cop_target, p_min = bar_to_pa(1),
                              p_max = bar_to_pa(100), tol = 1e-3,
                              max_iter = 60) {
  f <- function(pp) doublet_simulate(d, pump_pressure = pp)$cop - cop_target
  lo <- p_min
  hi <- p_max
  f_lo <- f(lo)
  f_hi <- f(hi)
  if (f_lo * f_hi > 0) {
    stop("Target COP is not bracketed by [p_min, p_max]; COP at the bracket ",
       "ends is ", round(f_lo + cop_target, 2), " and ",
       round(f_hi + cop_target, 2), ".")
  }
  for (i in seq_len(max_iter)) {
    mid <- 0.5 * (lo + hi)
    f_mid <- f(mid)
    if (abs(f_mid) / cop_target < tol) {
      break
    }
    if (f_lo * f_mid <= 0) {
      hi <- mid
      f_hi <- f_mid
    }
    else                   {
      lo <- mid
      f_lo <- f_mid
    }
  }
  doublet_simulate(d, pump_pressure = 0.5 * (lo + hi))
}

#' Sweep pump pressure ("fingerprint" curve)
#'
#' Reproduces the pump-case sweep of DoubletCalc: power, flow rate and COP as a
#' function of applied pump pressure. Useful for picking an operating point.
#'
#' @param d a \code{gd_doublet}.
#' @param pressures vector of pump pressures to evaluate (Pa).
#' @return a data frame, one row per pressure.
#' @export
doublet_pump_sweep <- function(d, pressures) {
  rows <- vector("list", length(pressures))
  for (i in seq_along(pressures)) {
    pp <- pressures[[i]]
    r <- try(doublet_simulate(d, pump_pressure = pp), silent = TRUE)
    if (inherits(r, "try-error")) {
      rows[i] <- list(data.frame(pump_pressure_bar = pa_to_bar(pp), power_mw = NA_real_,
                                 flow_m3h = NA_real_, pump_kw = NA_real_, cop = NA_real_))
    } else {
      rows[i] <- list(data.frame(pump_pressure_bar = pa_to_bar(pp),
                                 power_mw = r$thermal_power_mw,
                                 flow_m3h = r$q_vol_pump_m3h,
                                 pump_kw  = r$pump_power_gross_kw,
                                 cop      = r$cop))
    }
  }
  do.call(rbind, rows)
}
