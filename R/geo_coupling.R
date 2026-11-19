# coupling.R -- resource <-> heat demand

# Energy (MWh/yr) a supply of capacity `cap_mw` covers on the client's
# load-duration curve.
ldc_energy_covered <- function(cap_mw, client, n = 2000) {
  t <- (seq_len(n) - 0.5) / n
  if (!is.null(client$ldc)) {
    L <- stats::approx(seq(0, 1, length.out = length(client$ldc)),
                       sort(client$ldc, decreasing = TRUE), xout = t)$y
  } else {
    p <- client$load_factor / (1 - client$load_factor)
    L <- client$peak_mw * (1 - t^p)
  }
  sum(pmin(L, cap_mw)) / n * 8760
}

ldc_total_mwh <- function(client) ldc_energy_covered(Inf, client)

#' Couple one doublet's output to a heat-demand client
#'
#' @param thermal_power_mw gross thermal power of ONE doublet at the heat exchanger.
#' @param production_temp wellhead production temperature (degC).
#' @param distance_km distance to the client.
#' @param client a \code{gx_client_heat}.
#' @return a list with temperature adequacy, number of doublets, delivered
#'   power, coverage of annual demand, full-load hours per doublet and the
#'   effective (loss-corrected) heat price.
#' @export
couple_heat_demand <- function(thermal_power_mw, production_temp, distance_km, client) {
  stopifnot(inherits(client, "gx_client_heat"))
  t_avail <- production_temp - client$hx_approach -
    client$pipeline_loss_k_per_km * distance_km
  temp_margin <- t_avail - client$supply_temp
  loss <- min(0.95, client$pipeline_loss_frac_per_km * distance_km)
  out <- list(temp_available = t_avail, temp_margin = temp_margin,
              supply_ok = temp_margin >= 0, pipeline_loss_frac = loss,
              n_doublets = NA_integer_, delivered_mw = NA_real_,
              coverage = 0, geo_gwh = 0, hours = NA_real_,
              effective_heat_price = client$heat_price * (1 - loss),
              annual_demand_gwh = ldc_total_mwh(client) / 1000)
  if (!out$supply_ok || thermal_power_mw <= 0) {
    return(out)
  }
  p1 <- thermal_power_mw * (1 - loss)
  tot <- ldc_total_mwh(client)
  n_max <- seq_len(client$max_doublets)
  cov_n <- numeric(length(n_max))
  for (i in seq_along(n_max)) {
    cov_n[i] <- ldc_energy_covered(n_max[i] * p1, client) / tot
  }
  n <- which(cov_n >= client$target_coverage)[1]
  if (is.na(n)) {
    n <- client$max_doublets
  }
  e_mwh <- cov_n[n] * tot
  hours <- min(client$max_full_load_hours, e_mwh / (n * p1))
  out$n_doublets <- n
  out$delivered_mw <- n * p1
  out$coverage <- cov_n[n]
  out$geo_gwh <- n * p1 * hours / 1000
  out$hours <- hours
  out
}

#' Thermal breakthrough time and required well spacing (Gringarten)
#'
#' Travel time of the thermal front along the shortest streamline of an ideal
#' doublet in a homogeneous aquifer (Gringarten & Sauty, 1975):
#' \eqn{t = \pi D^2 H (\rho c)_{aq} / (3 Q (\rho c)_w)}.
#' Conduction and heterogeneity are ignored, so treat it as a screening check.
#'
#' @param spacing_m well spacing D (m).
#' @param net_thickness_m net aquifer thickness H (m).
#' @param q_m3_s volumetric flow rate at reservoir conditions (m3/s).
#' @param aquifer_rhoc,water_rhoc volumetric heat capacities (J/m3/K).
#' @param lifetime_years,safety used by \code{required_spacing}.
#' @return breakthrough time in years, or the required spacing in metres.
#' @export
breakthrough_years <- function(spacing_m, net_thickness_m, q_m3_s,
                               aquifer_rhoc = 2.6e6, water_rhoc = 4.0e6) {
  pi * spacing_m^2 * net_thickness_m * aquifer_rhoc /
    (3 * q_m3_s * water_rhoc) / (365.25 * 86400)
}

#' @rdname breakthrough_years
#' @export
required_spacing <- function(lifetime_years, net_thickness_m, q_m3_s,
                             aquifer_rhoc = 2.6e6, water_rhoc = 4.0e6, safety = 1) {
  safety * sqrt(3 * q_m3_s * water_rhoc * lifetime_years * 365.25 * 86400 /
                  (pi * net_thickness_m * aquifer_rhoc))
}
