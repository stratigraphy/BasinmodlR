#' Synthetic demo data
#'
#' A made-up basin: aquifer dipping to the east, with spatially correlated
#' permeability and thickness.  For trying out the tool only; it represents no
#' real geology.
#'
#' @param n grid cells per side.
#' @param seed random seed.
#' @return a \code{gx_prospects} table (projected metres, 40 x 40 km).
#' @export
demo_prospects <- function(n = 8, seed = 11) {
  set.seed(seed)
  g <- expand.grid(x = seq(0, 40000, length.out = n), y = seq(0, 40000, length.out = n))
  smooth <- function() {
    z <- stats::rnorm(nrow(g))
    w <- min(5, nrow(g))
    as.numeric(stats::filter(z, rep(1/w, w), circular = TRUE))
  }
  g$top_depth <- round(1800 + 0.045 * g$x + 150 * smooth() * 3)
  g$thickness <- round(pmax(25, 90 + 400 * smooth()))
  g$permeability_md <- round(exp(log(150) + 1.2 * smooth() * 3))
  g$permeability_md <- pmax(10, g$permeability_md)
  g$ntg <- round(pmin(1, pmax(0.4, 0.8 + 1.0 * smooth())), 2)
  g$salinity_ppm <- round(80000 + 0.9 * (g$top_depth - 1800) * 50)
  g$surface_temp <- 9
  g$gradient_c_km <- round(31 + 0.00012 * g$x + 3 * smooth() * 3, 1)
  prospect_table(g)
}

#' Demo clients
#' @param type \code{"heat"}, \code{"investor"} or \code{"report"}.
#' @return a client profile with illustrative numbers for the demo basin.
#' @export
demo_client <- function(type = c("heat", "investor", "report")) {
  type <- match.arg(type)
  switch(type,
    heat = client_heat_demand("Greenhouse cluster", x = 12000, y = 20000,
             peak_mw = 12, annual_gwh = 50, supply_temp = 65, return_temp = 35,
             hx_approach = 3, max_doublets = 3, target_coverage = 0.8,
             pipeline_cost_per_km = 1.0, pipeline_loss_k_per_km = 0.2,
             pipeline_loss_frac_per_km = 0.005, heat_price = 14, alt_heat_cost = 30),
    investor = client_investor("Acreage investor", hurdle_rate = 0.08,
             min_p_success = 0.5, min_power_p90_mw = 1, max_utc_p50 = 35,
             heat_price = 14, injection_temp = 35, full_load_hours = 6000),
    report = client_report("Municipal steering group", "Geothermal screening, demo basin",
             "Analyst", heat_price = 14, injection_temp = 35, full_load_hours = 6000))
}
