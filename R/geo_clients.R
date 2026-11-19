# clients.R -- client profiles
#
# A "client" fixes the questions the screening must answer.  Three
# profiles are provided; all share a common core (name, project
# lifetime, heat price) and add their own coupling terms.

#' Heat-demand client (district heat, greenhouse, industry)
#'
#' The client has a heat load at a location and a required supply
#' temperature.  The client's network return temperature fixes the doublet's
#' injection temperature, and the load-duration curve fixes how many hours the
#' geothermal heat is actually used.
#'
#' The load-duration curve is the one-parameter family
#' \eqn{L(t) = P_{peak}(1 - t^p)}, \eqn{t \in [0,1]} (fraction of the year, load
#' sorted high to low), with \eqn{p = LF/(1-LF)} so that the mean load equals the
#' annual load factor \code{LF}.  Supply a measured curve through
#' \code{ldc} (a numeric vector of loads sorted high to low, in MW, equally
#' spaced in time) to replace it.
#'
#' @param name client name.
#' @param x,y client location in the same coordinates as the prospects.
#' @param coords \code{"projected"} (metres) or \code{"lonlat"} (degrees).
#' @param peak_mw peak heat demand (MW).
#' @param annual_gwh annual heat demand (GWh/yr); with \code{peak_mw} sets the load factor.
#' @param supply_temp required network supply temperature (degC).
#' @param return_temp network return temperature (degC).
#' @param hx_approach heat-exchanger approach temperature (K): the geothermal
#'   brine must be this much hotter than the water it heats, and leaves this
#'   much hotter than the network return.
#' @param max_doublets maximum number of doublets the client will consider.
#' @param target_coverage target fraction (0-1) of annual heat from geothermal;
#'   the smallest number of doublets that reaches it (up to \code{max_doublets}) is used.
#' @param pipeline_cost_per_km connection pipeline capital cost (million per km).
#' @param pipeline_loss_k_per_km temperature loss in the transport pipe (K per km).
#' @param pipeline_loss_frac_per_km heat-loss fraction per km of pipe.
#' @param heat_price what the client pays for delivered geothermal heat (per GJ).
#' @param alt_heat_cost the client's cost of the displaced alternative heat (per GJ).
#' @param ldc optional measured load-duration curve (MW, sorted high to low).
#' @param max_full_load_hours cap on annual geothermal hours (maintenance).
#' @return an object of class \code{gx_client_heat}.
#' @export
client_heat_demand <- function(name, x, y, coords = c("projected", "lonlat"),
                               peak_mw, annual_gwh, supply_temp, return_temp,
                               hx_approach, max_doublets, target_coverage,
                               pipeline_cost_per_km, pipeline_loss_k_per_km,
                               pipeline_loss_frac_per_km,
                               heat_price, alt_heat_cost,
                               ldc = NULL, max_full_load_hours = 8000) {
  coords <- match.arg(coords)
  stopifnot(peak_mw > 0, annual_gwh > 0, supply_temp > return_temp,
            hx_approach >= 0, max_doublets >= 1,
            target_coverage > 0, target_coverage <= 1)
  lf <- annual_gwh * 1000 / (peak_mw * 8760)
  if (lf <= 0 || lf >= 1) {
    stop("Implied load factor ", round(lf, 3), " is outside (0,1); check peak_mw and annual_gwh.")
  }
  structure(list(type = "heat", name = name, x = x, y = y, coords = coords,
                 peak_mw = peak_mw, annual_gwh = annual_gwh, load_factor = lf,
                 supply_temp = supply_temp, return_temp = return_temp,
                 hx_approach = hx_approach, max_doublets = max_doublets,
                 target_coverage = target_coverage,
                 pipeline_cost_per_km = pipeline_cost_per_km,
                 pipeline_loss_k_per_km = pipeline_loss_k_per_km,
                 pipeline_loss_frac_per_km = pipeline_loss_frac_per_km,
                 heat_price = heat_price, alt_heat_cost = alt_heat_cost,
                 ldc = ldc, max_full_load_hours = max_full_load_hours),
            class = c("gx_client_heat", "gx_client"))
}

#' Licence / investment client
#'
#' A client that wants to know where, within an acreage, a doublet is most
#' likely to create value.  Scoring is probabilistic: it needs Monte Carlo runs.
#'
#' @param name client name.
#' @param hurdle_rate required discount rate (overrides the economics default).
#' @param min_p_success minimum acceptable probability that NPV > 0.
#' @param min_power_p90_mw minimum acceptable P90 (low case) thermal power (MW).
#' @param max_utc_p50 maximum acceptable P50 unit technical cost (per GJ).
#' @param heat_price assumed heat sales price (per GJ).
#' @param injection_temp assumed network return / injection temperature (degC).
#' @param full_load_hours assumed annual running hours.
#' @param risk_aversion weight (>= 0) on downside: score = E[NPV] - risk_aversion * (E[NPV] - P90 NPV).
#' @return an object of class \code{gx_client_investor}.
#' @export
client_investor <- function(name, hurdle_rate, min_p_success, min_power_p90_mw,
                            max_utc_p50, heat_price, injection_temp,
                            full_load_hours, risk_aversion = 0.5) {
  stopifnot(min_p_success >= 0, min_p_success <= 1, risk_aversion >= 0,
            full_load_hours > 0, full_load_hours <= 8784)
  structure(list(type = "investor", name = name, hurdle_rate = hurdle_rate,
                 min_p_success = min_p_success, min_power_p90_mw = min_power_p90_mw,
                 max_utc_p50 = max_utc_p50, heat_price = heat_price,
                 injection_temp = injection_temp,
                 full_load_hours = full_load_hours, risk_aversion = risk_aversion),
            class = c("gx_client_investor", "gx_client"))
}

#' Consultancy / report client
#'
#' A neutral client for deliverable reports: no spatial demand, no investment
#' hurdles, just a stated heat price and injection temperature and a ranking
#' on P50 unit technical cost.  Use when the audience wants the resource
#' characterised before a customer or investor is chosen.
#'
#' @param name client / audience name.
#' @param project project title for the report.
#' @param author report author.
#' @param heat_price reference heat price (per GJ).
#' @param injection_temp reference injection temperature (degC).
#' @param full_load_hours reference running hours.
#' @param currency label used in reports.
#' @return an object of class \code{gx_client_report}.
#' @export
client_report <- function(name, project, author, heat_price, injection_temp,
                          full_load_hours, currency = "EUR") {
  structure(list(type = "report", name = name, project = project, author = author,
                 heat_price = heat_price, injection_temp = injection_temp,
                 full_load_hours = full_load_hours, currency = currency),
            class = c("gx_client_report", "gx_client"))
}

#' @export
print.gx_client <- function(x, ...) {
  cat(sprintf("<%s> %s\n", class(x)[1], x$name))
  keep <- setdiff(names(x), c("type", "name", "ldc"))
  for (k in keep) {
    cat(sprintf("  %-26s %s\n", k, format(x[[k]])))
  }
  invisible(x)
}

# injection temperature the client imposes on the doublet
#' @param client a client object (\code{gx_client}); \code{client_injection_temp()} gives the injection
#'   temperature it imposes on the doublet (degC).
#' @export
#' @rdname client_report
client_injection_temp <- function(client) {
  switch(client$type,
         heat = client$return_temp + client$hx_approach,
         network = client$surface$t_return + client$surface$hx_approach,
         investor = client$injection_temp,
         report = client$injection_temp)
}
