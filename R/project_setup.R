# Project set-up: country cost basis, subsidies, investor type and well design in one object

.setup_registry <- new.env(parent = emptyenv())

#' Production subsidy paid per unit of heat
#'
#' A generic feed-in premium: a fixed amount per MWh of heat sold for a number of years, optionally capped
#' at a number of full-load hours per MW. It uses the same cash-flow machinery as the Dutch SDE++
#' (\code{\link{sde_scheme}}), with the correction amount and the floor set to zero, so it can stand in
#' for any national production premium.
#' @param eur_mwh premium per MWh of heat sold (in the currency of the cost basis).
#' @param years number of years the premium is paid.
#' @param max_flh maximum full-load hours per MW that earn the premium (8760 = no cap).
#' @param name label used in reports.
#' @return a subsidy object (class \code{gx_sde}).
#' @examples
#' subsidy_production(eur_mwh = 20, years = 10)
#' @export
subsidy_production <- function(eur_mwh, years = 15, max_flh = 8760, name = "production premium") {
  stopifnot(is.numeric(eur_mwh), length(eur_mwh) == 1, eur_mwh >= 0, years >= 1)
  s <- sde_scheme(basis_eur_kwh = eur_mwh / 1000, correction_eur_kwh = 0, floor_eur_kwh = 0, years = years,
                  max_flh = max_flh, category = name)
  s$scheme <- name
  s
}

#' Investment subsidy
#'
#' A grant on the investment (capital subsidy), as a share of the capital cost with an optional cap. The
#' grant lowers the capital cost before financing; depreciation and debt follow the reduced amount.
#' @param share share of the capital cost that is paid (0-1).
#' @param cap maximum grant (currency of the cost basis; \code{Inf} = no cap).
#' @param name label used in reports.
#' @return an object of class \code{bm_investment_subsidy}.
#' @examples
#' subsidy_investment(share = 0.3, cap = 5e6)
#' @export
subsidy_investment <- function(share, cap = Inf, name = "investment grant") {
  stopifnot(is.numeric(share), share >= 0, share <= 1, cap >= 0)
  structure(list(share = share, cap = cap, name = name), class = "bm_investment_subsidy")
}

#' Built-in project set-ups
#'
#' Lists the country presets that ship with the package and the set-ups registered in this session with
#' \code{\link{register_project_setup}}.
#' @return a data frame with the name, the origin (built-in or registered) and a description.
#' @examples
#' project_setups()
#' @export
project_setups <- function() {
  b <- data.frame(name = c("NL", "custom"), origin = "built-in",
                  description = c(paste("Netherlands: PBL SDE++ 2026 reference costs (deep geothermal < 12 MWth),",
                                        "SDE++ 2026 subsidy, project-finance investor, ThermoGIS doublet design"),
                                  "no preset: give the cost basis, subsidy, investor and design yourself"),
                  stringsAsFactors = FALSE)
  r <- ls(.setup_registry)
  if (length(r)) {
    d <- character(length(r))
    for (i in seq_along(r)) {
      d[i] <- get(r[i], envir = .setup_registry)$description
    }
    b <- rbind(b, data.frame(name = r, origin = "registered", description = d, stringsAsFactors = FALSE))
  }
  b
}

#' Register a project set-up under a name
#'
#' Stores a set-up made with \code{\link{project_setup}} (for example a company's own cost basis and financing
#' terms, or another country) for the rest of the R session, so that it can be called by name:
#' \code{project_setup("DE_company")}. Save it with \code{saveRDS()} to reuse it in a later session.
#' @param name name of the set-up.
#' @param setup a \code{bm_setup}.
#' @return the set-up, invisibly.
#' @examples
#' my <- project_setup("custom", economics = project_economics(elec_price = 120),
#'                     investor = "utility", subsidy = NULL, description = "example utility")
#' register_project_setup("example_utility", my)
#' project_setups()
#' @export
register_project_setup <- function(name, setup) {
  stopifnot(is.character(name), length(name) == 1, nzchar(name), inherits(setup, "bm_setup"))
  if (name %in% c("NL", "custom")) {
    stop("'", name, "' is a built-in set-up; choose another name.")
  }
  setup$name <- name
  assign(name, setup, envir = .setup_registry)
  invisible(setup)
}

#' Set up a geothermal project for a country and a company
#'
#' Collects everything that differs between countries and companies in one object, so the same project
#' chain (\code{\link{geothermal_project}}) can be run anywhere:
#' \describe{
#'   \item{cost basis}{well, plant, pipeline, network and operating costs and the electricity price
#'     (\code{\link{project_economics}}), plus the street-network cost curve for routed networks.}
#'   \item{subsidies}{none, the Dutch SDE++ (\code{\link{sde_scheme}}), a generic production premium
#'     (\code{\link{subsidy_production}}), an investment grant (\code{\link{subsidy_investment}}) or both.}
#'   \item{investor}{the company structure and financing terms (\code{\link{investor_profile}}): project
#'     finance, grower, utility, public heat company, pre-tax, or custom; tax rate, debt terms and the
#'     decision rule.}
#'   \item{well design}{the doublet design (\code{\link{well_design}}) and the pump-pressure rule.}
#' }
#' Start from a built-in preset (\code{"NL"}), from a set-up registered with \code{\link{register_project_setup}},
#' or from \code{"custom"}, and override any part.
#'
#' The \code{"NL"} preset takes the reference installation of PBL's SDE++ 2026 advice for deep geothermal
#' below 12 MWth (2463 EUR/kW, fixed O&M 117 EUR/kW/yr), the SDE++ 2026 base amounts with the provisional
#' correction amount, PBL's project-finance terms and the ThermoGIS doublet design (skin -1 at both wells, pump
#' pressure 30 percent of hydrostatic). For any other country use \code{"custom"} and give your own
#' cost basis: there are no defaults for other countries, because costs, tax and subsidies differ too much to
#' guess.
#' @param country a built-in preset (\code{"NL"} or \code{"custom"}) or the name of a registered set-up.
#' @param economics cost basis, a \code{\link{project_economics}} list; \code{NULL} keeps the preset's.
#' @param investor an \code{\link{investor_profile}} or the name of one (\code{"project_finance"}, \code{"grower"},
#'   \code{"utility"}, \code{"public_heat"}, \code{"pretax"}, \code{"custom"}); \code{NULL} keeps the preset's.
#' @param investor_args named list of changes to the investor profile, e.g. \code{list(tax_rate = 0.30)}.
#' @param subsidy one subsidy, a list of subsidies, or \code{NULL} for none; \code{"keep"} keeps the preset's.
#' @param design a \code{\link{well_design}}; \code{NULL} keeps the preset's.
#' @param pump_pressure \code{"thermogis"} (30 percent of the hydrostatic pressure at mid-aquifer, see
#'   \code{\link{pump_pressure_bar}}), \code{"design"} (\code{design$pump_pressure_bar}) or a number (bar).
#' @param network_cost list with \code{cost_a}, \code{cost_b} (trench cost per metre = a + b x DN in mm) and
#'   \code{service_cost_per_m}, used when a street network is routed with \code{\link{design_network}}.
#' @param currency currency label of all money amounts.
#' @param description one line describing the set-up and its sources.
#' @return an object of class \code{bm_setup}.
#' @examples
#' nl <- project_setup("NL")
#' nl
#' # the same country, but a greenhouse grower with its own tax position and no subsidy
#' grower <- project_setup("NL", investor = "grower", subsidy = NULL)
#' # a country without a preset: everything is given
#' de <- project_setup("custom",
#'   economics = project_economics(well_cost_coef = c(0.25, 800, 3e5), elec_price = 150,
#'                                 fixed_om_per_kw = 90),
#'   investor = "utility", investor_args = list(tax_rate = 0.30),
#'   subsidy = list(subsidy_investment(0.4, cap = 1e7)),
#'   description = "illustrative German utility")
#' @export
project_setup <- function(country = "NL", economics = NULL, investor = NULL, investor_args = list(), subsidy = "keep",
                          design = NULL, pump_pressure = NULL, network_cost = NULL, currency = NULL,
                          description = NULL) {
  base <- .setup_base(country)
  if (!is.null(economics)) {
    stopifnot(is.list(economics))
    base$economics <- economics
    base$economics_source <- "given"
  }
  if (!is.null(investor)) {
    base$investor <- if (inherits(investor, "gx_investor")) { investor } else { investor_profile(investor) }
  }
  if (length(investor_args)) {
    args <- c(list(base$investor$type), utils::modifyList(.investor_fields(base$investor), investor_args))
    old <- base$investor
    derived <- isTRUE(abs(old$wacc - (old$debt_share * old$debt_rate * (1 - old$tax_rate) +
                                          (1 - old$debt_share) * old$cost_of_equity)) < 1e-12)
    if (derived && is.null(investor_args$wacc)) {
      args$wacc <- NA_real_
    }
    base$investor <- do.call(investor_profile, args)
  }
  if (!identical(subsidy, "keep")) {
    base$subsidy <- .as_subsidy_list(subsidy)
  }
  if (!is.null(design)) {
    stopifnot(inherits(design, "gx_design"))
    base$design <- design
  }
  if (!is.null(pump_pressure)) {
    base$pump_pressure <- pump_pressure
  }
  if (!is.null(network_cost)) {
    base$network_cost <- utils::modifyList(base$network_cost, network_cost)
  }
  if (!is.null(currency)) {
    base$currency <- currency
  }
  if (!is.null(description)) {
    base$description <- description
  }
  if (identical(base$economics_source, "template")) {
    warning("No cost basis given for a custom set-up: the Dutch PBL 2026 values of project_economics() are used ",
            "as a placeholder. Give `economics` with local costs.", call. = FALSE)
  }
  base
}

.setup_base <- function(country) {
  if (exists(country, envir = .setup_registry, inherits = FALSE)) {
    return(get(country, envir = .setup_registry))
  }
  if (identical(country, "NL")) {
    return(structure(list(
      name = "NL", currency = "EUR",
      economics = project_economics(), economics_source = "PBL SDE++ 2026 reference, deep geothermal < 12 MWth",
      investor = investor_profile("project_finance"),
      subsidy = list(sde_scheme()),
      design = well_design(skin_prod = -1, skin_inj = -1), pump_pressure = "thermogis",
      network_cost = list(cost_a = 900, cost_b = 3.2, service_cost_per_m = 450),
      description = paste("Netherlands: PBL SDE++ 2026 reference costs, SDE++ 2026 (provisional correction amount),",
                          "project finance (70 % debt), ThermoGIS doublet design")), class = "bm_setup"))
  }
  if (identical(country, "custom")) {
    return(structure(list(
      name = "custom", currency = "EUR",
      economics = project_economics(), economics_source = "template",
      investor = investor_profile("custom"),
      subsidy = list(),
      design = well_design(skin_prod = -1, skin_inj = -1), pump_pressure = "thermogis",
      network_cost = list(cost_a = 900, cost_b = 3.2, service_cost_per_m = 450),
      description = "custom set-up"), class = "bm_setup"))
  }
  stop("Unknown set-up '", country, "'. Available: ", paste(project_setups()$name, collapse = ", "), ".")
}

.investor_fields <- function(inv) {
  f <- unclass(inv)
  f$type <- NULL
  f
}

.as_subsidy_list <- function(subsidy) {
  if (is.null(subsidy)) {
    return(list())
  }
  if (inherits(subsidy, "gx_sde") || inherits(subsidy, "bm_investment_subsidy")) {
    return(list(subsidy))
  }
  if (identical(subsidy, "SDE++")) {
    return(list(sde_scheme()))
  }
  stopifnot(is.list(subsidy))
  for (i in seq_along(subsidy)) {
    if (!(inherits(subsidy[[i]], "gx_sde") || inherits(subsidy[[i]], "bm_investment_subsidy"))) {
      stop("Subsidies must be made with sde_scheme(), subsidy_production() or subsidy_investment().")
    }
  }
  n_prod <- 0
  for (i in seq_along(subsidy)) {
    n_prod <- n_prod + inherits(subsidy[[i]], "gx_sde")
  }
  if (n_prod > 1) {
    stop("Give at most one production subsidy (SDE++ or a production premium).")
  }
  subsidy
}

# The production subsidy of a set-up (or NULL) and the investment grant (or NULL)
.setup_sde <- function(setup) {
  for (s in setup$subsidy) {
    if (inherits(s, "gx_sde")) {
      return(s)
    }
  }
  NULL
}
.setup_grant <- function(setup) {
  for (s in setup$subsidy) {
    if (inherits(s, "bm_investment_subsidy")) {
      return(s)
    }
  }
  NULL
}

#' @export
print.bm_setup <- function(x, ...) {
  e <- x$economics
  inv <- x$investor
  cat(sprintf("Project set-up '%s' (%s)\n  %s\n", x$name, x$currency, x$description))
  cat(sprintf("  cost basis   : %s; fixed O&M %g/kW/yr, electricity %g/MWh, plant %g/MW, pipeline %g/m\n",
              x$economics_source, e$fixed_om_per_kw, e$elec_price, e$plant_per_mw, e$pipe_eur_m))
  cat(sprintf("  investor     : %s (decides on %s NPV), debt %.0f %% at %.2f %% over %g yr, tax %.1f %%\n",
              inv$type, inv$decision, 100 * inv$debt_share, 100 * inv$debt_rate, inv$loan_years, 100 * inv$tax_rate))
  if (length(x$subsidy)) {
    for (s in x$subsidy) {
      if (inherits(s, "gx_sde")) {
        nm <- if (!is.null(s$scheme)) { s$scheme } else { "SDE++" }
        cat(sprintf("  subsidy      : %s, %g years\n", nm, s$years))
      } else {
        cat(sprintf("  subsidy      : %s, %.0f %% of the investment (cap %s)\n", s$name, 100 * s$share, format(s$cap)))
      }
    }
  } else {
    cat("  subsidy      : none\n")
  }
  pp <- if (is.numeric(x$pump_pressure)) { sprintf("%g bar", x$pump_pressure) } else { x$pump_pressure }
  cat(sprintf("  well design  : skin %g / %g, well distance %g m, pump pressure rule: %s\n",
              x$design$skin_prod, x$design$skin_inj, x$design$well_distance_m, pp))
  invisible(x)
}
