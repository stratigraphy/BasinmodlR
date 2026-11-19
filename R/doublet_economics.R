# 05-economics.R -- cash flow, NPV and unit technical cost (LCOE)
#
# Implements equations 7 and A20-A32 of Van Wees et al. (2012).
#
# COUNTRY-SPECIFIC CONTENT HAS BEEN REMOVED.  The published tool hard-codes
# the Dutch fiscal regime (25.5 percent corporate tax, the EIA energy
# investment deduction, SDE+ subsidy logic) and a well-cost polynomial
# fitted to Dutch drilling data.  Here every monetary and fiscal parameter
# is an explicit argument with no default, so the model can be run with
# German, Danish, French or any other cost and tax assumptions.

#' Well capital cost from a depth polynomial
#'
#' Equation A25 has the generic form
#' \deqn{E_{well} = f \cdot (c_2 z^2 + c_1 z + c_0)}
#' where z is the drilled depth in metres.  Coefficients are NOT supplied: a
#' polynomial fitted to one country's drilling market does not transfer, and
#' using Dutch coefficients for, say, the Bavarian Molasse would be wrong.
#' Fit your own on local well costs, or pass a fixed cost instead.
#'
#' For reference only, the coefficients used by DoubletCalc for Dutch wells are
#' \code{c(2.2e-7, 7.0e-4, 2.5e-2)} in million currency units with z in metres,
#' i.e. \code{(0.22 z^2 + 700 z + 25000) * 1e-6}.
#'
#' @param depth drilled depth along hole (m).
#' @param coef numeric length-3 vector \code{c(c2, c1, c0)}, giving cost in
#'   MILLION currency units when \code{depth} is in metres.
#' @param scaling dimensionless multiplier for market conditions, rig
#'   availability, onshore/offshore, contingency, etc.
#' @return cost of one well, in million currency units.
#' @examples
#' # with a user-fitted local cost curve:
#' well_cost_polynomial(2500, coef = c(2.2e-7, 7.0e-4, 2.5e-2), scaling = 1.5)
#' @export
well_cost_polynomial <- function(depth, coef, scaling = 1) {
  stopifnot(length(coef) == 3)
  scaling * (coef[1] * depth^2 + coef[2] * depth + coef[3])
}

#' Economic assumptions for a doublet project
#'
#' Every argument is mandatory unless it encodes a pure accounting convention.
#' Monetary units are "million currency units" (MEUR in the source paper) for
#' capital items and plain currency units elsewhere; keep one currency throughout.
#'
#' @param lifetime_years economic lifetime of the project (years).
#' @param drilling_years years between the evaluation date and the end of drilling.
#' @param lagging_years further years before first heat is delivered (Eq. A30).
#' @param load_factor fraction of the year at full load; \code{full_load_hours}
#'   may be given instead (Eq. A22).
#' @param full_load_hours annual running hours at full load; overrides
#'   \code{load_factor} when supplied.
#' @param heat_price selling price of heat (currency units per GJ).
#' @param electricity_price purchase price of electricity for the pumps
#'   (currency units per kWh).
#' @param capex_wells total well capital cost (million units) for the whole
#'   doublet, i.e. both wells; see \code{\link{well_cost_polynomial}}.
#' @param capex_heat_exchanger surface heat-exchanger capital cost (million units).
#' @param capex_pumps capital cost of all pumps (million units).
#' @param capex_other stimulation, site, permitting and other capital costs
#'   (million units).
#' @param opex_fixed_rate annual fixed OPEX as a FRACTION of active capital
#'   expenditure (e.g. 0.05 for 5 percent).
#' @param opex_variable_rate variable OPEX per unit of gross heat produced
#'   (currency units per GJ).
#' @param pump_refurbishment cost of one pump replacement (million units).
#' @param pump_replacement_years interval between pump replacements (years).
#' @param n_pumps number of pumps.
#' @param tax_rate corporate tax rate as a fraction.
#' @param discount_rate nominal discount rate as a fraction (Eq. 7).
#' @param depreciation_years straight-line capital allowance period (years).
#' @param loss_carry_forward_years number of years over which a tax loss may be
#'   carried forward (the paper's "uplift"). Use \code{0} for the paper's
#'   special case in which losses are offset immediately against group profits.
#' @param investment_deduction extra first-year deduction on capital expenditure
#'   as a fraction (the Dutch EIA is one example of such a scheme; set to 0
#'   where no equivalent exists).
#' @param subsidy one-off non-repayable grant received at first heat
#'   (million units).
#' @return an object of class \code{gd_economics}.
#' @export
economics_spec <- function(lifetime_years,
                           drilling_years, lagging_years,
                           load_factor = NULL, full_load_hours = NULL,
                           heat_price, electricity_price,
                           capex_wells, capex_heat_exchanger, capex_pumps,
                           capex_other,
                           opex_fixed_rate, opex_variable_rate,
                           pump_refurbishment, pump_replacement_years,
                           n_pumps = 1,
                           tax_rate, discount_rate,
                           depreciation_years,
                           loss_carry_forward_years = 0,
                           investment_deduction = 0,
                           subsidy = 0) {

  if (is.null(full_load_hours)) {
    if (is.null(load_factor)) {
      stop("Supply either `load_factor` or `full_load_hours`.")
    }
    full_load_hours <- load_factor * 8760
  }
  stopifnot(lifetime_years > 0, full_load_hours > 0, full_load_hours <= 8784,
            tax_rate >= 0, tax_rate < 1, discount_rate > -1,
            depreciation_years >= 1)

  structure(list(
    lifetime_years = lifetime_years,
    drilling_years = drilling_years, lagging_years = lagging_years,
    full_load_hours = full_load_hours,
    heat_price = heat_price, electricity_price = electricity_price,
    capex_wells = capex_wells, capex_heat_exchanger = capex_heat_exchanger,
    capex_pumps = capex_pumps, capex_other = capex_other,
    opex_fixed_rate = opex_fixed_rate, opex_variable_rate = opex_variable_rate,
    pump_refurbishment = pump_refurbishment,
    pump_replacement_years = pump_replacement_years,
    n_pumps = n_pumps,
    tax_rate = tax_rate, discount_rate = discount_rate,
    depreciation_years = depreciation_years,
    loss_carry_forward_years = loss_carry_forward_years,
    investment_deduction = investment_deduction,
    subsidy = subsidy
  ), class = "gd_economics")
}

#' Annual heat production of a doublet
#'
#' Equations A21-A22.  \code{power_mw} is the GROSS thermal power delivered at
#' the heat exchanger; parasitic pump power is charged separately as OPEX.
#'
#' @param power_mw gross thermal power (MW).
#' @param full_load_hours annual running hours at full load.
#' @return a named vector with heat produced in GJ, MWh and TJ per year.
#' @export
annual_heat <- function(power_mw, full_load_hours) {
  mwh <- power_mw * full_load_hours
  c(GJ = mwh * 3.6, MWh = mwh, TJ = mwh * 3.6e-3)
}

#' Build the project cash-flow table
#'
#' Implements equations A20-A31.  Year 0 is the evaluation date; capital is
#' spent during drilling and construction, and heat sales start in year
#' \code{drilling_years + lagging_years} (Eq. A30).
#'
#' Taxable income is gross margin less straight-line depreciation and (in the
#' first year of operation) any investment deduction.  Losses are carried
#' forward for \code{loss_carry_forward_years}; with the paper's special case of
#' zero years, a loss is monetised immediately as a tax credit, on the
#' assumption that the group has profits elsewhere.
#'
#' @param result a \code{gd_result} from \code{\link{doublet_simulate}}, or a
#'   list carrying \code{thermal_power_mw} and \code{pump_power_gross_kw}.
#' @param econ a \code{gd_economics} from \code{\link{economics_spec}}.
#' @return a data frame with one row per year and columns for heat produced,
#'   revenue, capex, opex, depreciation, taxable income, tax, net and
#'   discounted cash flow, and their cumulative sums.
#' @export
doublet_cashflow <- function(result, econ) {
  stopifnot(inherits(econ, "gd_economics"))
  power_mw <- result$thermal_power_mw
  pump_kw  <- result$pump_power_gross_kw

  first_heat <- econ$drilling_years + econ$lagging_years
  last_year  <- first_heat + econ$lifetime_years - 1
  years      <- 0:last_year

  heat_gj_full <- unname(annual_heat(power_mw, econ$full_load_hours)["GJ"])
  producing    <- years >= first_heat

  heat_gj <- ifelse(producing, heat_gj_full, 0)
  revenue <- heat_gj * econ$heat_price * 1e-6            # -> million units

  # CAPEX (Eq. A24), spread over the pre-production years
  capex_total <- econ$capex_wells + econ$capex_heat_exchanger +
    econ$n_pumps * econ$capex_pumps + econ$capex_other
  capex <- numeric(length(years))
  if (first_heat > 0) {
    capex[years < first_heat] <- capex_total / first_heat
  } else {
    capex[1] <- capex_total
  }

  # OPEX (Eq. A26)
  opex_fixed    <- ifelse(producing, econ$opex_fixed_rate * capex_total, 0)
  opex_variable <- ifelse(producing, heat_gj * econ$opex_variable_rate * 1e-6, 0)
  elec_kwh      <- ifelse(producing, pump_kw * econ$full_load_hours, 0)
  opex_elec     <- elec_kwh * econ$electricity_price * 1e-6
  refurb <- numeric(length(years))
  if (econ$pump_replacement_years > 0) {
    repl <- seq(first_heat + econ$pump_replacement_years, last_year,
                by = econ$pump_replacement_years)
    refurb[years %in% repl] <- econ$n_pumps * econ$pump_refurbishment
  }
  opex <- opex_fixed + opex_variable + opex_elec + refurb

  # Subsidy at first heat
  grant <- numeric(length(years))
  grant[years == first_heat] <- econ$subsidy

  # Straight-line depreciation (SLCA) + investment deduction
  depreciation <- numeric(length(years))
  dep_years <- seq(first_heat, min(first_heat + econ$depreciation_years - 1,
                                   last_year))
  depreciation[years %in% dep_years] <- capex_total / econ$depreciation_years
  deduction <- numeric(length(years))
  deduction[years == first_heat] <- capex_total * econ$investment_deduction

  # Tax with loss carry-forward (Eq. A27-A29)
  gross_margin <- revenue + grant - opex
  taxable_raw  <- gross_margin - depreciation - deduction
  taxable <- tax <- numeric(length(years))
  carry <- 0
  carry_age <- integer(0)
  carry_amt <- numeric(0)

  for (i in seq_along(years)) {
    ti <- taxable_raw[i]
    if (econ$loss_carry_forward_years <= 0) {
      taxable[i] <- ti                       # losses monetised immediately
    } else {
      if (ti < 0) {
        carry_amt <- c(carry_amt, -ti)
        carry_age <- c(carry_age, 0L)
        taxable[i] <- 0
      } else {
        avail <- sum(carry_amt)
        used  <- min(avail, ti)
        taxable[i] <- ti - used
        # consume oldest losses first
        rem <- used
        for (j in seq_along(carry_amt)) {
          take <- min(carry_amt[j], rem)
          carry_amt[j] <- carry_amt[j] - take
          rem <- rem - take
          if (rem <= 0) {
            break
          }
        }
      }
      carry_age <- carry_age + 1L
      keep <- carry_age <= econ$loss_carry_forward_years & carry_amt > 1e-12
      carry_amt <- carry_amt[keep]
      carry_age <- carry_age[keep]
    }
    tax[i] <- taxable[i] * econ$tax_rate
  }

  net_cash <- revenue + grant - capex - opex - tax
  disc     <- 1 / (1 + econ$discount_rate)^years
  disc_cash <- net_cash * disc

  cash_out <- capex + opex + tax

  data.frame(
    year = years,
    producing = producing,
    heat_GJ = heat_gj,
    revenue = revenue,
    capex = capex,
    opex = opex,
    opex_fixed = opex_fixed,
    opex_variable = opex_variable,
    opex_electricity = opex_elec,
    opex_refurbishment = refurb,
    subsidy = grant,
    depreciation = depreciation,
    taxable_income = taxable,
    tax = tax,
    cash_out = cash_out,
    net_cash_flow = net_cash,
    discount_factor = disc,
    discounted_cash_flow = disc_cash,
    undiscounted_cumulative = cumsum(net_cash),
    discounted_cumulative = cumsum(disc_cash),
    row.names = NULL
  )
}

#' Net present value of a doublet project
#'
#' Equations 7 and A31-A32: the sum of discounted net cash flows.
#'
#' @param result a \code{gd_result}, or a cash-flow data frame from
#'   \code{\link{doublet_cashflow}}.
#' @param econ a \code{gd_economics}; required when \code{result} is a result.
#' @return NPV in million currency units.
#' @export
doublet_npv <- function(result, econ = NULL) {
  cf <- if (is.data.frame(result)) { result } else { doublet_cashflow(result, econ) }
  sum(cf$discounted_cash_flow)
}

#' Unit technical cost (levelised cost of heat)
#'
#' The break-even heat price: the price at which the project's NPV is exactly
#' zero.  Two definitions are available.
#'
#' \code{method = "breakeven"} (default) solves NPV(heat price) = 0 numerically.
#' This is the only definition that is internally consistent once tax is in the
#' model, because tax itself depends on the heat price.
#'
#' \code{method = "paper"} reproduces the literal definition in Van Wees et al.
#' (2012): cumulative discounted cash-out divided by cumulative discounted heat
#' produced. Because the cash-out used there includes a tax term that is itself
#' a function of the heat price, this ratio is only approximately the
#' break-even price; it is provided for comparison with published figures.
#' Set \code{include_tax = FALSE} to get the pre-tax levelised cost.
#'
#' @inheritParams doublet_npv
#' @param method \code{"breakeven"} or \code{"paper"}.
#' @param include_tax logical; include tax in the cash-out for
#'   \code{method = "paper"}.
#' @param interval search bracket for the break-even price, per GJ.
#' @return a named vector with the UTC per GJ, per MWh and in cents per kWh.
#' @export
doublet_utc <- function(result, econ = NULL,
                        method = c("breakeven", "paper"),
                        include_tax = TRUE,
                        interval = c(0, 1e4)) {
  method <- match.arg(method)
  as_vec <- function(per_gj) {
    c(per_GJ = per_gj, per_MWh = per_gj * 3.6, ct_per_kWh = per_gj * 0.36)
  }

  if (method == "paper" || is.null(econ)) {
    cf <- if (is.data.frame(result)) { result } else { doublet_cashflow(result, econ) }
    out <- cf$capex + cf$opex + if (include_tax) { cf$tax } else { 0 }
    cost_disc <- sum(out * cf$discount_factor) * 1e6
    heat_disc <- sum(cf$heat_GJ * cf$discount_factor)
    if (heat_disc <= 0) {
      return(as_vec(NA_real_))
    }
    return(as_vec(cost_disc / heat_disc))
  }

  if (is.data.frame(result)) {
    stop("method = 'breakeven' needs the technical result and `econ`, ",
       "not a cash-flow table.")
  }
  f <- function(price) {
    e <- econ
    e$heat_price <- price
    doublet_npv(doublet_cashflow(result, e))
  }
  if (f(interval[1]) > 0) {
    return(as_vec(interval[1]))
  }
  if (f(interval[2]) < 0) {
    return(as_vec(NA_real_))
  }
  as_vec(stats::uniroot(f, interval = interval, tol = 1e-8)$root)
}

#' Payback time (discounted and undiscounted)
#'
#' @inheritParams doublet_npv
#' @return a named vector of years from the evaluation date, \code{NA} if the
#'   project never breaks even within its lifetime.
#' @export
doublet_payback <- function(result, econ = NULL) {
  cf <- if (is.data.frame(result)) { result } else { doublet_cashflow(result, econ) }
  first_pos <- function(v) {
    i <- which(v > 0)
    if (length(i)) {
      cf$year[i[1]]
    } else {
      NA_real_
    }
  }
  c(undiscounted = first_pos(cf$undiscounted_cumulative),
    discounted   = first_pos(cf$discounted_cumulative))
}

#' Full techno-economic evaluation of a doublet
#'
#' @param d a \code{gd_doublet}.
#' @param econ a \code{gd_economics}.
#' @param ... passed to \code{\link{doublet_simulate}}.
#' @return a list with the technical \code{result}, the \code{cashflow} table,
#'   \code{npv}, \code{utc} and \code{payback}.
#' @export
doublet_evaluate <- function(d, econ, ...) {
  res <- doublet_simulate(d, ...)
  cf  <- doublet_cashflow(res, econ)
  list(result = res, cashflow = cf,
       npv = doublet_npv(cf), utc = doublet_utc(res, econ),
       payback = doublet_payback(cf))
}
