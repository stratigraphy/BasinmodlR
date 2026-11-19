# finance.R -- who invests, how they finance it, and the SDE++
#
# One annual cash-flow engine serves every company type; what differs
# between a greenhouse cooperative, a utility, a public heat company and a
# project-finance SPV is a handful of parameters (debt share and rate,
# required return, tax position, depreciation, horizon, decision rule).
# Those parameters are an investor_profile().  The SDE++ is a separate
# object (sde_scheme()) because its rules belong to the subsidy, not to
# the investor.
#
# Sources for the defaults (check every year):
# * PBL, Advies basisbedragen SDE++ 2026, Tabel 6.1: geothermie debt 70 % at 5.75 %, return on
# equity 14.5 %, 10-year loan, depreciation 15 years, Vpb 25.8 %, inflation 2 %; WACC 8.4 % nominal.
# Tabel 4.7: the correctiebedrag for geothermal heat is 70 % x TTF (LHV).
# * PBL, Advies basisbedragen SDE++ 2026, Tabel 3.9/3.10: basisbedragen, voorlopig
# correctiebedrag 0.0273 EUR/kWh, basisenergieprijs 0.0131 EUR/kWh, 6000 full-load hours.
# * RVO: subsidy = (basisbedrag - max(correctiebedrag, basisenergieprijs)) x production,
# 15 years for (deep) geothermal.
# * EIA 2026: 45.5 % of eligible investment deducted from taxable profit.
# * Vennootschapsbelasting 25.8 % (top rate).

#' Financial profile of the company that would build the doublet
#'
#' One cash-flow engine, five standard company structures.  The structures differ in how they finance
#' (project finance with a bank loan sized on the project versus balance-sheet money), what return they
#' need, whether tax losses can be used at once against other profits, how long they look ahead, and which
#' number decides (\code{"equity"}: NPV of the cash to the shareholders at the cost of equity, with a minimum
#' debt-service cover for the bank; \code{"project"}: after-tax NPV of the unlevered project at the WACC;
#' \code{"pretax"}: the older real pre-tax NPV).
#' \describe{
#'   \item{\code{"project_finance"}}{Special-purpose company with a non-recourse loan, the structure PBL
#'     assumes when it sets the SDE++ basisbedrag for geothermal (advice 2026, Tabel 6.1): 70 \% debt at 5.75 \%
#'     over 10 years, 14.5 \% return on equity, depreciation 15 years, Vpb 25.8 \%, no group tax relief,
#'     minimum DSCR 1.3.  Use it to see whether a project works "the SDE++ way".}
#'   \item{\code{"grower"}}{Greenhouse grower or growers' cooperative investing from its own balance sheet with a
#'     bank loan (60 \% at 5.75 \% over 15 years), needing about 10 \% on equity, using EIA (45.5 \%) and offsetting early tax
#'     losses against the horticulture business; the heat price is the avoided gas cost.}
#'   \item{\code{"utility"}}{Energy company or heat-network operator deciding on the after-tax corporate WACC
#'     (7 \% nominal), 30 years, depreciation 20 years, EIA, group relief.}
#'   \item{\code{"public_heat"}}{Publicly owned heat company under the Wet collectieve warmte: cheap public
#'     capital (WACC about 4 \% nominal), 40-year horizon, depreciation 30 years; with cost-based tariffs the
#'     question becomes which tariff is needed (\code{breakeven_price}) and whether it is affordable.}
#'   \item{\code{"pretax"}}{The simple pre-tax real NPV used before version 0.7 (discount rate from
#'     \code{\link{project_economics}}).}
#' }
#' All numbers are defaults for the Netherlands around 2025-2026 and are meant to be overridden.
#' @param type one of the structures above, or \code{"custom"} (start from \code{"project_finance"}).
#' @param ... any field to override: \code{debt_share, debt_rate, loan_years, cost_of_equity, wacc,
#'   tax_rate, depreciation_years, lifetime, inflation, eia_rate, group_relief, decision, min_dscr,
#'   price_escalation, geological_pos, dry_hole_share}.
#' @return a list of class \code{gx_investor}.
#' @export
investor_profile <- function(type = c("project_finance", "grower", "utility", "public_heat", "pretax", "custom"), ...) {
  type <- match.arg(type)
  base <- list(debt_share = 0.70, debt_rate = 0.0575, loan_years = 10, cost_of_equity = 0.145, wacc = NA_real_,
               tax_rate = 0.258, depreciation_years = 15, lifetime = 30, inflation = 0.02, price_escalation = 0.02,
               eia_rate = 0, group_relief = FALSE, decision = "equity", min_dscr = 1.3,
               geological_pos = 1, dry_hole_share = 0.6)
  p <- switch(type,
    project_finance = base,
    custom = base,
    grower = utils::modifyList(base, list(debt_share = 0.60, loan_years = 15, cost_of_equity = 0.10, eia_rate = 0.455,
                                          group_relief = TRUE, min_dscr = 1.2)),
    utility = utils::modifyList(base, list(debt_share = 0.50, cost_of_equity = 0.09, wacc = 0.07, depreciation_years = 20,
                                           eia_rate = 0.455, group_relief = TRUE, decision = "project", min_dscr = 0)),
    public_heat = utils::modifyList(base, list(debt_share = 0.80, debt_rate = 0.035, loan_years = 30, cost_of_equity = 0.06,
                                               wacc = 0.04, depreciation_years = 30, lifetime = 40, eia_rate = 0.455,
                                               group_relief = TRUE, decision = "project", min_dscr = 0)),
    pretax = utils::modifyList(base, list(decision = "pretax", debt_share = 0, tax_rate = 0, min_dscr = 0)))
  p <- utils::modifyList(p, list(...))
  if (!is.finite(p$wacc)) {
    p$wacc <- p$debt_share * p$debt_rate * (1 - p$tax_rate) + (1 - p$debt_share) * p$cost_of_equity
  }
  p$type <- type
  structure(p, class = "gx_investor")
}

#' @export
print.gx_investor <- function(x, ...) {
  cat(sprintf("investor '%s': decides on %s NPV; debt %.0f%% at %.1f%% over %d y, cost of equity %.1f%%, WACC %.1f%%,\n  tax %.1f%%%s, depreciation %d y, horizon %d y, EIA %.1f%%, inflation %.1f%%%s\n",
              x$type, x$decision, 100 * x$debt_share, 100 * x$debt_rate, x$loan_years, 100 * x$cost_of_equity, 100 * x$wacc,
              100 * x$tax_rate, if (x$group_relief) { " (losses used at once)" } else { " (losses carried forward)" },
              x$depreciation_years, x$lifetime, 100 * x$eia_rate, 100 * x$inflation,
              if (x$min_dscr > 0) { sprintf(", min DSCR %.2f", x$min_dscr) } else { "" }))
  invisible(x)
}

# SDE++ 2026 advice (PBL, Tabel 3.9/3.10): basisbedrag EUR/kWh by category
.sde_2026 <- data.frame(
  category = c("ondiepe geothermie (basislast)", "diepe geothermie <12 MWth (basislast)",
               "diepe geothermie 12-20 MWth (basislast)", "diepe geothermie >=20 MWth (basislast)",
               "diepe geothermie <12 MWth, warmtenet HT", "diepe geothermie >=12 MWth, warmtenet HT",
               "diepe geothermie (middenlast)", "diepe geothermie, uitbreiding"),
  basis = c(0.1075, 0.0799, 0.0696, 0.0627, 0.1476, 0.1325, 0.0997, 0.0477),
  flh = c(6000, 6000, 6000, 6000, 6000, 6000, 5000, 6000), stringsAsFactors = FALSE)

#' The SDE++ subsidy as it applies to a geothermal doublet
#'
#' Per year of the subsidy period: subsidy = (basisbedrag - max(correctiebedrag, basisenergieprijs)) x the
#' production that qualifies, the production being capped at the category's full-load hours times the capacity.
#' The basisbedrag is fixed in nominal euros for the whole period; the correctiebedrag follows the market value
#' of heat (gas price) year by year, so pass a path to test gas-price scenarios.  Below the basisenergieprijs
#' the subsidy stops growing (the floor).
#'
#' Defaults are the PBL advice for SDE++ 2026: deep geothermal 0.0799 (<12 MWth), 0.0696 (12-20 MWth),
#' 0.0627 (>=20 MWth) EUR/kWh, shallow geothermal (500-1500 m) 0.1075 EUR/kWh, voorlopig correctiebedrag
#' 0.0273 and basisenergieprijs 0.0131 EUR/kWh, 6000 full-load hours, 15 years.  The basisbedrag actually
#' granted is the amount applied for in the phase in which you apply (it can be lower than the maximum, which
#' improves the ranking).
#' @param basis_eur_kwh basisbedrag; \code{NULL} = by category from capacity and depth.
#' @param correction_eur_kwh correctiebedrag, one value or one per subsidy year.
#' @param floor_eur_kwh basisenergieprijs.
#' @param years subsidy duration.
#' @param max_flh maximum subsidised full-load hours per year; \code{NULL} = from the category.
#' @param category \code{"auto"} (shallow below \code{shallow_depth_m}, deep by MWth class), or a category
#'   name from the 2026 table (see \code{sde_categories()}).
#' @param shallow_depth_m depth limit of "ondiepe geothermie".
#' @param share_applied share of the maximum basisbedrag that is applied for (1 = the maximum).
#' @return a list of class \code{gx_sde}.
#' @export
sde_scheme <- function(basis_eur_kwh = NULL, correction_eur_kwh = 0.0273, floor_eur_kwh = 0.0131, years = 15,
                       max_flh = NULL, category = "auto", shallow_depth_m = 1500, share_applied = 1) {
  structure(list(basis = basis_eur_kwh, correction = correction_eur_kwh, floor = floor_eur_kwh, years = years,
                 max_flh = max_flh, category = category, shallow_depth_m = shallow_depth_m,
                 share_applied = share_applied, table = .sde_2026), class = "gx_sde")
}

#' @rdname sde_scheme
#' @export
sde_categories <- function() .sde_2026

#' SDE++ correctiebedrag for geothermal heat from the gas price
#'
#' PBL (advice SDE++ 2026, Tabel 4.7, method 17 "Warmte, groot"): correctiebedrag = 70 \% x TTF (lower heating
#' value).  0.0273 EUR/kWh corresponds to a TTF of about 39 EUR/MWh.
#' @param ttf_eur_mwh TTF gas price (EUR/MWh, LHV), one value or a path per year.
#' @return EUR/kWh, for \code{sde_scheme(correction_eur_kwh = )}.
#' @export
sde_correction_from_ttf <- function(ttf_eur_mwh) 0.7 * ttf_eur_mwh / 1000

.sde_category <- function(mw, depth, s) {
  if (!identical(s$category, "auto")) {
    return(rep(s$category, length(mw)))
  }
  ifelse(depth < s$shallow_depth_m, "ondiepe geothermie (basislast)",
    ifelse(mw < 12, "diepe geothermie <12 MWth (basislast)",
      ifelse(mw < 20, "diepe geothermie 12-20 MWth (basislast)", "diepe geothermie >=20 MWth (basislast)")))
}

# SDE++ per MWh for each year (matrix n x years) and the category
.sde_rates <- function(mw, depth, s) {
  cat <- .sde_category(mw, depth, s)
  i <- match(cat, s$table$category)
  if (any(is.na(i)) && is.null(s$basis)) {
    stop("Unknown SDE++ category: ", paste(unique(cat[is.na(i)]), collapse = ", "))
  }
  basis <- if (!is.null(s$basis)) { rep(s$basis, length(mw)) } else { s$table$basis[i] }
  basis <- basis * s$share_applied
  flh <- if (!is.null(s$max_flh)) { rep(s$max_flh, length(mw)) } else { s$table$flh[i] }
  corr <- rep_len(s$correction, s$years)
  rate <- outer(basis, pmax(corr, s$floor), "-")              # EUR/kWh, n x years
  list(rate_eur_mwh = pmax(rate, 0) * 1000, category = cat, basis = basis, flh = flh)
}

# The cash-flow engine, vectorised over candidate projects ####
# capex (EUR), opex0 (EUR/yr, today's money, without pumps), sold (MWh/yr), price (EUR/GJ, year 1),
# mw (capacity), depth (m), e = project_economics, inv = investor_profile, sde = sde_scheme or NULL
.finance <- function(capex, opex0, sold, price, mw, depth, e, inv, sde = NULL, keep_flows = FALSE) {
  n <- length(capex)
  L <- inv$lifetime
  if (inv$decision == "pretax") {                                     # the old real pre-tax measure
    r <- e$discount_rate
    AF <- .af(r, e$lifetime)
    sub <- sold * 3.6 * e$subsidy_eur_gj
    AFs <- .af(r, min(e$subsidy_years, e$lifetime))
    sde_pv <- 0
    sde1 <- rep(0, n)
    cat <- rep(NA_character_, n)
    if (!is.null(sde)) {
      sr <- .sde_rates(mw, depth, sde)
      el <- pmin(sold, mw * sr$flh)
      sde_pv <- as.vector((sr$rate_eur_mwh * el) %*% (1 + r)^(-seq_len(ncol(sr$rate_eur_mwh))))
      sde1 <- sr$rate_eur_mwh[, 1] * el
      cat <- sr$category
    }
    npv <- -capex + (sold * 3.6 * price - opex0) * AF + sub * AFs + sde_pv - e$pump_capex * .pv_repl(e)
    return(list(npv = npv, npv_equity = NA_real_, npv_project = npv, min_dscr = NA_real_, feasible = npv > 0,
                sde_year1 = sde1, sde_category = cat))
  }
  pos <- inv$geological_pos
  debt <- capex * inv$debt_share
  eq0 <- capex - debt
  ann <- if (inv$debt_share > 0) { debt * inv$debt_rate / (1 - (1 + inv$debt_rate)^(-inv$loan_years)) } else { 0 * capex }
  bal <- debt
  loss_e <- loss_p <- rep(0, n)
  sr <- if (!is.null(sde)) { .sde_rates(mw, depth, sde) } else { NULL }
  el <- if (!is.null(sr)) { pmin(sold, mw * sr$flh) } else { 0 }
  npv_e <- -eq0
  npv_p <- -capex
  dscr <- rep(Inf, n)
  ke <- inv$cost_of_equity
  kp <- inv$wacc
  flows <- if (keep_flows) { vector("list", L) } else { NULL }
  for (y in seq_len(L)) {
    esc <- (1 + inv$price_escalation)^(y - 1)
    inf <- (1 + inv$inflation)^(y - 1)
    rev <- sold * 3.6 * price * esc
    sub <- if (y <= e$subsidy_years) { sold * 3.6 * e$subsidy_eur_gj } else { 0 }
    sde_y <- if (!is.null(sr) && y <= ncol(sr$rate_eur_mwh)) { sr$rate_eur_mwh[, y] * el } else { 0 }
    opex <- opex0 * inf + (if (e$pump_years > 0 && y %% e$pump_years == 0 && y < L) { e$pump_capex * inf } else { 0 })
    ebitda <- rev + sub + sde_y - opex
    dep <- if (y <= inv$depreciation_years) { capex / inv$depreciation_years } else { 0 }
    eia <- if (y == 1) { inv$eia_rate * capex } else { 0 }
    int <- bal * inv$debt_rate
    pay <- if (y <= inv$loan_years) { ann } else { 0 }
    bal <- pmax(bal - (pay - int), 0)
    tx <- function(base, loss) {                              # tax with or without group relief
      if (inv$group_relief) {
        return(list(tax = inv$tax_rate * base, loss = loss))
      }
      b <- base - loss
      tax <- inv$tax_rate * pmax(b, 0)
      list(tax = tax, loss = pmax(-b, 0))
    }
    te <- tx(ebitda - int - dep - eia, loss_e)
    loss_e <- te$loss
    tp <- tx(ebitda - dep - eia, loss_p)
    loss_p <- tp$loss
    cfe <- ebitda - pay - te$tax
    cfp <- ebitda - tp$tax
    if (y <= inv$loan_years && inv$debt_share > 0) {
      dscr <- pmin(dscr, (ebitda - te$tax) / pmax(ann, 1e-9))
    }
    npv_e <- npv_e + cfe / (1 + ke)^y
    npv_p <- npv_p + cfp / (1 + kp)^y
    if (keep_flows) {
      flows[[y]] <- data.frame(year = y, revenue = rev, sde = sde_y + sub, opex = opex, ebitda = ebitda,
      interest = int, debt_service = pay, depreciation = dep, eia = eia, tax = te$tax, cash_to_equity = cfe,
      project_cash = cfp, check.names = FALSE)
    }
  }
  # geological risk: a dry hole loses the wells (dry_hole_share of capex); expected NPV
  dry <- -inv$dry_hole_share * capex
  npv_e <- pos * npv_e + (1 - pos) * (dry * (1 - inv$debt_share))
  npv_p <- pos * npv_p + (1 - pos) * dry
  npv <- if (inv$decision == "equity") { npv_e } else { npv_p }
  ok <- npv > 0 & (inv$min_dscr <= 0 | inv$debt_share <= 0 | dscr >= inv$min_dscr)
  out <- list(npv = npv, npv_equity = npv_e, npv_project = npv_p, min_dscr = ifelse(is.finite(dscr), dscr, NA_real_),
              feasible = ok, sde_year1 = if (!is.null(sr)) { sr$rate_eur_mwh[, 1] * el } else { rep(0, n) },
              sde_category = if (!is.null(sr)) { sr$category } else { rep(NA_character_, n) })
  if (keep_flows) {
    out$flows <- do.call(rbind, flows)
  }
  out
}

#' Year-by-year cash flow of one project
#' @param x a \code{gx_coupling}.
#' @param project project number.
#' @return data frame per year: revenue, SDE, opex, EBITDA, interest, debt service, depreciation, EIA, tax,
#'   cash to equity, project cash flow (EUR, nominal).
#' @export
project_cashflow <- function(x, project = 1) {
  if (inherits(x, "bm_project")) {
    if (is.null(x$cashflow)) {
      stop("No year-by-year cash flow: no working project, or the 'pretax' investor.")
    }
    return(x$cashflow)
  }
  p <- x$projects[x$projects$project_id == project, ]
  if (!nrow(p)) {
    stop("No such project.")
  }
  f <- .finance(p$capex, p$opex_fixed + p$opex_pumping, p$heat_sold_mwh, p$price_eur_gj, p$power_mw, p$depth,
                x$economics, x$investor, x$sde, keep_flows = TRUE)
  if (is.null(f$flows)) {
    stop("Year-by-year flows are not kept for the 'pretax' investor.")
  }
  f$flows
}

#' Heat price that makes a project break even for its investor
#'
#' Solves the investor's decision NPV = 0 for the year-1 heat price (EUR/GJ), with the SDE++ if given.  For a
#' public heat company with cost-based tariffs this is the tariff the project needs; for a grower it is the
#' gas-equivalent heat value at which drilling pays.
#' @param x a \code{gx_coupling}.
#' @param project project number(s); default all.
#' @return numeric vector, EUR/GJ.
#' @export
breakeven_price <- function(x, project = NULL) {
  if (inherits(x, "bm_project")) {
    return(if (is.null(x$best)) { NA_real_ } else { x$best$breakeven_eur_gj })
  }
  p <- x$projects
  if (!is.null(project)) {
    p <- p[p$project_id %in% project, ]
  }
  out <- numeric(nrow(p))
  for (i in seq_len(nrow(p))) {
    f <- function(pr) .finance(p$capex[i], p$opex_fixed[i] + p$opex_pumping[i], p$heat_sold_mwh[i], pr, p$power_mw[i],
                               p$depth[i], x$economics, x$investor, x$sde)$npv
    out[i] <- tryCatch(stats::uniroot(f, c(-50, 200))$root, error = function(e) NA_real_)
  }
  out
}
