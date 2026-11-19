# screen.R -- run the doublet model on every prospect for a client

# build a gd_doublet for one prospect row
.build_doublet <- function(row, design, injection_temp, spacing) {
  zmid <- row$top_depth + row$thickness / 2
  shoe <- min(max(design$shoe_fraction * zmid, design$pump_depth + 100), zmid - 50)
  mk <- function(nm, skin, pump) {
    well_spec(nm, section_md = c(shoe, zmid), section_tvd = c(shoe, zmid),
              d_inner = inch_to_m(design$d_inner_in),
              roughness = milliinch_to_m(rep_len(design$roughness_milliinch, 2)),
              d_outer = inch_to_m(design$d_outer_in),
              segment_length_target = design$segment_length_m,
              skin = skin, pump_present = pump,
              pump_depth = min(design$pump_depth, shoe - 50),
              pump_efficiency = design$pump_efficiency)
  }
  aq <- aquifer_spec(row$top_depth, row$top_depth, row$thickness,
                     mdarcy_to_m2(row$permeability_md), row$ntg,
                     ppm_to_massfraction(row$salinity_ppm), spacing)
  gt <- geotherm(row$surface_temp, gradient = row$gradient_c_km / 1000)
  doublet_spec(aq, mk("producer", design$skin_prod, TRUE),
               mk("injector", design$skin_inj, FALSE), gt,
               injection_temp = injection_temp,
               pump_pressure = bar_to_pa(design$pump_pressure_bar))
}

.simulate <- function(d, design) {
  if (design$operation == "cop") {
    doublet_match_cop(d, design$cop_target, bar_to_pa(design$p_min_bar),
                    bar_to_pa(design$p_max_bar))
  } else {
    doublet_simulate(d)
  }
}

# economics for the per-doublet result
.econ_for <- function(row, res, assum, heat_price, hours, extra_capex = 0) {
  zmid <- row$top_depth + row$thickness / 2
  a <- assum
  economics_spec(
    lifetime_years = a$lifetime_years, drilling_years = a$drilling_years,
    lagging_years = a$lagging_years, full_load_hours = hours,
    heat_price = heat_price, electricity_price = a$electricity_price,
    capex_wells = 2 * well_cost_polynomial(zmid, a$well_cost_coef, a$well_cost_scaling),
    capex_heat_exchanger = a$hx_fixed + a$hx_per_mw * res$thermal_power_mw,
    capex_pumps = a$capex_pumps, capex_other = a$capex_other + extra_capex,
    opex_fixed_rate = a$opex_fixed_rate, opex_variable_rate = a$opex_variable_rate,
    pump_refurbishment = a$pump_refurbishment,
    pump_replacement_years = a$pump_replacement_years, n_pumps = a$n_pumps,
    tax_rate = a$tax_rate, discount_rate = a$discount_rate,
    depreciation_years = a$depreciation_years,
    loss_carry_forward_years = a$loss_carry_forward_years,
    investment_deduction = a$investment_deduction, subsidy = a$subsidy)
}

# Monte Carlo set-up from a prospect row (own columns, else design fall-backs)
.mc_inputs <- function(row, d, design) {
  has <- function(n) n %in% names(row) && is.finite(row[[n]])
  k <- row$permeability_md
  perm <- if (has("perm_p90_md") && has("perm_p10_md")) {
    uncertain(mdarcy_to_m2(k), p90 = mdarcy_to_m2(row$perm_p90_md),
            p10 = mdarcy_to_m2(row$perm_p10_md))
  } else {
    uncertain(mdarcy_to_m2(k), p90 = mdarcy_to_m2(k / design$mc_perm_factor),
                 p10 = mdarcy_to_m2(k * design$mc_perm_factor))
  }
  h <- row$thickness
  thick <- if (has("thick_minus_sd") && has("thick_plus_sd")) {
    uncertain(h, minus_sd = row$thick_minus_sd, plus_sd = row$thick_plus_sd)
  } else {
    uncertain(h, minus_sd = h * (1 - design$mc_thick_rel),
                 plus_sd = h * (1 + design$mc_thick_rel))
  }
  n0 <- row$ntg
  ntg <- if (has("ntg_min") && has("ntg_max")) {
    uncertain(n0, min = row$ntg_min, max = row$ntg_max)
  } else {
    uncertain(n0, min = max(0.05, n0 - design$mc_ntg_halfrange),
                 max = min(1, n0 + design$mc_ntg_halfrange))
  }
  list(permeability = perm, thickness = thick, ntg = ntg)
}

#' Screen one prospect
#'
#' @param row one-row prospect data frame.
#' @param client a \code{gx_client}.
#' @param design a \code{\link{well_design}}.
#' @param assumptions a \code{\link{econ_assumptions}}.
#' @param mc_n Monte Carlo realisations (0 = deterministic only).
#' @param seed random seed for the Monte Carlo.
#' @return a list: \code{row} (one-row summary data frame), \code{result}
#'   (the \code{gd_result}), \code{econ}, \code{mc}.
#' @export
screen_prospect <- function(row, client, design, assumptions, mc_n = 0, seed = 1) {
  stopifnot(inherits(client, "gx_client"), inherits(design, "gx_design"),
            inherits(assumptions, "gx_assumptions"))
  if (isTRUE(row$excluded)) {
    return(list(row = data.frame(id = row$id, x = row$x, y = row$y,
                               status = paste0("excluded: ", row$excluded_by),
                               stringsAsFactors = FALSE),
              result = NULL, econ = NULL, mc = NULL))
  }
  if (client$type == "network") {
    return(.screen_network(row, client, design, assumptions, mc_n = mc_n, seed = seed))
  }
  inj_t <- client_injection_temp(client)
  spacing <- design$well_distance_m
  fail <- function(msg) list(row = cbind(row[, c("id", "x", "y")], status = msg,
                                         stringsAsFactors = FALSE),
                             result = NULL, econ = NULL, mc = NULL)
  res <- try({
    d <- .build_doublet(row, design, inj_t, spacing)
    r <- .simulate(d, design)
    for (it in 1:2) {      # spacing / breakthrough iteration
      if (!design$auto_spacing) {
        break
      }
      q <- r$q_mass / r$density_at_pump
      need <- required_spacing(design$lifetime_years, row$thickness * row$ntg, q,
                               design$aquifer_rhoc, safety = design$spacing_safety)
      if (need <= spacing * 1.01) {
        break
      }
      spacing <- need
      d <- .build_doublet(row, design, inj_t, spacing)
      r <- .simulate(d, design)
    }
    r
  }, silent = TRUE)
  if (inherits(res, "try-error")) {
    return(fail(paste("model error:", conditionMessage(attr(res, "condition")))))
  }
  r <- res
  if (!isTRUE(r$converged)) {
    return(fail("did not converge"))
  }
  qvol <- r$q_mass / r$density_at_pump
  spacing <- r$doublet$aquifer$well_distance
  tb <- breakthrough_years(spacing, row$thickness * row$ntg, qvol, design$aquifer_rhoc)

  out <- data.frame(
    id = row$id, x = row$x, y = row$y, status = "ok",
    top_depth = row$top_depth, aquifer_temp = r$aquifer_temp,
    production_temp = r$production_temp, injection_temp = r$injection_temp,
    transmissivity_dm = r$transmissivity_dm, flow_m3h = r$q_vol_pump_m3h,
    power_mw = r$thermal_power_mw, pump_kw = r$pump_power_gross_kw, cop = r$cop,
    pump_bar = pa_to_bar(r$doublet$pump_pressure),
    spacing_m = spacing, breakthrough_yr = tb,
    breakthrough_ok = tb >= design$lifetime_years * 0.999,
    stringsAsFactors = FALSE)

  econ <- NULL
  if (client$type == "heat") {
    dist <- client_distance_km(row, client)
    cp <- couple_heat_demand(r$thermal_power_mw, r$production_temp, dist, client)
    out$distance_km <- dist
    out$supply_ok <- cp$supply_ok
    out$temp_margin <- cp$temp_margin
    out$n_doublets <- cp$n_doublets
    out$delivered_mw <- cp$delivered_mw
    out$coverage <- cp$coverage
    out$geo_gwh <- cp$geo_gwh
    out$hours <- cp$hours
    if (cp$supply_ok) {
      pipe <- client$pipeline_cost_per_km * dist / cp$n_doublets
      econ <- .econ_for(row, r, assumptions, cp$effective_heat_price, cp$hours, pipe)
      cf <- doublet_cashflow(r, econ)
      out$npv_doublet <- doublet_npv(cf)
      out$npv_total <- out$npv_doublet * cp$n_doublets
      out$utc_per_gj <- unname(doublet_utc(r, econ)["per_GJ"])
      out$utc_per_gj_delivered <- out$utc_per_gj / (1 - cp$pipeline_loss_frac)
      out$saving_per_gj <- client$alt_heat_cost - out$utc_per_gj_delivered
      out$capex_total <- cp$n_doublets * (econ$capex_wells + econ$capex_heat_exchanger +
                                            econ$capex_pumps + econ$capex_other)
    } else {
      out$status <- "supply temperature not met"
    }
  } else {
    hours <- client$full_load_hours
    econ <- .econ_for(row, r, assumptions, client$heat_price, hours)
    if (client$type == "investor") {
      econ$discount_rate <- client$hurdle_rate
    }
    cf <- doublet_cashflow(r, econ)
    out$n_doublets <- 1L
    out$hours <- hours
    out$geo_gwh <- r$thermal_power_mw * hours / 1000
    out$npv_doublet <- doublet_npv(cf)
    out$npv_total <- out$npv_doublet
    out$utc_per_gj <- unname(doublet_utc(r, econ)["per_GJ"])
    out$capex_total <- econ$capex_wells + econ$capex_heat_exchanger +
      econ$capex_pumps + econ$capex_other
  }

  mc <- NULL
  if (mc_n > 0 && !is.null(econ)) {
    mi <- .mc_inputs(row, r$doublet, design)
    mc <- try(doublet_monte_carlo(r$doublet, n = mc_n, permeability = mi$permeability,
                                  thickness = mi$thickness, ntg = mi$ntg,
                                  econ = econ, seed = seed), silent = TRUE)
    if (inherits(mc, "try-error")) {
      mc <- NULL
    } else {
      s <- summary(mc)
      nd <- if (is.na(out$n_doublets)) { 1 } else { out$n_doublets }
      out$mc_p_success <- prob_exceeds_safe(mc, "npv", 0)
      out$mc_power_p90 <- s["power_MW", "P90"]
      out$mc_power_p50 <- s["power_MW", "P50"]
      out$mc_power_p10 <- s["power_MW", "P10"]
      out$mc_npv_p90 <- s["npv", "P90"] * nd
      out$mc_npv_p50 <- s["npv", "P50"] * nd
      out$mc_npv_p10 <- s["npv", "P10"] * nd
      out$mc_npv_mean <- s["npv", "mean"] * nd
      out$mc_utc_p50 <- s["utc_per_GJ", "P50"]
      out$mc_utc_p90 <- s["utc_per_GJ", "P10"]  # high-cost (bad) tail
    }
  }
  list(row = out, result = r, econ = econ, mc = mc)
}

prob_exceeds_safe <- function(mc, v, thr) prob_exceeds(mc, v, thr)

#' Screen many prospects for a client
#'
#' Deterministic runs for every prospect; Monte Carlo (if \code{mc_n > 0}) for
#' the \code{mc_top} best prospects by a first-pass score, because Monte Carlo
#' costs about \code{mc_n} deterministic runs each.
#'
#' @param prospects a \code{\link{prospect_table}}.
#' @param client a \code{gx_client}.
#' @param design a \code{\link{well_design}}.
#' @param assumptions a \code{\link{econ_assumptions}}.
#' @param mc_n realisations per Monte Carlo run (0 to skip).
#' @param mc_top number of prospects (best deterministic score) given a Monte Carlo run.
#' @param cores parallel workers (a PSOCK cluster: works on Linux, macOS and Windows).
#' @param progress optional function(i, n) called after each prospect (serial only).
#' @return a \code{gx_screen}: \code{results} (data frame), \code{details}
#'   (list by prospect id with result/econ/mc), plus the inputs.
#' @export
screen_prospects <- function(prospects, client, design, assumptions,
                             mc_n = 0, mc_top = 10, cores = 1, progress = NULL) {
  prospects <- prospect_table(prospects)
  n <- nrow(prospects)
  one <- function(i) screen_prospect(prospects[i, , drop = FALSE], client, design,
                                     assumptions, mc_n = 0)
  if (cores > 1) {
    runs <- .par_run(seq_len(n), one, cores)
  } else {
    runs <- vector("list", n)
    for (i in seq_len(n)) {
      r <- one(i)
      if (!is.null(progress)) {
        progress(i, n)
      }
      runs[i] <- list(r)
    }
  }

  if (mc_n > 0) {
    det <- rank_prospects(.assemble(runs, prospects, client, design, assumptions,
                                    mc_n), client)$results
    cand <- head(det$id[det$status == "ok"], mc_top)
    idx <- match(cand, prospects$id)
    if (cores > 1) {
      one_mc <- function(i) {
        screen_prospect(prospects[i, , drop = FALSE], client, design, assumptions, mc_n = mc_n)
      }
      mcr <- .par_run(idx, one_mc, cores)
    } else {
      mcr <- vector("list", length(idx))
      for (k in seq_along(idx)) {
        mcr[k] <- list(screen_prospect(prospects[idx[k], , drop = FALSE],
                                       client, design, assumptions, mc_n = mc_n))
      }
    }
    runs[idx] <- mcr
  }
  .assemble(runs, prospects, client, design, assumptions, mc_n)
}

# run FUN over X on a PSOCK cluster (same code on Linux, macOS and Windows). Workers load BasinmodlR;
# random numbers come from reproducible L'Ecuyer streams seeded from the caller's RNG.
.par_run <- function(X, FUN, cores) {
  cores <- min(as.integer(cores), length(X), parallel::detectCores(logical = FALSE), na.rm = TRUE)
  if (cores < 2) {
    out <- vector("list", length(X))
    for (k in seq_along(X)) {
      out[k] <- list(FUN(X[[k]]))
    }
    return(out)
  }
  cl <- parallel::makePSOCKcluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(BasinmodlR)))
  parallel::clusterSetRNGStream(cl, sample.int(.Machine$integer.max, 1L))
  parallel::parLapply(cl, X, FUN)
}

.assemble <- function(runs, prospects, client, design, assumptions, mc_n) {
  rows <- vector("list", length(runs))
  for (k in seq_along(runs)) {
    rows[k] <- list(runs[[k]][["row"]])
  }
  names(rows) <- names(runs)
  row_names <- vector("list", length(rows))
  for (k in seq_along(rows)) {
    row_names[k] <- list(names(rows[[k]]))
  }
  cols <- unique(unlist(row_names))
  for (k in seq_along(rows)) {
    r <- rows[[k]]
    r[setdiff(cols, names(r))] <- NA
    rows[k] <- list(r[cols])
  }
  res <- do.call(rbind, rows)
  details <- vector("list", length(runs))
  for (k in seq_along(runs)) {
    z <- runs[[k]]
    details[k] <- list(z[setdiff(names(z), "row")])
  }
  names(details) <- prospects$id
  structure(list(results = res, details = details, prospects = prospects,
                 client = client, design = design, assumptions = assumptions,
                 mc_n = mc_n), class = "gx_screen")
}

#' @export
print.gx_screen <- function(x, ...) {
  ok <- sum(x$results$status == "ok")
  cat(sprintf("<gx_screen> client '%s' (%s): %d prospects, %d evaluated ok\n",
              x$client$name, x$client$type, nrow(x$results), ok))
  invisible(x)
}
