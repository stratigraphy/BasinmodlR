# Regression checks of the doublet engine (from the stand-alone test scripts of geothermdoublet)

ok <- function(label, condition) {
  testthat::expect_true(isTRUE(condition), label = label)
}
near <- function(a, b, tol = 1e-6) isTRUE(abs(a - b) <= tol * max(1, abs(b)))

test_that("doublet engine: units, brine, wells, doublet, economics, Monte Carlo", {
  # Units
  ok("bar/Pa round trip",        near(pa_to_bar(bar_to_pa(37)), 37))
  ok("inch to metre",            near(inch_to_m(1), 0.0254))
  ok("darcy convention",         near(m2_to_darcy(darcy_to_m2(1)), 1))
  ok("ppm to mass fraction",     near(ppm_to_massfraction(140000), 0.14))
  ok("transmissivity product",   near(transmissivity(2, 100, 0.9), 180))

  # Brine properties
  ok("fresh water density ~998",   abs(brine_density(1e5, 20, 0) - 998) < 3)
  ok("fresh water viscosity ~1cP", abs(brine_viscosity(1e5, 20, 0) * 1e3 - 1) < 0.05)
  ok("fresh water cp ~4180",       abs(brine_heat_capacity(1e5, 20, 0) - 4180) < 30)
  ok("brine denser than fresh",    brine_density(2.5e7, 80, 0.14) >
                                   brine_density(2.5e7, 80, 0))
  ok("viscosity falls with T",     brine_viscosity(1e5, 90, 0.1) <
                                   brine_viscosity(1e5, 30, 0.1))
  ok("cp falls with salinity",     brine_heat_capacity(1e5, 80, 0.2) <
                                   brine_heat_capacity(1e5, 80, 0))
  ok("density rises with P",       brine_density(5e7, 60, 0.05) >
                                   brine_density(1e6, 60, 0.05))
  ok("inputs are clamped",         is.finite(brine_density(-5, -20, -1)))

  # Geotherm
  gt <- geotherm(surface_temp = 10, gradient = 0.031)
  ok("linear geotherm",        near(temperature_at(gt, 2000), 72))
  gt2 <- geotherm(surface_temp = 10, temp_at_depth = 72, depth = 2000)
  ok("gradient back-calculated", near(gt2$gradient, 0.031))
  ok("no default gradient",
     inherits(try(geotherm(10), silent = TRUE), "try-error"))

  # Hydraulics
  ok("gravity term sign (downwards gains pressure)", dp_gravity(-100, 1000) > 0)
  ok("friction factor in range",
     {
       f <- friction_factor(3e5, 1e-4)
       f > 0.01 && f < 0.05
     })
  ok("friction rises with roughness",
     friction_factor(3e5, 1e-3) > friction_factor(3e5, 1e-5))
  ok("friction opposes flow",
     dp_friction(50, 100, 1000, 5e-4, 0.178, 3.5e-5) < 0)
  ok("friction symmetric in direction",
     near(dp_friction(50, 100, 1000, 5e-4, 0.178, 3.5e-5),
          -dp_friction(-50, 100, 1000, 5e-4, 0.178, 3.5e-5)))
  ok("aquifer dp rises with skin",
     dp_well_aquifer(0.05, 1.8e-11, 1500, 0.1, 5e-4, 5) >
     dp_well_aquifer(0.05, 1.8e-11, 1500, 0.1, 5e-4, 0))
  ok("aquifer dp inverse in kH",
     near(dp_well_aquifer(0.05, 2e-11, 1500, 0.1, 5e-4, 0) * 2,
          dp_well_aquifer(0.05, 1e-11, 1500, 0.1, 5e-4, 0)))
  ok("negative skin helps", dp_well_aquifer(0.05, 1.8e-11, 1500, 0.1, 5e-4, -2) <
                            dp_well_aquifer(0.05, 1.8e-11, 1500, 0.1, 5e-4, 0))
  ok("producer loses heat to cooler rock",
     wellbore_heat_loss(80, 40, 0.2) > 0)
  ok("injector gains heat from warmer rock",
     wellbore_heat_loss(40, 80, 0.2) < 0)

  # Well geometry
  w <- well_spec("p", c(600, 2050), c(600, 2050), inch_to_m(c(9.625, 7)),
                 milliinch_to_m(c(1.38, 1.38)), inch_to_m(8.5), 100, 2,
                 TRUE, 500, 0.6)
  ok("segment count",       w$n_segments == 20)
  ok("node count",          w$n_nodes == 21)
  ok("vertical well: z = -MD", near(w$z_node[w$n_nodes], -2050, 1e-9))
  ok("pump located near 500 m",
     abs(-w$z_node[w$pump_segment] - 500) <= w$segment_length)
  dev <- well_spec("d", c(600, 2400), c(600, 2050), inch_to_m(c(9.625, 7)),
                   milliinch_to_m(c(1.38, 1.38)), inch_to_m(8.5), 100, 0)
  ok("deviated well: TVD < MD", dev$total_tvd < dev$total_md)
  ok("deviated well reaches target TVD",
     abs(-dev$z_node[dev$n_nodes] - 2050) < 10)
  sh <- well_spec("s", c(600, 2050), c(600, 2050), inch_to_m(c(9.625, 7)),
                  milliinch_to_m(c(1.38, 1.38)), inch_to_m(8.5), 100, 0,
                  depth_shift = 100)
  ok("positive depth_shift lengthens the well",
     near(sh$total_tvd, w$total_tvd + 100, 1e-6))
  sh2 <- well_spec("s", c(600, 2050), c(600, 2050), inch_to_m(c(9.625, 7)),
                   milliinch_to_m(c(1.38, 1.38)), inch_to_m(8.5), 100, 0,
                   depth_shift = -150)
  ok("negative depth_shift shortens the well",
     near(sh2$total_tvd, w$total_tvd - 150, 1e-6))

  # Doublet
  mkw <- function(nm, skin, pump) {
    well_spec(nm, c(600, 2050), c(600, 2050), inch_to_m(c(9.625, 7)),
              milliinch_to_m(c(1.38, 1.38)), inch_to_m(8.5), 100, skin,
              pump, 500, 0.6)
  }
  aq <- aquifer_spec(2000, 2000, 100, mdarcy_to_m2(200), 0.9,
                     ppm_to_massfraction(140000), 1500)
  d  <- doublet_spec(aq, mkw("prod", 2, TRUE), mkw("inj", 0.5, FALSE),
                     geotherm(9, 0.033), injection_temp = 35,
                     pump_pressure = bar_to_pa(20))
  r  <- doublet_simulate(d)

  ok("converged",                   isTRUE(r$converged))
  ok("loop residual ~ 0 Pa",        abs(bar_to_pa(r$loop_pressure_bar[7])) < 10)
  ok("aquifer temperature exact",   near(r$aquifer_temp, 9 + 0.033 * 2050, 1e-9))
  ok("production T below aquifer T", r$production_temp < r$aquifer_temp)
  ok("wellbore heat loss is small",  r$aquifer_temp - r$production_temp < 10)
  ok("P = Qm cp dT identity",
     near(r$thermal_power_mw, r$q_mass * r$heat_capacity * r$delta_t / 1e6, 1e-9))
  ok("COP identity",
     near(r$cop, r$thermal_power / r$pump_power_gross, 1e-9))
  ok("positive mass rate",          r$q_mass > 0)
  ok("drawdown positive at producer", r$drawdown_prod > 0)
  ok("plausible power",             r$thermal_power_mw > 0.5 &&
                                    r$thermal_power_mw < 50)

  r2 <- doublet_simulate(d, pump_pressure = bar_to_pa(40))
  ok("more pump pressure, more flow",  r2$q_mass > r$q_mass)
  ok("more pump pressure, lower COP",  r2$cop < r$cop)

  d_hot <- d
  d_hot$geotherm <- geotherm(9, 0.045)
  ok("hotter basin, more power",
     doublet_simulate(d_hot)$thermal_power_mw > r$thermal_power_mw)

  aq_k <- aq
  aq_k$permeability <- mdarcy_to_m2(400)
  d_k  <- d
  d_k$aquifer <- aq_k
  ok("better reservoir, more flow", doublet_simulate(d_k)$q_mass > r$q_mass)

  aq_s <- aq
  aq_s$thickness <- 100
  d_s <- d
  d_s$producer <- mkw("prod", 10, TRUE)
  ok("heavier skin, less flow", doublet_simulate(d_s)$q_mass < r$q_mass)

  # Discretisation independence
  mkw50 <- function(nm, skin, pump) {
    well_spec(nm, c(600, 2050), c(600, 2050), inch_to_m(c(9.625, 7)),
              milliinch_to_m(c(1.38, 1.38)), inch_to_m(8.5), 50, skin,
              pump, 500, 0.6)
  }
  d50 <- doublet_spec(aq, mkw50("prod", 2, TRUE), mkw50("inj", 0.5, FALSE),
                      geotherm(9, 0.033), 35, bar_to_pa(20))
  r50 <- doublet_simulate(d50)
  ok("power within 2% at half the segment length",
     abs(r50$thermal_power_mw - r$thermal_power_mw) / r$thermal_power_mw < 0.02)

  # Split triangular distribution
  u <- uncertain(median = 200, p90 = 120, p10 = 450)
  ok("median recovered",   near(qtri_split(0.5, u$a, u$b, u$c), 200))
  ok("P90 recovered",      near(qtri_split(0.1, u$a, u$b, u$c), 120, 1e-6))
  ok("P10 recovered",      near(qtri_split(0.9, u$a, u$b, u$c), 450, 1e-6))
  ok("CDF at median = 0.5", near(ptri_split(u$b, u$a, u$b, u$c), 0.5))
  ok("density integrates to 1 (each branch to 0.5)",
     {
       lo <- stats::integrate(dtri_split, u$a, u$b, a = u$a, b = u$b, c = u$c)$value
       hi <- stats::integrate(dtri_split, u$b, u$c, a = u$a, b = u$b, c = u$c)$value
       near(lo, 0.5, 1e-6) && near(hi, 0.5, 1e-6)
     })
  ok("CDF is the inverse of the quantile function",
     near(ptri_split(qtri_split(0.37, u$a, u$b, u$c), u$a, u$b, u$c), 0.37))
  u2 <- uncertain(median = 100, minus_sd = 80, plus_sd = 125)
  ok("-1sd maps to the 15.87% quantile",
     near(qtri_split(0.1587, u2$a, u2$b, u2$c), 80, 1e-6))
  ok("+1sd maps to the 84.13% quantile",
     near(qtri_split(0.8413, u2$a, u2$b, u2$c), 125, 1e-6))
  ok("explicit min/max accepted", {
    u3 <- uncertain(0.9, min = 0.7, max = 1.0)
    near(u3$a, 0.7) && near(u3$c, 1.0)
  })
  ok("inconsistent bounds rejected",
     inherits(try(uncertain(100, min = 200, max = 300), silent = TRUE),
              "try-error"))

  set.seed(1)
  s <- sample_uncertain(u, 40000)
  ok("stratified sample matches the analytic mean",
     abs(mean(s) - mean_tri_split(u$a, u$b, u$c)) < 2)
  ok("stratified sample matches the analytic sd",
     abs(stats::sd(s) - sd_tri_split(u$a, u$b, u$c)) < 6)
  ok("sample median matches the input median", abs(stats::median(s) - 200) < 3)
  ok("sample stays inside the support", min(s) >= u$a && max(s) <= u$c)

  # Economics
  econ <- economics_spec(lifetime_years = 30, drilling_years = 2,
                         lagging_years = 0, full_load_hours = 6000,
                         heat_price = 12, electricity_price = 0.10,
                         capex_wells = 7.15, capex_heat_exchanger = 0.5,
                         capex_pumps = 0.5, capex_other = 1.0,
                         opex_fixed_rate = 0.05, opex_variable_rate = 0,
                         pump_refurbishment = 0.25, pump_replacement_years = 5,
                         tax_rate = 0.25, discount_rate = 0.07,
                         depreciation_years = 10,
                         loss_carry_forward_years = 0)
  cf <- doublet_cashflow(r, econ)

  ok("heat only after first heat year",
     all(cf$heat_GJ[cf$year < 2] == 0) && all(cf$heat_GJ[cf$year >= 2] > 0))
  ok("capex fully allocated",
     near(sum(cf$capex), 7.15 + 0.5 + 0.5 + 1.0))
  ok("depreciation totals capex",
     near(sum(cf$depreciation), 7.15 + 0.5 + 0.5 + 1.0))
  ok("annual heat identity",
     near(cf$heat_GJ[cf$year == 5], r$thermal_power_mw * 6000 * 3.6))
  ok("discount factor correct",
     near(cf$discount_factor[cf$year == 10], 1 / 1.07^10))
  ok("NPV equals the sum of discounted flows",
     near(doublet_npv(cf), sum(cf$discounted_cash_flow)))
  ok("pump replacements scheduled every 5 years",
     sum(cf$opex_refurbishment > 0) == length(seq(7, 31, by = 5)))

  utc <- doublet_utc(r, econ)
  econ_be <- econ
  econ_be$heat_price <- unname(utc["per_GJ"])
  ok("NPV vanishes at the break-even price",
     abs(doublet_npv(doublet_cashflow(r, econ_be))) < 1e-6)
  ok("UTC unit conversions", near(unname(utc["per_MWh"]), unname(utc["per_GJ"]) * 3.6) &&
                             near(unname(utc["ct_per_kWh"]), unname(utc["per_GJ"]) * 0.36))
  ok("higher heat price gives higher NPV",
     {
       e2 <- econ
       e2$heat_price <- 24
       doublet_npv(doublet_cashflow(r, e2)) > doublet_npv(cf)
     })
  ok("higher discount rate gives lower NPV",
     {
       e3 <- econ
       e3$discount_rate <- 0.12
       doublet_npv(doublet_cashflow(r, e3)) < doublet_npv(cf)
     })
  ok("subsidy raises NPV",
     {
       e4 <- econ
       e4$subsidy <- 2
       doublet_npv(doublet_cashflow(r, e4)) > doublet_npv(cf)
     })
  ok("annual_heat conversions",
     {
       h <- annual_heat(1, 8760)
       near(unname(h["MWh"]), 8760) && near(unname(h["GJ"]), 8760 * 3.6)
     })
  ok("well cost polynomial evaluates",
     near(well_cost_polynomial(1000, c(1, 2, 3), 2), 2 * (1e6 + 2000 + 3)))
  ok("well cost coefficients are mandatory",
     inherits(try(well_cost_polynomial(1000), silent = TRUE), "try-error"))

  # Monte Carlo
  mc <- doublet_monte_carlo(d, n = 25,
                            permeability = uncertain(mdarcy_to_m2(200),
                                                     p90 = mdarcy_to_m2(120),
                                                     p10 = mdarcy_to_m2(450)),
                            econ = econ, seed = 7)
  ok("all realisations converged", mc$n_ok == mc$n_requested)
  ok("outputs vary",               stats::sd(mc$realisations$power_MW) > 0)
  ok("summary has P90/P50/P10",
     all(c("P90", "P50", "P10") %in% colnames(summary(mc))))
  ok("P90 <= P50 <= P10 for power",
     {
       q <- summary(mc)["power_MW", ]
       q[["P90"]] <= q[["P50"]] &&
                                       q[["P50"]] <= q[["P10"]]
     })
  ok("exceedance probability in [0,1]",
     {
       p <- prob_exceeds(mc, "power_MW", 2)
       p >= 0 && p <= 1
     })
  ok("exceedance curve is monotone",
     {
       ec <- exceedance_curve(mc, "power_MW")
       all(diff(ec$value) <= 0)
     })
  ok("reproducible with a seed",
     {
       a <- doublet_monte_carlo(d, 8, thickness = uncertain(100, min = 80, max = 130), seed = 99)
       b <- doublet_monte_carlo(d, 8, thickness = uncertain(100, min = 80, max = 130), seed = 99)
       near(sum(a$realisations$power_MW), sum(b$realisations$power_MW))
     })
})
