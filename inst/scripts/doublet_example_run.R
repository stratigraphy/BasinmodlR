# example_run.R -- end-to-end demonstration and self-check
#
# Run with:  Rscript doublet_example_run.R
#
# The case below is a generic clastic reservoir with GERMAN-style inputs,
# chosen purely to show that nothing in the code assumes the Netherlands:
# a Buntsandstein-type sandstone in a basin with a 33 degC/km gradient,
# costs and tax in a user-chosen currency.

library(BasinmodlR)
ext_dir <- system.file("extdata", package = "BasinmodlR")

cat("=== 1. Brine property checks (Batzle & Wang 1992 / Grunnberg 1970) ===\n")
cat(sprintf("fresh water,  20 degC, 0.1 MPa : rho = %7.2f kg/m3  (expect ~998)\n",
            brine_density(1e5, 20, 0)))
cat(sprintf("fresh water,  20 degC, 0.1 MPa : mu  = %7.4f mPa s  (expect ~1.0)\n",
            brine_viscosity(1e5, 20, 0) * 1e3))
cat(sprintf("fresh water,  20 degC         : cp  = %7.0f J/kg/K (expect ~4180)\n",
            brine_heat_capacity(1e5, 20, 0)))
cat(sprintf("brine 14%%,    80 degC, 25 MPa : rho = %7.2f kg/m3\n",
            brine_density(2.5e7, 80, 0.14)))
cat(sprintf("brine 14%%,    80 degC         : mu  = %7.4f mPa s\n",
            brine_viscosity(2.5e7, 80, 0.14) * 1e3))
cat(sprintf("brine 14%%,    80 degC         : cp  = %7.0f J/kg/K\n",
            brine_heat_capacity(2.5e7, 80, 0.14)))

cat("\n=== 2. Deterministic base case ===\n")

gt <- geotherm(surface_temp = 9, gradient = 0.033)     # 33 degC/km
print(gt)

aq <- aquifer_spec(
  top_depth_prod = 2000, top_depth_inj = 2000,
  thickness      = 100,
  permeability   = mdarcy_to_m2(200),
  ntg            = 0.9,
  salinity       = ppm_to_massfraction(140000),
  well_distance  = 1500
)

mk_well <- function(name, skin, pump) {
  well_spec(
    name        = name,
    section_md  = c(600, 2050),           # 2 completion sections
    section_tvd = c(600, 2050),           # vertical wells
    d_inner     = inch_to_m(c(9.625, 7.0)),
    roughness   = milliinch_to_m(c(1.38, 1.38)),
    d_outer     = inch_to_m(8.5),
    segment_length_target = 100,
    skin        = skin,
    pump_present = pump, pump_depth = 500, pump_efficiency = 0.6
  )
}
prod <- mk_well("producer", skin =  2.0, pump = TRUE)
inj  <- mk_well("injector", skin =  0.5, pump = FALSE)
print(prod)

d <- doublet_spec(aq, prod, inj, gt,
                  injection_temp = 35,
                  pump_pressure  = bar_to_pa(20))

res <- doublet_simulate(d)
print(res)

cat("\nPressure / temperature around the loop:\n")
print(round(data.frame(bar = res$loop_pressure_bar,
                       degC = res$loop_temperature), 2))

cat("\nSanity checks:\n")
stopifnot(res$converged)
cat(sprintf("  aquifer T at mid-depth  : %.1f degC (analytic %.1f)\n",
            res$aquifer_temp, 9 + 0.033 * 2050))
cat(sprintf("  loop residual           : %.2e bar (should be ~0)\n",
            res$loop_pressure_bar[7]))
cat(sprintf("  power recomputed by hand: %.3f MW vs %.3f MW\n",
            res$q_mass * res$heat_capacity * res$delta_t / 1e6,
            res$thermal_power_mw))

cat("\n=== 3. Pump pressure sweep and COP targeting ===\n")
sw <- doublet_pump_sweep(d, bar_to_pa(seq(5, 40, by = 5)))
print(round(sw, 2))
res15 <- doublet_match_cop(d, cop_target = 20,
                           p_min = bar_to_pa(2), p_max = bar_to_pa(60))
cat(sprintf("COP = 20 reached at %.1f bar -> %.2f MW, %.0f m3/h\n",
            pa_to_bar(res15$doublet$pump_pressure),
            res15$thermal_power_mw, res15$q_vol_pump_m3h))

cat("\n=== 4. Economics (all parameters user-supplied) ===\n")
econ <- economics_spec(
  lifetime_years        = 30,
  drilling_years        = 2,
  lagging_years         = 0,
  full_load_hours       = 6000,
  heat_price            = 12,        # per GJ
  electricity_price     = 0.10,      # per kWh
  capex_wells           = 2 * well_cost_polynomial(2050,
                              coef = c(2.2e-7, 7.0e-4, 2.5e-2), scaling = 1.5),
  capex_heat_exchanger  = 0.5,
  capex_pumps           = 0.5, n_pumps = 1,
  capex_other           = 1.0,
  opex_fixed_rate       = 0.05,
  opex_variable_rate    = 0.0,
  pump_refurbishment    = 0.25, pump_replacement_years = 5,
  tax_rate              = 0.25,
  discount_rate         = 0.07,
  depreciation_years    = 10,
  loss_carry_forward_years = 0,
  investment_deduction  = 0.0,
  subsidy               = 0
)

ev <- doublet_evaluate(d, econ)
cat(sprintf("CAPEX total   : %.2f million\n",
            econ$capex_wells + econ$capex_heat_exchanger +
            econ$capex_pumps + econ$capex_other))
cat(sprintf("Annual heat   : %.1f TJ/yr\n",
            unname(annual_heat(ev$result$thermal_power_mw, 6000)["TJ"])))
cat(sprintf("NPV           : %.2f million\n", ev$npv))
cat(sprintf("UTC           : %.2f per GJ  (%.2f ct/kWh)\n",
            ev$utc["per_GJ"], ev$utc["ct_per_kWh"]))
cat(sprintf("Payback       : %.0f yr undiscounted, %.0f yr discounted\n",
            ev$payback["undiscounted"], ev$payback["discounted"]))
cat("\nFirst 8 years of the cash flow:\n")
print(round(ev$cashflow[1:8, c("year", "heat_GJ", "revenue", "capex", "opex",
                               "tax", "net_cash_flow", "discounted_cumulative")], 3))

cat("\nSelf-check: NPV must vanish when heat is sold at the UTC.\n")
econ0 <- econ
econ0$heat_price <- unname(ev$utc["per_GJ"])
cat(sprintf("  NPV at heat price = UTC : %.4f million (expect ~0)\n",
            doublet_npv(doublet_cashflow(ev$result, econ0))))

cat("\n=== 5. Distribution checks ===\n")
u <- uncertain(median = 200, p90 = 120, p10 = 450)
print(u)
cat(sprintf("  q(0.10) = %.1f (expect 120), q(0.50) = %.1f (200), q(0.90) = %.1f (450)\n",
            qtri_split(0.10, u$a, u$b, u$c), qtri_split(0.50, u$a, u$b, u$c),
            qtri_split(0.90, u$a, u$b, u$c)))
cat(sprintf("  CDF(median) = %.3f (expect 0.5); integral of pdf = %.4f (expect 1)\n",
            ptri_split(u$b, u$a, u$b, u$c),
            stats::integrate(dtri_split, u$a, u$c, a = u$a, b = u$b, c = u$c)$value))
u2 <- uncertain(median = 100, minus_sd = 80, plus_sd = 125)
cat(sprintf("  +/-1sd input -> q(0.1587) = %.1f (expect 80), q(0.8413) = %.1f (125)\n",
            qtri_split(0.1587, u2$a, u2$b, u2$c),
            qtri_split(0.8413, u2$a, u2$b, u2$c)))
s <- sample_uncertain(u, 20000)
cat(sprintf("  stratified sample: mean %.1f (analytic %.1f), median %.1f\n",
            mean(s), mean_tri_split(u$a, u$b, u$c), stats::median(s)))

cat("\n=== 6. Monte Carlo ===\n")
set.seed(42)
t0 <- Sys.time()
mc <- doublet_monte_carlo(
  d, n = 60,
  permeability = uncertain(mdarcy_to_m2(200),
                           p90 = mdarcy_to_m2(120), p10 = mdarcy_to_m2(450)),
  thickness    = uncertain(100, minus_sd = 80, plus_sd = 125),
  ntg          = uncertain(0.9, min = 0.7, max = 1.0),
  econ = econ, seed = 42)
cat(sprintf("  %d/%d realisations, %.1f s\n", mc$n_ok, mc$n_requested,
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
print(round(summary(mc)[c("transmissivity_Dm", "flow_m3h", "power_MW",
                          "cop", "npv", "utc_per_GJ"), ], 2))
cat(sprintf("\n  P(power > 5 MW)   = %.2f\n", prob_exceeds(mc, "power_MW", 5)))
cat(sprintf("  P(NPV  > 0)       = %.2f\n", prob_exceeds(mc, "npv", 0)))

cat("\nAll checks completed.\n")
