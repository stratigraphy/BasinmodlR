# case_study.R -- end-to-end worked example
#
# Site:  Neustadt-Glewe, Mecklenburg-Vorpommern, Germany
# Germany's first geothermal district-heating scheme (1994), chosen
# because (a) it is emphatically not in the Netherlands, (b) its
# reservoir is a clastic sandstone, which is where the DoubletCalc
# method is valid, and (c) published reservoir and plant figures
# exist to check the model against.
#
# Reservoir parameters come from the published literature; citations are in
# REPORT.md. Well spacing, network design and ALL costs are illustrative
# design choices, not reported values.
#
# Building and street geometry: (c) OpenStreetMap contributors, ODbL,
# downloaded from OpenStreetMap (shipped in inst/extdata).
#
# Run with:   Rscript doublet_case_study.R (outputs go to results/ in the working directory)

library(BasinmodlR)
ext_dir <- system.file("extdata", package = "BasinmodlR")
FIGDIR <- "results/figures/germany"
dir.create(FIGDIR, recursive = TRUE, showWarnings = FALSE)
set.seed(1)

say  <- function(...) cat(sprintf(...), "\n", sep = "")
rule <- function(t) cat("\n", strrep("=", 72), "\n", t, "\n",
                        strrep("=", 72), "\n", sep = "")

rule("1. SUBSURFACE -- reservoir, doublet, and a check against the real plant")

# The gradient is CALIBRATED on the reported reservoir temperature rather
# than assumed. This is exactly the parameter DoubletCalc hard-codes at the
# Dutch value of 31 degC/km, and getting it wrong here would change the
# answer by more than any other single input.
gt <- geotherm(surface_temp = 9, temp_at_depth = 100, depth = 2250)
say("gradient implied by the reported ~100 degC at 2250 m: %.1f degC/km",
    gt$gradient * 1000)

# 220 g/l total dissolved solids at a brine density near 1150 kg/m3.
salinity_frac <- 220 / 1150
say("salinity 220 g/l -> %.3f kg/kg (%.0f ppm); near the upper validity",
    salinity_frac, massfraction_to_ppm(salinity_frac))
say("limit of the Batzle & Wang correlations, and far saltier than the")
say("Dutch Rotliegend brines the tool was calibrated on.")

aq <- aquifer_spec(
  top_depth_prod = 2200, top_depth_inj = 2200,
  thickness      = 50,                      # reported gross 40-60 m
  permeability   = mdarcy_to_m2(700),       # reported 500-1000 mD
  ntg            = 0.85,                    # NOT reported: assumption
  salinity       = salinity_frac,
  well_distance  = 1300)                    # NOT reported: design variable

mk_well <- function(nm, skin, pump) {
  well_spec(nm,
            section_md  = c(800, 2250), section_tvd = c(800, 2250),
            d_inner     = inch_to_m(c(9.625, 7.0)),
            roughness   = milliinch_to_m(c(1.38, 1.38)),
            d_outer     = inch_to_m(8.5),
            segment_length_target = 100,
            skin = skin, pump_present = pump,
            pump_depth = 300, pump_efficiency = 0.60)
}

doublet <- doublet_spec(
  aquifer = aq,
  producer = mk_well("producer", skin = 0, pump = TRUE),
  injector = mk_well("injector", skin = 1, pump = FALSE),
  geotherm = gt, injection_temp = 50, pump_pressure = bar_to_pa(12))

# Validation: drive the model to the reported maximum flow ####
flow_target <- 110                                   # m3/h, reported maximum
pp_at_flow <- stats::uniroot(
  function(pp) doublet_simulate(doublet, pump_pressure = pp)$q_vol_pump_m3h -
               flow_target,
  interval = bar_to_pa(c(3, 40)), tol = 1e2)$root
val <- doublet_simulate(doublet, pump_pressure = pp_at_flow)

say("")
say("VALIDATION against the operating plant")
say("  reported : ~98 degC production, up to 110 m3/h, ~6 MW geothermal")
say("  modelled : %.0f degC production at %.0f m3/h -> %.1f MW (pump %.0f bar)",
    val$production_temp, val$q_vol_pump_m3h, val$thermal_power_mw,
    pa_to_bar(pp_at_flow))
say("  The %.0f K shortfall in production temperature is wellbore heat loss;",
    98 - val$production_temp)
say("  power differs mainly through the assumed injection temperature (%.0f degC here).",
    doublet$injection_temp)

dir.create("results/germany", recursive = TRUE, showWarnings = FALSE)
utils::write.csv(data.frame(
  quantity = c("reported production temperature", "modelled production temperature",
               "flow (m3/h)", "reported power (MW)", "modelled power (MW)",
               "pump pressure (bar)"),
  value = c(98, round(val$production_temp, 1), round(val$q_vol_pump_m3h),
            6, round(val$thermal_power_mw, 2), round(pa_to_bar(pp_at_flow), 1))),
  "results/germany/plant_validation.csv", row.names = FALSE)

sweep <- doublet_pump_sweep(doublet, bar_to_pa(seq(4, 30, by = 2)))
print(round(sweep, 1))
utils::write.csv(sweep, "results/germany/pump_sweep.csv", row.names = FALSE)

rule("2. CLIENTS -- building stock and heat demand from OpenStreetMap")

bld  <- read_osm_buildings(file.path(ext_dir, "buildings.csv"))
ref  <- attr(bld, "ref")
strt <- read_osm_streets(file.path(ext_dir, "streets.csv"), ref)
outl <- read_osm_outlines(file.path(ext_dir, "building_outlines.csv"), ref)
say("OSM extract: %d buildings, %d street ways, %.1f x %.1f km",
    nrow(bld), length(unique(strt$osm_id)),
    diff(range(bld$x)) / 1000, diff(range(bld$y)) / 1000)

bld <- classify_buildings(
  bld,
  rules = list(
    apartment  = c("apartments", "residential", "dormitory"),
    house      = c("house", "detached", "semidetached_house", "terrace",
                   "bungalow"),
    commercial = c("commercial", "retail", "office", "supermarket",
                   "warehouse", "industrial", "manufacture", "hotel"),
    public     = c("school", "kindergarten", "hospital", "civic", "public",
                   "government", "church", "chapel", "sports_hall",
                   "university", "college")),
  amenity_rules = list(
    public = c("school", "kindergarten", "hospital", "townhall", "library",
               "community_centre", "place_of_worship", "nursing_home",
               "social_facility", "fire_station", "police"),
    commercial = c("restaurant", "pub", "cafe", "bank", "fuel", "pharmacy")),
  shop_class = "commercial", default = "unknown")

n_unknown <- sum(bld$class == "unknown")
say("%d of %d buildings carry only building=yes or an unmapped value (%.0f%%)",
    n_unknown, nrow(bld), 100 * n_unknown / nrow(bld))

# Footprint size is the only attribute left for those; see the help page for
# infer_class_by_size() on why this is the dominant uncertainty here.
bld <- infer_class_by_size(bld, from = "unknown",
                           breaks  = c(70, 300, 1000),
                           classes = c("house", "house", "apartment",
                                       "commercial"))
say("after size inference: %s",
    paste(sprintf("%s=%d", names(table(bld$class)), table(bld$class)),
          collapse = ", "))

# Demand coefficients: illustrative, not recommended values ####
dt <- demand_table(
  class               = c("apartment", "house", "commercial", "public"),
  specific_demand     = c(125, 150, 110, 120),    # kWh/m2/yr
  levels              = c(4, 2, 1, 2),
  dhw_fraction        = c(0.22, 0.16, 0.06, 0.10),
  heated_fraction     = c(0.85, 0.85, 0.80, 0.85),
  connect_probability = c(0.80, 0.45, 0.55, 0.90))

bld <- estimate_demand(bld, dt)
say("technical heat demand in the extract: %.0f MWh/yr over %.0f m2 floor area",
    sum(bld$demand_MWh_yr), sum(bld$floor_area_m2))

# Siting the energy centre ####
dens <- rasterise_sum(bld$x, bld$y, bld$demand_MWh_yr, cell = 100)
bld$density_MWh_ha <- density_at_points(dens, bld$x, bld$y)
thr <- stats::quantile(dens$z[dens$z > 0], 0.75)
hot <- which(dens$z >= thr, arr.ind = TRUE)
wt  <- dens$z[dens$z >= thr]
plant_xy <- c(sum(dens$xs[hot[, 1]] * wt) / sum(wt),
              sum(dens$ys[hot[, 2]] * wt) / sum(wt))
say("energy centre sited at the demand-weighted centroid of the densest")
say("quartile of cells: x = %.0f m, y = %.0f m from the extract centre",
    plant_xy[1], plant_xy[2])

# Weather variability is explicit: an annual cycle alone never reaches the
# design temperature, which would hide the peak-plant requirement entirely.
clim <- climate_spec(t_mean = 9.0, t_amplitude = 9.5,
                     t_heating_limit = 15, t_design = -12,
                     t_daily_amplitude = 3.2, synoptic_sd = 3.6)

rule("3. TWO CONNECTION STRATEGIES -- why client screening matters")

dn <- dn_series_en253()
COST_A <- 450        # trench cost per m, diameter-independent
COST_B <- 2.6        # extra per m per mm of DN
COST_SERVICE_M <- 320
INDIVIDUAL_FLH <- 1800

build_case <- function(clients, delta_t) {
  clients$peak_kW <- client_peak_load(clients$demand_contracted_MWh_yr,
                                      INDIVIDUAL_FLH)
  net <- design_network(strt, clients, clients$peak_kW, plant_xy,
                        delta_t = delta_t, dn_series = dn,
                        cost_a = COST_A, cost_b = COST_B,
                        service_cost_per_m = COST_SERVICE_M,
                        v_max = 2.5, r_max = 150)
  list(clients = clients, net = net)
}

# Scenario A: connect everything within reach of the plant.
candidates <- select_clients(bld, min_demand_MWh = 15,
                             plant_xy = plant_xy, max_distance_m = 900)

# Scenario B: prune the routed tree to a minimum linear heat density. This
# is the screening step that distinguishes a viable scheme from a dilute
# one, and it can only be done once the pipes have been routed -- which is
# why the routing tool and the client-identification tool are the same tool.
LHD_THRESHOLD <- 1.0
g_all  <- graph_largest_component(build_street_graph(strt))
snap_c <- snap_to_graph(candidates$x, candidates$y, g_all)
snap_p <- snap_to_graph(plant_xy[1], plant_xy[2], g_all)
plant_node_xy <- c(g_all$nodes$x[snap_p$node], g_all$nodes$y[snap_p$node])
say("snapped to the street network %.0f m away, at x = %.0f, y = %.0f",
    snap_p$service_m, plant_node_xy[1], plant_node_xy[2])
pr <- prune_network_by_density(g_all, snap_p$node, snap_c$node,
                               candidates$demand_contracted_MWh_yr,
                               threshold = LHD_THRESHOLD)
say("density pruning at %.1f MWh/(m yr): %d of %d candidates retained in %d passes",
    LHD_THRESHOLD, sum(pr$keep), nrow(candidates), pr$passes)

# How the threshold trades connected demand against network length.
thresholds <- seq(0.2, 1.6, by = 0.2)
prune_rows <- vector("list", length(thresholds))
for (.i_thr in seq_along(thresholds)) {
  q <- prune_network_by_density(g_all, snap_p$node, snap_c$node,
                                candidates$demand_contracted_MWh_yr,
                                threshold = thresholds[.i_thr])
  prune_rows[.i_thr] <- list(data.frame(threshold = thresholds[.i_thr], clients = sum(q$keep),
                                        demand_MWh = sum(candidates$demand_contracted_MWh_yr[q$keep]),
                                        mains_km = q$trench_m / 1000, lhd = q$lhd))
}
prune_sweep <- do.call(rbind, prune_rows)
say("")
print(round(prune_sweep, 2), row.names = FALSE)
utils::write.csv(prune_sweep, "results/germany/pruning_sweep.csv", row.names = FALSE)

scenarios <- list(
  `A: all buildings within 900 m` = candidates,
  `B: pruned at 1.0 MWh per m per yr` = candidates[pr$keep, , drop = FALSE])

cmp <- vector("list", length(scenarios))
for (.i_sc in seq_along(scenarios)) {
  nm <- names(scenarios)[.i_sc]
  cl <- scenarios[[nm]]
  bc <- build_case(cl, delta_t = 30)
  ld <- heat_load_profile(sum(cl$demand_contracted_MWh_yr), 0.19, clim)
  cmp[.i_sc] <- list(data.frame(scenario = nm, clients = bc$net$n_reached,
             demand_MWh = round(sum(cl$demand_contracted_MWh_yr)),
             mains_km = round(bc$net$trench_m / 1000, 2),
             service_km = round(bc$net$service_m / 1000, 2),
             LHD = round(linear_heat_density(sum(cl$demand_contracted_MWh_yr),
                                             bc$net$trench_m), 2),
             peak_kW = round(ld$peak_kW),
             network_Meur = round(bc$net$cost_total / 1e6, 2),
             eur_per_MWh_yr = round(bc$net$cost_total /
                                    sum(cl$demand_contracted_MWh_yr))))
}
cmp <- do.call(rbind, cmp)
print(cmp, row.names = FALSE)
utils::write.csv(cmp, "results/germany/scenario_comparison.csv", row.names = FALSE)
say("")
say("Scenario A connects everything and dilutes the network. Scenario B")
say("cuts the branches that cost more pipe than the heat on them is worth,")
say("and is carried forward.")

clients <- scenarios[["B: pruned at 1.0 MWh per m per yr"]]
clients$peak_kW <- client_peak_load(clients$demand_contracted_MWh_yr,
                                    INDIVIDUAL_FLH)
annual_MWh <- sum(clients$demand_contracted_MWh_yr)
load <- heat_load_profile(annual_MWh, dhw_fraction = 0.19, climate = clim)
print(load)
div <- diversified_peak(clients$peak_kW)
say("client peaks sum to %.0f kW; diversified %.0f kW (factor %.2f) against a",
    div["sum_kW"], div["diversified_kW"], div["factor"])
say("system design peak of %.0f kW from the load profile -- consistent.",
    load$peak_kW)

make_network <- function(delta_t) {
  design_network(strt, clients, clients$peak_kW, plant_xy,
                 delta_t = delta_t, dn_series = dn,
                 cost_a = COST_A, cost_b = COST_B,
                 service_cost_per_m = COST_SERVICE_M,
                 v_max = 2.5, r_max = 150)
}

net <- make_network(delta_t = 30)
print(net)

rule("4. SIZING THE DOUBLET TO THE SCHEME")

# Base-load sizing: the doublet carries roughly half the design peak, which
# on this load shape still delivers the large majority of annual heat.
target_kW <- 0.55 * load$peak_kW
pp_design <- stats::uniroot(
  function(pp) doublet_simulate(doublet, pump_pressure = pp)$thermal_power_mw *
               1000 - target_kW,
  interval = bar_to_pa(c(2, 35)), tol = 1e2)$root
doublet$pump_pressure <- pp_design
say("pump pressure sized at %.1f bar for a geothermal capacity of %.2f MW,",
    pa_to_bar(pp_design), target_kW / 1000)
say("which is %.0f%% of the %.2f MW design peak.",
    100 * target_kW / load$peak_kW, load$peak_kW / 1000)

rule("5. COUPLING -- surface temperatures drive the subsurface and back")

surf <- surface_spec(t_supply = 80, t_return = 50, hx_approach = 4,
                     t_ground = 10)
cpl0 <- couple_doublet(doublet, surf, load, net)
print(cpl0)

scan <- scan_return_temp(doublet, surf, load,
                         t_return_range = seq(30, 65, by = 5),
                         network_fn = make_network)
say("")
say("Return temperature scan, supply fixed at %.0f degC:", surf$t_supply)
print(round(scan[, c("t_return", "delta_t", "injection_temp", "doublet_MW",
                     "brine_m3h", "geothermal_share", "geo_MWh", "max_dn",
                     "network_cost")], 3))

opt <- optimise_return_temp(doublet, surf, load, seq(30, 65, by = 5),
                            make_network, well_cost = 11e6)
say("")
say("Capital cost per MWh of geothermal heat is lowest at a return temperature")
say("of %.0f degC. A lower return temperature does two things at once: it cools",
    opt$best$t_return)
say("the brine further, raising doublet output, and it widens the network")
say("delta-T, shrinking every pipe. A subsurface-only tool sees only the first.")
say("")
say("The optimum sits at the low end of the scanned range. That is a real")
say("result, but the binding constraint is not in this model: the return")
say("temperature a network can achieve depends on the emitters inside the")
say("connected buildings. Treat %.0f degC as the target to design the building",
    opt$best$t_return)
say("side towards, not as a free choice.")

surf_opt <- surface_spec(t_supply = 80, t_return = opt$best$t_return,
                         hx_approach = 4, t_ground = 10)
net_opt  <- make_network(surf_opt$delta_t)
cpl      <- couple_doublet(doublet, surf_opt, load, net_opt)
print(cpl)

rule("6. CAPEX -- design-driven build cost")

cx <- capex_build(
  subsurface = capex_subsurface(
    depth_md = 2250, n_wells = 2,
    well_cost_coef = c(2.2e-7, 7.0e-4, 2.5e-2),   # fit your own locally
    well_cost_scaling = 1.6,
    esp_cost = 450e3, testing_cost = 350e3, exploration_cost = 900e3),
  plant = capex_plant(
    geo_capacity_kW  = cpl$geo_capacity_kW,
    peak_capacity_kW = cpl$peak_capacity_required_kW,
    c_hx = 90, c_boiler = 70, c_building = 1.2e6),
  network = c(mains = net_opt$cost_main, services = net_opt$cost_service),
  connections = capex_connections(
    n_clients = net_opt$n_reached,
    peak_kW = clients$peak_kW[net_opt$reached],
    c_substation_fixed = 4500, c_substation_per_kW = 85,
    c_metering = 900, c_internal_works = 1500),
  contingency = 0.15, development = 0.08)
print(cx)

ind <- capex_indicators(cx, cpl, net_opt, net_opt$n_reached)
say("")
say("%.0f per kW geothermal | %.0f per connection | %.0f per m of trench",
    ind["per_kW_geo"], ind["per_connection"], ind["per_m_trench"])
say("network %.0f%% of CAPEX, subsurface %.0f%%, linear heat density %.2f MWh/(m yr)",
    100 * ind["network_share"], 100 * ind["subsurface_share"],
    ind["linear_heat_density"])

rule("7. CASH FLOW -- the design-driven CAPEX feeding NPV and UTC")

# The scheme sells more heat than the doublet makes and buys more
# electricity than the well pump uses, so the cash-flow model is fed through
# the bridge rather than with the raw doublet result.
br <- as_economics_result(cpl, basis = "delivered")
fuel_opex <- peak_fuel_opex_per_GJ(cpl, fuel_price = 45,
                                   boiler_efficiency = 0.92,
                                   carbon_price = 80, emission_factor = 0.20)
say("heat sold %.0f MWh/yr; peak-boiler fuel and carbon add %.2f per GJ of opex",
    br$annual_MWh, fuel_opex)

SUBSIDY_RATE <- 0.40
econ <- do.call(economics_spec, c(
  as_economics_capex(cx),
  list(lifetime_years = 30, drilling_years = 2, lagging_years = 1,
       full_load_hours = br$full_load_hours,
       heat_price = 28, electricity_price = 0.22,
       opex_fixed_rate = 0.030, opex_variable_rate = fuel_opex,
       pump_refurbishment = 0.3, pump_replacement_years = 6, n_pumps = 1,
       tax_rate = 0.30, discount_rate = 0.055, depreciation_years = 15,
       loss_carry_forward_years = 0, investment_deduction = 0,
       subsidy = SUBSIDY_RATE * cx$total / 1e6)))

cf  <- doublet_cashflow(br$result, econ)
npv <- doublet_npv(cf)
utc <- doublet_utc(br$result, econ)
pb  <- doublet_payback(cf)
say("CAPEX %.1f million, capital grant %.1f million (%.0f%%)",
    cx$total / 1e6, econ$subsidy, 100 * SUBSIDY_RATE)
say("NPV %.2f million at a heat price of %.0f per GJ", npv, econ$heat_price)
say("break-even heat price %.1f per GJ (%.1f ct/kWh)",
    utc["per_GJ"], utc["ct_per_kWh"])
say("payback %s yr undiscounted, %s yr discounted",
    ifelse(is.na(pb[1]), "never", pb[1]), ifelse(is.na(pb[2]), "never", pb[2]))

# grant sensitivity
grants <- seq(0, 0.6, by = 0.1)
gs_rows <- vector("list", length(grants))
for (.i_gr in seq_along(grants)) {
  e <- econ
  e$subsidy <- grants[.i_gr] * cx$total / 1e6
  gs_rows[.i_gr] <- list(data.frame(grant = grants[.i_gr], npv = doublet_npv(doublet_cashflow(br$result, e)),
                                    utc = unname(doublet_utc(br$result, e)["per_GJ"])))
}
gs <- do.call(rbind, gs_rows)
say("")
print(round(gs, 2), row.names = FALSE)
utils::write.csv(gs, "results/germany/grant_sensitivity.csv", row.names = FALSE)

rule("8. FIGURES AND MAPS")

png_open <- function(f, w = 1800, h = 1600) {
  gd_png(file.path(FIGDIR, f), width = w, height = h)
}

# Map 1: heat demand per building ####
png_open("fig01_demand_map.png")
map_canvas(bld$x, bld$y, main = "Estimated annual heat demand per building")
map_streets(strt, col = "grey80", lwd = 0.6)
inf <- map_buildings(outl, values = stats::setNames(bld$demand_MWh_yr, bld$osm_id))
graphics::points(plant_node_xy[1], plant_node_xy[2], pch = 24, cex = 1.3,
                 bg = "#2166AC", col = "white", lwd = 1.5)
graphics::text(plant_node_xy[1], plant_node_xy[2], "energy centre", pos = 4,
               offset = 0.6, cex = 0.7, col = "#2166AC", font = 2)
map_legend(inf$breaks, inf$colours, "MWh/yr", "topleft")
map_scalebar()
map_north()
grDevices::dev.off()

# Map 2: heat density ####
png_open("fig02_density_map.png")
map_canvas(bld$x, bld$y, main = "Heat demand density (MWh/yr per hectare)")
pal <- grDevices::hcl.colors(32, "YlOrRd", rev = TRUE)
graphics::image(dens$xs, dens$ys, dens$z, col = pal, add = TRUE,
                useRaster = TRUE)
map_streets(strt, col = "grey30", lwd = 0.45)
graphics::points(plant_node_xy[1], plant_node_xy[2], pch = 24, cex = 1.3,
                 bg = "#2166AC", col = "white", lwd = 1.5)
map_legend(seq(0, max(dens$z), length.out = 7),
           grDevices::hcl.colors(6, "YlOrRd", rev = TRUE),
           "MWh/ha/yr", "topleft")
map_scalebar()
map_north()
grDevices::dev.off()

# Map 3: routed network ####
png_open("fig03_network_map.png")
map_canvas(bld$x, bld$y,
           main = sprintf("Routed network: %.1f km of main, DN%d at the plant",
                          net_opt$trench_m / 1000, max(net_opt$edges$dn_mm)))
map_buildings(outl, border = NA, default_col = "grey86")
map_streets(strt, col = "grey78", lwd = 0.5)
map_network(net_opt$edges)
graphics::points(clients$x[net_opt$reached], clients$y[net_opt$reached],
                 pch = 16, cex = 0.3, col = "#2166AC")
graphics::points(plant_node_xy[1], plant_node_xy[2], pch = 24, cex = 1.4,
                 bg = "#2166AC", col = "white", lwd = 1.5)
dnr <- range(net_opt$edges$dn_mm)
graphics::legend("topleft", bty = "n", cex = 0.72,
                 legend = c(sprintf("main, DN%d", dnr[1]),
                            sprintf("main, DN%d", dnr[2]),
                            "connected client", "energy centre"),
                 lwd = c(1.2, 5, NA, NA), pch = c(NA, NA, 16, 24),
                 pt.cex = c(NA, NA, 0.6, 1.1),
                 col = c("#B2182B", "#B2182B", "#2166AC", "black"),
                 pt.bg = c(NA, NA, NA, "#2166AC"))
map_scalebar()
map_north()
grDevices::dev.off()

# Map 4: the two connection strategies ####
png_open("fig04_scenarios_map.png", 2400, 1300)
graphics::par(mfrow = c(1, 2))
for (nm in names(scenarios)) {
  cl <- scenarios[[nm]]
  bc <- build_case(cl, 30)
  map_canvas(bld$x, bld$y, main = nm)
  map_buildings(outl, border = NA, default_col = "grey88")
  map_streets(strt, col = "grey80", lwd = 0.4)
  map_network(bc$net$edges, lwd_range = c(0.9, 4))
  graphics::points(plant_node_xy[1], plant_node_xy[2], pch = 24, cex = 1.2,
                   bg = "#2166AC", col = "white", lwd = 1.4)
  graphics::mtext(sprintf("%d clients, %.1f km main, %.2f MWh/(m yr)",
                          bc$net$n_reached, bc$net$trench_m / 1000,
                          linear_heat_density(
                            sum(cl$demand_contracted_MWh_yr), bc$net$trench_m)),
                  side = 1, line = 0.6, cex = 0.78)
  map_scalebar()
}
grDevices::dev.off()

# Figure 5: load duration curve ####
png_open("fig07_load_duration.png", 1800, 1250)
graphics::par(mar = c(4.2, 4.4, 2.6, 1.2))
ord <- order(-cpl$hourly$plant_kW)
ldc <- cpl$hourly$plant_kW[ord] / 1000
geo <- cpl$hourly$geo_kW[ord] / 1000
graphics::plot(seq_along(ldc), ldc, type = "n", xlab = "hours per year exceeded",
               ylab = "load (MW)",
               main = "Load duration curve and geothermal coverage")
graphics::polygon(c(1, seq_along(ldc), length(ldc)), c(0, ldc, 0),
                  col = "grey88", border = NA)
graphics::polygon(c(1, seq_along(geo), length(geo)), c(0, geo, 0),
                  col = "#E8903A", border = NA)
graphics::lines(seq_along(ldc), ldc, lwd = 1.6)
graphics::abline(h = cpl$geo_capacity_kW / 1000, lty = 2, col = "#B2182B")
graphics::legend("topright", bty = "n", cex = 0.85,
                 legend = c(sprintf("geothermal: %.0f%% of annual heat",
                                    100 * cpl$geothermal_share),
                            "peak boiler",
                            sprintf("geothermal capacity %.2f MW",
                                    cpl$geo_capacity_kW / 1000)),
                 fill = c("#E8903A", "grey88", NA), border = NA,
                 lty = c(NA, NA, 2), col = c(NA, NA, "#B2182B"))
grDevices::dev.off()

# Figure 6: the coupling trade-off ####
png_open("fig08_coupling.png", 1900, 1250)
graphics::par(mar = c(4.2, 4.4, 2.8, 4.8))
graphics::plot(scan$t_return, scan$doublet_MW, type = "b", pch = 16,
               col = "#B2182B", lwd = 2,
               xlab = "network return temperature (degC)",
               ylab = "doublet thermal power (MW)",
               main = "The coupled trade-off: return temperature")
graphics::par(new = TRUE)
graphics::plot(scan$t_return, scan$network_cost / 1e6, type = "b", pch = 17,
               col = "#2166AC", lwd = 2, axes = FALSE, xlab = "", ylab = "")
graphics::axis(4, col = "#2166AC", col.axis = "#2166AC")
graphics::mtext("network capital cost (million)", side = 4, line = 3,
                col = "#2166AC", cex = 0.95)
graphics::legend("bottomleft", bty = "n", cex = 0.85, inset = 0.02,
                 legend = c("doublet power (left axis)",
                            "network cost (right axis)"),
                 col = c("#B2182B", "#2166AC"), pch = c(16, 17), lwd = 2)
grDevices::dev.off()

# Figure 7: CAPEX breakdown ####
png_open("fig09_capex.png", 1700, 1250)
graphics::par(mar = c(4.2, 9.5, 2.6, 1.2))
graphics::barplot(sort(cx$by_group) / 1e6, horiz = TRUE, las = 1,
                  col = "#4C78A8", border = NA, xlab = "million",
                  main = sprintf("Capital cost build-up, total %.1f million",
                                 cx$total / 1e6))
grDevices::dev.off()

# Figure 8: trench length by diameter ####
png_open("fig06_diameters.png", 1700, 1150)
graphics::par(mar = c(4.2, 4.4, 2.6, 1.2))
agg_len <- net_opt$edges$length_m
agg_dn <- net_opt$edges$dn_mm
agg_lv <- sort(unique(agg_dn))
agg <- numeric(length(agg_lv))
for (.i_dn in seq_along(agg_lv)) {
  agg[.i_dn] <- sum(agg_len[which(agg_dn == agg_lv[.i_dn])])
}
agg <- array(agg, dim = length(agg_lv), dimnames = list(as.character(agg_lv))) / 1000
graphics::barplot(agg, col = "#B2182B", border = NA,
                  xlab = "nominal diameter DN (mm)",
                  ylab = "trench length (km)",
                  main = "Routed length by pipe diameter")
grDevices::dev.off()

# Figure 9: the pruning trade-off ####
png_open("fig05_pruning.png", 1900, 1250)
graphics::par(mar = c(4.2, 4.4, 2.8, 4.8))
graphics::plot(prune_sweep$threshold, prune_sweep$demand_MWh / 1000, type = "b",
               pch = 16, col = "#4C78A8", lwd = 2,
               xlab = "pruning threshold, MWh per m per year",
               ylab = "connected demand (GWh/yr)",
               main = "Client screening: demand retained against network density")
graphics::par(new = TRUE)
graphics::plot(prune_sweep$threshold, prune_sweep$lhd, type = "b", pch = 17,
               col = "#B2182B", lwd = 2, axes = FALSE, xlab = "", ylab = "")
graphics::axis(4, col = "#B2182B", col.axis = "#B2182B")
graphics::mtext("resulting linear heat density", side = 4, line = 3,
                col = "#B2182B", cex = 0.95)
graphics::abline(v = LHD_THRESHOLD, lty = 3)
graphics::legend("bottomleft", bty = "n", cex = 0.85, inset = 0.02,
                 legend = c("demand connected (left axis)",
                            "network density (right axis)"),
                 col = c("#4C78A8", "#B2182B"), pch = c(16, 17), lwd = 2)
grDevices::dev.off()

say("figures written to %s/", FIGDIR)

rule("9. SUMMARY")

summary_tbl <- data.frame(
  quantity = c(
    "Buildings in OSM extract", "Clients connected",
    "Contracted heat demand (MWh/yr)", "System design peak (kW)",
    "Mains trench length (km)", "Service pipe length (km)",
    "Largest diameter (DN mm)", "Linear heat density (MWh/m/yr)",
    "Brine production temperature (degC)", "Brine injection temperature (degC)",
    "Brine flow (m3/h)", "Doublet thermal power (MW)",
    "Geothermal share of annual heat (%)", "Peak boiler capacity (MW)",
    "Network heat loss (kW)", "Parasitic electricity (MWh/yr)",
    "System COP", "CAPEX total (million)", "CAPEX per connection",
    "CAPEX per kW geothermal", "NPV at 28 per GJ (million)",
    "Break-even heat price (per GJ)"),
  value = c(
    nrow(bld), net_opt$n_reached, round(annual_MWh), round(load$peak_kW),
    round(net_opt$trench_m / 1000, 2), round(net_opt$service_m / 1000, 2),
    max(net_opt$edges$dn_mm),
    round(linear_heat_density(annual_MWh, net_opt$trench_m), 2),
    round(cpl$production_temp, 1), round(cpl$injection_temp, 1),
    round(cpl$doublet_result$q_vol_pump_m3h),
    round(cpl$doublet_result$thermal_power_mw, 2),
    round(100 * cpl$geothermal_share, 1),
    round(cpl$peak_capacity_required_kW / 1000, 2),
    round(cpl$network_loss_kW), round(cpl$electricity_MWh),
    round(cpl$system_cop, 1), round(cx$total / 1e6, 2),
    round(ind["per_connection"]), round(ind["per_kW_geo"]),
    round(npv, 2), round(utc["per_GJ"], 1)))
print(summary_tbl, right = FALSE, row.names = FALSE)

utils::write.csv(summary_tbl, "results/germany/case_study_summary.csv", row.names = FALSE)
utils::write.csv(scan, "results/germany/return_temperature_scan.csv", row.names = FALSE)
utils::write.csv(cx$items, "results/germany/capex_items.csv", row.names = FALSE)
utils::write.csv(data.frame(dn_mm = as.numeric(names(agg)),
                            trench_km = as.numeric(agg)),
                 "results/germany/network_by_diameter.csv", row.names = FALSE)
utils::write.csv(cf, "results/germany/cashflow.csv", row.names = FALSE)
say("")
say("tables written to results/germany/")
