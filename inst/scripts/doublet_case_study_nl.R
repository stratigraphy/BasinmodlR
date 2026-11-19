# case_study_nl.R -- worked example in the Netherlands
#
# Site:  Den Haag Zuid-West, around the Haagse Aardwarmte Leyweg (HAL)
# geothermal plant. Doublet drilled in 2010 into the Delft
# Sandstone at about 2 km; supplying the Eneco heat network since
# late 2021. Published: formation water ~75 degC, 7 MWth, 1,068
# connections / 2,468 dwelling equivalents and ~58 TJ/yr demand in
# the supply area. Producer bottom under the Zuiderpark, injector
# bottom under the Kerketuinen business park; vertical to 800 m,
# then deviated.
#
# Subsurface:  ThermoGIS -- the v3.0 grids (NetCDF, read in base R) AND
# the live ThermoGIS web service (the "webmaps").
# Surface:     OpenStreetMap with the Dutch BAG building register.
#
# Salinity, pump-pressure limit, network design and ALL costs are
# illustrative assumptions. Published figures are cited in the report.
#
# Run with:   Rscript doublet_case_study_nl.R (outputs go to results/ in the working directory)

library(BasinmodlR)
ext_dir <- system.file("extdata", package = "BasinmodlR")

# Point these at your own data to rerun elsewhere ####
# e.g. THERMOGIS_DIR <- "D:/geothermal/thermogis_webmaps_TNO_RD_new"
THERMOGIS_DIR <- file.path(ext_dir, "thermogis")
OSM_DIR       <- file.path(ext_dir, "denhaag")
AQUIFER       <- "SLDN_STACKED"
LIVE_CACHE    <- file.path(ext_dir, "thermogis", "live_service_HAL.csv")

OUT <- "results/netherlands"
FIG <- "results/figures/netherlands"
QGIS <- "results/netherlands/qgis"
for (d in c(OUT, FIG, QGIS)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
set.seed(1)
say  <- function(...) cat(sprintf(...), "\n", sep = "")
rule <- function(t) cat("\n", strrep("=", 72), "\n", t, "\n",
                        strrep("=", 72), "\n", sep = "")
png_open <- function(f, w = 1800, h = 1600) gd_png(file.path(FIG, f), w, h)

rule("1. SITE GEOMETRY -- from real places to RD New")

site <- data.frame(
  what = c("plant (Leyweg)", "producer bottom (Zuiderpark)",
           "injector bottom (Kerketuinen)"),
  lat = c(52.0482961, 52.0550000, 52.0500281),       # OSM Nominatim
  lon = c(4.2766821, 4.2866448, 4.2554279))
rd <- wgs84_to_rd(site$lat, site$lon)
site$rd_x <- rd$x
site$rd_y <- rd$y
print(transform(site, rd_x = round(rd_x), rd_y = round(rd_y)), row.names = FALSE)
spacing <- sqrt(diff(site$rd_x[2:3])^2 + diff(site$rd_y[2:3])^2)
off_p <- sqrt((site$rd_x[2] - site$rd_x[1])^2 + (site$rd_y[2] - site$rd_y[1])^2)
off_i <- sqrt((site$rd_x[3] - site$rd_x[1])^2 + (site$rd_y[3] - site$rd_y[1])^2)
say("well spacing at reservoir level %.0f m; step-out producer %.0f m, injector %.0f m",
    spacing, off_p, off_i)

rule("2. SUBSURFACE -- three readings of the same rock")

tg  <- read_thermogis_aquifer(THERMOGIS_DIR, AQUIFER)
v_p <- thermogis_at(tg, site$rd_x[2], site$rd_y[2])
v_i <- thermogis_at(tg, site$rd_x[3], site$rd_y[3])

# The live web service, cached so the script also runs offline.
key <- c(depth = "depth [m]", thickness_p50 = "thickness P50 [m]",
         permeability_p50 = "permeability P50 [mD]",
         net_to_gross = "net to gross [-]", porosity = "porosity [%]",
         temperature = "temperature [C]", flow_rate_p50 = "flow rate P50 [m3/h]",
         power_p50 = "power P50 [MW]")
live <- tryCatch(thermogis_identify(AQUIFER, site$rd_x[2], site$rd_y[2]),
                 error = function(e) NULL)
if (!is.null(live)) {
  lv <- stats::setNames(unname(live[key]), names(key))
  utils::write.csv(data.frame(property = names(lv), value = lv),
                   LIVE_CACHE, row.names = FALSE)
  say("live ThermoGIS service queried (cached to %s)", LIVE_CACHE)
} else if (file.exists(LIVE_CACHE)) {
  cc <- utils::read.csv(LIVE_CACHE)
  lv <- stats::setNames(cc$value, cc$property)
  say("offline: using cached service values from %s", LIVE_CACHE)
} else {
  lv <- NULL
}

show <- names(key)
cmpv <- data.frame(property = show,
                   v3_download_producer = round(unlist(v_p[show]), 2),
                   v3_download_injector = round(unlist(v_i[show]), 2))
if (!is.null(lv)) {
  cmpv$webmap_service_producer <- round(lv[show], 2)
}
print(cmpv, row.names = FALSE)
utils::write.csv(cmpv, file.path(OUT, "thermogis_at_site.csv"), row.names = FALSE)

SALINITY <- 0.10                # best ThermoGIS match is ~0.08 (validation)
tvd <- v_p$depth + v_p$thickness_p50 / 2
T_MEASURED <- 76                # HAL: formation water ~75-76 degC
gt_hal <- geotherm(10.5, temp_at_depth = T_MEASURED, depth = tvd)
gt_tg  <- geotherm(10.5, temp_at_depth = v_p$temperature, depth = tvd)
say("")
say("temperature at mid-aquifer (%.0f m): ThermoGIS %.1f degC, measured ~%d degC",
    tvd, v_p$temperature, T_MEASURED)
say("-> geotherm %.1f degC/km (ThermoGIS) vs %.1f degC/km (calibrated to HAL);",
    gt_tg$gradient * 1000, gt_hal$gradient * 1000)
say("   the measured value is used for every design case below.")

mk_well <- function(nm, step_out, skin, pump) {
  md2 <- 800 + sqrt((tvd - 800)^2 + step_out^2)    # vertical to 800 m, then deviated
  well_spec(nm, section_md = c(800, md2), section_tvd = c(800, tvd),
            d_inner = inch_to_m(c(9.625, 7)),
            roughness = milliinch_to_m(c(1.38, 1.38)),
            d_outer = inch_to_m(8.5), segment_length_target = 100,
            skin = skin, pump_present = pump, pump_depth = 500,
            pump_efficiency = 0.60)
}
make_doublet <- function(perm_mD, ntg, gt = gt_hal) {
  aq <- aquifer_spec(v_p$depth, v_p$depth, v_p$thickness_p50,
                     mdarcy_to_m2(perm_mD), ntg, SALINITY, spacing)
  doublet_spec(aq, mk_well("producer", off_p, -1, TRUE),
               mk_well("injector", off_i, -1, FALSE), gt,
               injection_temp = 44, pump_pressure = bar_to_pa(15))
}

# Three readings of the permeability at this location:
cases <- data.frame(
  case = c("low: ThermoGIS v3.0 download", "central: ThermoGIS webmap service",
           "high: well-test lower bound"),
  perm_mD = c(v_p$permeability_p50,
              if (is.null(lv)) { v_p$permeability_p50 } else { lv[["permeability_p50"]] },
              1000),
  ntg = c(v_p$net_to_gross,
          if (is.null(lv)) { v_p$net_to_gross } else { lv[["net_to_gross"]] },
          v_p$net_to_gross),
  source = c("v3.0 grid cell", "ArcGIS REST identify",
             "Willems et al. 2020: active Delft Sst doublets > 1000 mD"),
  stringsAsFactors = FALSE)
cases$kh_Dm <- cases$perm_mD * v_p$thickness_p50 * cases$ntg / 1000

P_MAX_BAR <- 35                 # pump-pressure limit: a design choice
T_RETURN  <- 40                 # 1960s stock with radiators
cases$MW_at_limit <- NA_real_
cases$bar_for_7MW <- NA_real_
for (.i_case in seq_len(nrow(cases))) {
  d <- make_doublet(cases$perm_mD[.i_case], cases$ntg[.i_case])
  d$injection_temp <- T_RETURN + 4
  cases$MW_at_limit[.i_case] <- doublet_simulate(d, pump_pressure = bar_to_pa(P_MAX_BAR))$thermal_power_mw
}
for (.i_case in seq_len(nrow(cases))) {
  d <- make_doublet(cases$perm_mD[.i_case], cases$ntg[.i_case])
  d$injection_temp <- T_RETURN + 4
  f <- function(p) doublet_simulate(d, pump_pressure = p)$thermal_power_mw - 7
  if (f(bar_to_pa(150)) >= 0) {
    cases$bar_for_7MW[.i_case] <- pa_to_bar(stats::uniroot(f, bar_to_pa(c(0.5, 150)), tol = 1e3)$root)
  }
}
say("")
print(transform(cases[, c("case", "perm_mD", "ntg", "kh_Dm", "MW_at_limit",
                          "bar_for_7MW")],
                perm_mD = round(perm_mD), ntg = round(ntg, 2),
                kh_Dm = round(kh_Dm, 1), MW_at_limit = round(MW_at_limit, 2),
                bar_for_7MW = round(bar_for_7MW, 1)), row.names = FALSE)
utils::write.csv(cases, file.path(OUT, "reservoir_cases.csv"), row.names = FALSE)
say("HAL is rated 7 MWth. Pump pressure to reach that: %.0f bar (low),",
    cases$bar_for_7MW[1])
say("%.0f bar (central), %.0f bar (high).", cases$bar_for_7MW[2],
    cases$bar_for_7MW[3])

sweep <- data.frame(pump_pressure_bar = seq(5, 50, by = 5))
for (i in seq_len(nrow(cases))) {
  d <- make_doublet(cases$perm_mD[i], cases$ntg[i])
  d$injection_temp <- T_RETURN + 4
  sweep[[paste0("MW_", c("low", "central", "high")[i])]] <-
    doublet_pump_sweep(d, bar_to_pa(sweep$pump_pressure_bar))$power_mw
}
d_tg <- make_doublet(cases$perm_mD[2], cases$ntg[2], gt_tg)
d_tg$injection_temp <- T_RETURN + 4
sweep$MW_central_thermogis_T <-
  doublet_pump_sweep(d_tg, bar_to_pa(sweep$pump_pressure_bar))$power_mw
print(round(sweep, 2), row.names = FALSE)
utils::write.csv(sweep, file.path(OUT, "pump_sweep.csv"), row.names = FALSE)

rule("3. CLIENTS -- the BAG-backed building stock")

bld  <- read_osm_buildings(file.path(OSM_DIR, "buildings.csv"))
ref  <- attr(bld, "ref")
strt <- read_osm_streets(file.path(OSM_DIR, "streets.csv"), ref)
outl <- read_osm_outlines(file.path(OSM_DIR, "building_outlines.csv"), ref)
say("OSM extract: %d buildings, %d street ways, %.1f x %.1f km",
    nrow(bld), length(unique(strt$osm_id)),
    diff(range(bld$x)) / 1000, diff(range(bld$y)) / 1000)

bld <- classify_buildings(
  bld,
  rules = list(
    house = c("house", "terrace", "detached", "semidetached_house", "bungalow"),
    apartment = c("apartments", "residential", "dormitory"),
    commercial = c("commercial", "retail", "office", "industrial",
                   "warehouse", "supermarket", "hotel", "manufacture"),
    public = c("school", "kindergarten", "hospital", "church", "civic",
               "public", "government", "sports_hall", "college", "university")),
  amenity_rules = list(public = c("school", "kindergarten", "hospital",
                                  "community_centre", "place_of_worship",
                                  "library", "townhall", "nursing_home")),
  shop_class = "commercial", default = "unknown",
  exclude = c("houseboat", "garage", "garages", "shed", "roof", "carport",
              "hut", "container", "construction", "transformer_tower"))
n_unk <- sum(bld$class == "unknown")
say("untyped buildings: %d of %d (%.0f%%) -- against 96%% in the German extract",
    n_unk, nrow(bld), 100 * n_unk / nrow(bld))
bld <- infer_class_by_size(bld, "unknown", breaks = c(150, 600),
                           classes = c("house", "apartment", "commercial"))

# ILLUSTRATIVE coefficients, referenced to the 1945-1974 stock
dt <- demand_table(
  class = c("house", "apartment", "commercial", "public"),
  specific_demand = c(125, 105, 95, 110), levels = c(2, 4, 1, 2),
  dhw_fraction = c(0.18, 0.22, 0.06, 0.10),
  heated_fraction = c(0.85, 0.85, 0.80, 0.85),
  connect_probability = c(0.40, 0.85, 0.55, 0.90))
bld <- estimate_demand(bld, dt)
bld <- adjust_demand_by_age(bld, breaks = c(1945, 1975, 1992, 2006, 2015),
                            factors = c(1.15, 1.00, 0.80, 0.62, 0.48, 0.35))
say("construction year known for %.0f%% of buildings; median %d",
    100 * mean(!is.na(bld$year)), as.integer(stats::median(bld$year, na.rm = TRUE)))
say("technical heat demand in the extract: %.0f TJ/yr", sum(bld$demand_MWh_yr) * 3.6e-3)

res_cls <- bld$class %in% c("house", "apartment")
per_dw <- sum(bld$demand_MWh_yr[res_cls]) / (sum(bld$floor_area_m2[res_cls]) / 75)
say("")
say("CHECK: modelled %.1f MWh per dwelling (75 m2); HAL's supply area %.1f MWh per",
    per_dw, 58e3 / 3.6 / 2468)
say("dwelling equivalent (58 TJ/yr over 2,468).")

plant_ll <- project_lonlat(site$lon[1], site$lat[1], ref$lon0, ref$lat0)
plant_xy <- c(plant_ll$x, plant_ll$y)
clim <- climate_spec(t_mean = 10.5, t_amplitude = 7.5, t_heating_limit = 15,
                     t_design = -10, t_daily_amplitude = 3, synoptic_sd = 3.4)

candidates <- select_clients(bld, min_demand_MWh = 10, plant_xy = plant_xy,
                             max_distance_m = 1600)
g_all  <- graph_largest_component(build_street_graph(strt))
snap_c <- snap_to_graph(candidates$x, candidates$y, g_all)
snap_p <- snap_to_graph(plant_xy[1], plant_xy[2], g_all)
plant_node_xy <- c(g_all$nodes$x[snap_p$node], g_all$nodes$y[snap_p$node])

thresholds <- c(0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4)
prune_rows <- vector("list", length(thresholds))
for (.i_thr in seq_along(thresholds)) {
  q <- prune_network_by_density(g_all, snap_p$node, snap_c$node,
                                candidates$demand_contracted_MWh_yr, thresholds[.i_thr])
  prune_rows[.i_thr] <- list(data.frame(threshold = thresholds[.i_thr], clients = sum(q$keep),
                                        demand_TJ = sum(candidates$demand_contracted_MWh_yr[q$keep]) * 3.6e-3,
                                        mains_km = q$trench_m / 1000, lhd = q$lhd))
}
prune_sweep <- do.call(rbind, prune_rows)
say("")
say("the heat market within 1.6 km of the plant, by density threshold:")
print(round(prune_sweep, 2), row.names = FALSE)
utils::write.csv(prune_sweep, file.path(OUT, "pruning_sweep.csv"), row.names = FALSE)
say("Several hundred TJ/yr -- far more than one doublet in this rock carries.")
say("Here the RESERVOIR sizes the scheme; the tool picks the slice it serves.")

rule("4. DESIGNING THE SCHEME FOR EACH RESERVOIR CASE")

dn <- dn_series_en253()
COST_A <- 900
COST_B <- 3.2
COST_SERVICE_M <- 450     # dense urban, ILLUSTRATIVE
INDIVIDUAL_FLH <- 1800
flh_sys <- heat_load_profile(1000, 0.20, clim)$full_load_hours

design_case <- function(perm_mD, ntg, label) {
  dbl <- make_doublet(perm_mD, ntg)
  d_cap <- dbl
  d_cap$injection_temp <- T_RETURN + 4
  cap_kW <- doublet_simulate(d_cap, pump_pressure = bar_to_pa(P_MAX_BAR))$thermal_power_mw * 1000
  # base-load sizing: geothermal at ~55 % of the design peak
  target_MWh <- cap_kW / 0.55 * flh_sys / 1000
  pr <- select_market_for_capacity(g_all, snap_p$node, snap_c$node,
                                   candidates$demand_contracted_MWh_yr,
                                   annual_target_MWh = target_MWh)
  cl <- candidates[pr$keep, , drop = FALSE]
  cl$peak_kW <- client_peak_load(cl$demand_contracted_MWh_yr, INDIVIDUAL_FLH)
  ld <- heat_load_profile(sum(cl$demand_contracted_MWh_yr), 0.20, clim)
  surf <- surface_spec(75, T_RETURN, hx_approach = 4, t_ground = 11)
  net <- design_network(strt, cl, cl$peak_kW, plant_xy, delta_t = surf$delta_t,
                        dn_series = dn, cost_a = COST_A, cost_b = COST_B,
                        service_cost_per_m = COST_SERVICE_M)
  tgt <- min(0.55 * ld$peak_kW, cap_kW)
  pp <- stats::uniroot(function(p) {
    doublet_simulate(d_cap, pump_pressure = p)$thermal_power_mw * 1000 - tgt
  },
    bar_to_pa(c(0.3, P_MAX_BAR + 0.5)), tol = 1e2)$root
  dbl$pump_pressure <- pp
  cpl <- couple_doublet(dbl, surf, ld, net)
  cx <- capex_build(
    subsurface = capex_subsurface(dbl$producer$total_md, 2,
                                  c(2.2e-7, 7.0e-4, 2.5e-2), 1.5,
                                  esp_cost = 500e3, testing_cost = 400e3,
                                  exploration_cost = 1.0e6),
    plant = capex_plant(cpl$geo_capacity_kW, cpl$peak_capacity_required_kW,
                        c_hx = 100, c_boiler = 75, c_building = 1.5e6),
    network = c(mains = net$cost_main, services = net$cost_service),
    connections = capex_connections(net$n_reached, cl$peak_kW[net$reached],
                                    3500, 80, 800, 1200),
    contingency = 0.15, development = 0.08)
  br <- as_economics_result(cpl, "delivered")
  econ <- do.call(economics_spec, c(as_economics_capex(cx), list(
    lifetime_years = 30, drilling_years = 2, lagging_years = 1,
    full_load_hours = br$full_load_hours, heat_price = 30,
    electricity_price = 0.20, opex_fixed_rate = 0.03,
    opex_variable_rate = peak_fuel_opex_per_GJ(cpl, 45, carbon_price = 80,
                                               emission_factor = 0.20),
    pump_refurbishment = 0.3, pump_replacement_years = 6, tax_rate = 0.258,
    discount_rate = 0.05, depreciation_years = 15,
    loss_carry_forward_years = 9, investment_deduction = 0, subsidy = 0)))
  cf <- doublet_cashflow(br$result, econ)
  list(label = label, doublet = dbl, clients = cl, load = ld, surf = surf,
       net = net, cpl = cpl, cx = cx, econ = econ, cf = cf, pr = pr,
       row = data.frame(
         case = label, kh_Dm = round(perm_mD * v_p$thickness_p50 * ntg / 1000, 1),
         capacity_MW = round(cpl$geo_capacity_kW / 1000, 2),
         pump_bar = round(pa_to_bar(pp), 1),
         threshold = round(pr$threshold, 2), clients = net$n_reached,
         delivered_TJ = round(cpl$energy_delivered_MWh * 3.6e-3, 1),
         mains_km = round(net$trench_m / 1000, 2),
         geo_share_pct = round(100 * cpl$geothermal_share, 1),
         capex_M = round(cx$total / 1e6, 1),
         npv_M = round(doublet_npv(cf), 1),
         breakeven_per_GJ = round(doublet_utc(br$result, econ)[["per_GJ"]], 1)))
}

designs <- vector("list", nrow(cases))
design_rows <- vector("list", nrow(cases))
for (.i_case in seq_len(nrow(cases))) {
  designs[.i_case] <- list(design_case(cases$perm_mD[.i_case], cases$ntg[.i_case], cases$case[.i_case]))
  design_rows[.i_case] <- list(designs[[.i_case]]$row)
}
D <- do.call(rbind, design_rows)
print(D, row.names = FALSE)
utils::write.csv(D, file.path(OUT, "design_by_reservoir_case.csv"), row.names = FALSE)
say("")
say("HAL for comparison: 7 MWth, 1,068 connections, ~58 TJ/yr in the supply area.")

C <- designs[[2]]                      # central case drives maps and detail
print(C$net)
print(C$cpl)

# heat pump option on the central case
surf_hp <- surface_spec(75, T_RETURN, hx_approach = 4, t_ground = 11,
                        heat_pump = list(cop = 4.0, t_brine_out = 20, t_out = 75))
cpl_hp <- couple_doublet(C$doublet, surf_hp, C$load, C$net)
say("")
say("central case + heat pump (brine to 20 degC): %.2f MW (%.2f direct + %.2f HP),",
    cpl_hp$geo_capacity_kW / 1000, cpl_hp$geo_direct_kW / 1000,
    cpl_hp$heat_pump_kW / 1000)
say("geothermal share %.1f%% against %.1f%% without.",
    100 * cpl_hp$geothermal_share, 100 * C$cpl$geothermal_share)

# the cost of trusting the temperature map
d_tgT <- C$doublet
d_tgT$geotherm <- gt_tg
d_tgT$injection_temp <- T_RETURN + 4
p_tgT <- doublet_simulate(d_tgT)$thermal_power_mw
say("")
say("Had the design used ThermoGIS's 95 degC rather than the measured 76, the same")
say("wells at the same pressure would be credited with %.2f MW instead of %.2f MW",
    p_tgT, C$cpl$doublet_result$thermal_power_mw)
say("(+%.0f%%) -- an overstatement from the temperature layer alone.",
    100 * (p_tgT / C$cpl$doublet_result$thermal_power_mw - 1))

rule("5. FIGURES")

png_open("nl01_thermogis_context.png", 1800, 1500)
P <- tg$power_p50
ix <- P$x >= 55000 & P$x <= 110000
iy <- P$y >= 425000 & P$y <= 475000
graphics::par(mar = c(4.4, 4.6, 2.8, 1.2))
graphics::image(P$x[ix] / 1000, P$y[iy] / 1000, P$z[ix, iy, drop = FALSE], asp = 1,
                col = grDevices::hcl.colors(30, "YlOrRd", rev = TRUE),
                xlab = "RD x (km)", ylab = "RD y (km)",
                main = "Delft Sandstone stack: ThermoGIS v3.0 P50 power, MW")
graphics::contour(tg$temperature$x[ix] / 1000, tg$temperature$y[iy] / 1000,
                  tg$temperature$z[ix, iy, drop = FALSE], add = TRUE,
                  col = "grey25", labcex = 0.65, levels = seq(50, 110, 10))
graphics::points(site$rd_x / 1000, site$rd_y / 1000, pch = c(24, 21, 21),
                 bg = c("#2166AC", "#B2182B", "#4C78A8"), col = "white", cex = 1.3)
graphics::legend("topleft", bty = "n", cex = 0.75, pt.cex = 1.1,
                 pch = c(24, 21, 21, NA), lty = c(NA, NA, NA, 1),
                 col = c("white", "white", "white", "grey25"),
                 pt.bg = c("#2166AC", "#B2182B", "#4C78A8", NA),
                 legend = c("HAL plant", "producer bottom", "injector bottom",
                            "ThermoGIS temperature, degC"))
grDevices::dev.off()

png_open("nl02_demand_map.png")
map_canvas(bld$x, bld$y, main = "Den Haag Zuid-West: heat demand per building")
map_streets(strt, col = "grey82", lwd = 0.5)
inf <- map_buildings(outl, values = stats::setNames(bld$demand_MWh_yr, bld$osm_id))
graphics::points(plant_node_xy[1], plant_node_xy[2], pch = 24, cex = 1.4,
                 bg = "#2166AC", col = "white", lwd = 1.5)
map_legend(inf$breaks, inf$colours, "MWh/yr", "topleft")
map_scalebar()
map_north()
grDevices::dev.off()

png_open("nl03_age_map.png")
map_canvas(bld$x, bld$y, main = "Construction year (BAG, via OpenStreetMap)")
map_streets(strt, col = "grey82", lwd = 0.5)
yb <- c(1800, 1945, 1975, 1992, 2006, 2015, 2030)
inf2 <- map_buildings(outl, values = stats::setNames(bld$year, bld$osm_id),
                      breaks = yb,
                      palette = function(n, ...) grDevices::hcl.colors(n, "Viridis"))
map_legend(yb, inf2$colours, "built", "topleft",
           fmt = function(v) if (v <= 1800) { "<1945" } else if (v >= 2030) {
             "now"
           } else { as.character(v) })
map_scalebar()
map_north()
grDevices::dev.off()

png_open("nl04_network_map.png")
map_canvas(bld$x, bld$y,
           main = sprintf("Central case: %d clients, %.1f km of main, DN%g",
                          C$net$n_reached, C$net$trench_m / 1000,
                          max(C$net$edges$dn_mm)))
map_buildings(outl, border = NA, default_col = "grey86")
map_streets(strt, col = "grey78", lwd = 0.45)
map_network(C$net$edges)
graphics::points(C$clients$x[C$net$reached], C$clients$y[C$net$reached],
                 pch = 16, cex = 0.25, col = "#2166AC")
graphics::points(plant_node_xy[1], plant_node_xy[2], pch = 24, cex = 1.4,
                 bg = "#2166AC", col = "white", lwd = 1.5)
map_scalebar()
map_north()
grDevices::dev.off()

png_open("nl05_three_cases_map.png", 2700, 1150)
graphics::par(mfrow = c(1, 3))
for (k in seq_along(designs)) {
  Dk <- designs[[k]]
  map_canvas(bld$x, bld$y, main = sub(":.*", "", Dk$label))
  map_buildings(outl, border = NA, default_col = "grey90")
  map_network(Dk$net$edges, lwd_range = c(0.8, 3.5))
  graphics::points(plant_node_xy[1], plant_node_xy[2], pch = 24, cex = 1.3,
                   bg = "#2166AC", col = "white", lwd = 1.4)
  graphics::mtext(sprintf("%.1f Dm -> %.1f MW, %d clients, %.0f TJ/yr",
                          Dk$row$kh_Dm, Dk$row$capacity_MW, Dk$row$clients,
                          Dk$row$delivered_TJ), side = 1, line = 0.6, cex = 0.8)
}
grDevices::dev.off()

png_open("nl06_capacity.png", 1800, 1250)
graphics::par(mar = c(4.2, 4.4, 2.6, 1.2))
yl <- c(0, max(unlist(sweep[, -1]), 7) * 1.05)
graphics::plot(sweep$pump_pressure_bar, sweep$MW_central, type = "b", pch = 16,
               lwd = 2, col = "#B2182B", ylim = yl, xlab = "pump pressure (bar)",
               ylab = "doublet thermal power (MW)",
               main = "What one doublet can carry at HAL, by reservoir reading")
graphics::lines(sweep$pump_pressure_bar, sweep$MW_low, type = "b", pch = 1,
                lwd = 1.5, col = "#B2182B")
graphics::lines(sweep$pump_pressure_bar, sweep$MW_high, type = "b", pch = 15,
                lwd = 1.5, col = "#67000D")
graphics::lines(sweep$pump_pressure_bar, sweep$MW_central_thermogis_T,
                type = "l", lty = 2, lwd = 2, col = "#E8903A")
graphics::abline(h = 7, col = "grey45", lwd = 1.5)
graphics::abline(v = P_MAX_BAR, lty = 3, col = "grey45")
graphics::legend("topleft", bty = "n", cex = 0.78,
                 lty = c(1, 1, 1, 2, 1, 3), lwd = c(1.5, 2, 1.5, 2, 1.5, 1),
                 pch = c(1, 16, 15, NA, NA, NA),
                 col = c("#B2182B", "#B2182B", "#67000D", "#E8903A", "grey45", "grey45"),
                 legend = c("low: v3.0 download", "central: webmap service",
                            "high: well-test bound",
                            "central, with ThermoGIS's 95 degC",
                            "HAL rated capacity, 7 MWth",
                            sprintf("pump-pressure limit, %d bar", P_MAX_BAR)))
grDevices::dev.off()

png_open("nl07_load_duration.png", 1800, 1250)
graphics::par(mar = c(4.2, 4.4, 2.6, 1.2))
o <- order(-C$cpl$hourly$plant_kW)
ldc <- C$cpl$hourly$plant_kW[o] / 1000
geo <- C$cpl$hourly$geo_kW[o] / 1000
graphics::plot(seq_along(ldc), ldc, type = "n", xlab = "hours per year exceeded",
               ylab = "load (MW)", main = "Central case: load duration and coverage")
graphics::polygon(c(1, seq_along(ldc), length(ldc)), c(0, ldc, 0),
                  col = "grey88", border = NA)
graphics::polygon(c(1, seq_along(geo), length(geo)), c(0, geo, 0),
                  col = "#E8903A", border = NA)
graphics::lines(seq_along(ldc), ldc, lwd = 1.6)
graphics::legend("topright", bty = "n", cex = 0.85,
                 legend = c(sprintf("geothermal %.0f%% of annual heat",
                                    100 * C$cpl$geothermal_share), "peak boiler"),
                 fill = c("#E8903A", "grey88"), border = NA)
grDevices::dev.off()
say("figures written to %s/", FIG)

rule("6. EXPORT TO QGIS (RD New)")

e0 <- local_to_rd(C$net$edges$x0, C$net$edges$y0, ref)
e1 <- local_to_rd(C$net$edges$x1, C$net$edges$y1, ref)
write_wkt_csv(file.path(QGIS, "network_rd.csv"),
              edges = data.frame(x0 = e0$x, y0 = e0$y, x1 = e1$x, y1 = e1$y,
                                 dn_mm = C$net$edges$dn_mm,
                                 load_kW = round(C$net$edges$load_div_kW),
                                 n_clients = C$net$edges$n_clients,
                                 length_m = round(C$net$edges$length_m, 1)),
              keep = c("dn_mm", "load_kW", "n_clients", "length_m"))
cr <- local_to_rd(C$clients$x, C$clients$y, ref)
write_wkt_csv(file.path(QGIS, "clients_rd.csv"),
              points = data.frame(x = cr$x, y = cr$y, osm_id = C$clients$osm_id,
                                  class = C$clients$class, year = C$clients$year,
                                  demand_MWh = round(C$clients$demand_MWh_yr, 1),
                                  peak_kW = round(C$clients$peak_kW, 1)),
              keep = c("osm_id", "class", "year", "demand_MWh", "peak_kW"))
write_wkt_csv(file.path(QGIS, "wells_rd.csv"),
              points = data.frame(x = site$rd_x, y = site$rd_y, what = site$what),
              keep = "what")
br_ <- local_to_rd(bld$x, bld$y, ref)
dr <- rasterise_sum(br_$x, br_$y, bld$demand_MWh_yr, cell = 100)
write_ascii_grid(structure(list(x = dr$xs, y = dr$ys, z = dr$z, cell = 100,
                                crs = "EPSG:28992", name = "heat_density"),
                           class = "gd_grid"),
                 file.path(QGIS, "heat_density_MWh_ha.asc"))
write_ascii_grid(tg$power_p50, file.path(QGIS, "thermogis_SLDN_power_p50.asc"))
write_ascii_grid(tg$temperature, file.path(QGIS, "thermogis_SLDN_temperature.asc"))
say("written to %s: network_rd.csv, clients_rd.csv, wells_rd.csv (WKT, EPSG:28992)", QGIS)
say("and three ASCII grids with .prj -- drag them into QGIS.")

rule("7. SUMMARY")
summ <- data.frame(
  quantity = c("Buildings in OSM extract", "Construction year known (%)",
               "Untyped buildings (%)", "Modelled demand per dwelling (MWh)",
               "HAL supply area, per dwelling equivalent (MWh)",
               "ThermoGIS top depth at producer (m)", "ThermoGIS gross thickness (m)",
               "ThermoGIS temperature (degC)", "Measured temperature (degC)",
               "Well spacing (m)",
               "Central case: transmissivity (Dm)", "Central case: capacity (MW)",
               "Central case: clients", "Central case: delivered (TJ/yr)",
               "Central case: density threshold (MWh/m/yr)",
               "Central case: geothermal share (%)",
               "Central case: with heat pump (%)", "Central case: CAPEX (M)",
               "Central case: break-even (per GJ)",
               "HAL rated capacity (MW)", "HAL connections", "HAL demand (TJ/yr)"),
  value = c(nrow(bld), round(100 * mean(!is.na(bld$year))),
            round(100 * n_unk / nrow(bld)), round(per_dw, 1),
            round(58e3 / 3.6 / 2468, 1), round(v_p$depth), round(v_p$thickness_p50),
            round(v_p$temperature, 1), T_MEASURED, round(spacing),
            C$row$kh_Dm, C$row$capacity_MW, C$row$clients, C$row$delivered_TJ,
            C$row$threshold, C$row$geo_share_pct,
            round(100 * cpl_hp$geothermal_share, 1), C$row$capex_M,
            C$row$breakeven_per_GJ, 7, 1068, 58))
print(summ, right = FALSE, row.names = FALSE)
utils::write.csv(summ, file.path(OUT, "case_study_summary.csv"), row.names = FALSE)
utils::write.csv(C$cx$items, file.path(OUT, "capex_items_central.csv"), row.names = FALSE)
