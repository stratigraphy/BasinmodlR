# Regression checks of the doublet engine (from the stand-alone test scripts of geothermdoublet)

ok <- function(label, condition) {
  testthat::expect_true(isTRUE(condition), label = label)
}
near <- function(a, b, tol = 1e-6) isTRUE(abs(a - b) <= tol * max(1, abs(b)))
# vectorised variant, for locating nodes by coordinate
vnear <- function(a, b, tol = 1e-6) abs(a - b) <= tol * pmax(1, abs(b))

test_that("surface side: demand, street routing, pipe sizing, coupling, CAPEX", {
  # Projection
  p <- project_lonlat(c(11.58, 11.59), c(53.37, 53.38))
  ok("x increases eastwards",  diff(p$x) > 0)
  ok("y increases northwards", diff(p$y) > 0)
  ok("1 degree of latitude is about 111 km",
     abs(p$m_per_deg_lat - 111320) < 600)
  ok("longitude is foreshortened by latitude",
     p$m_per_deg_lon < p$m_per_deg_lat)
  u <- unproject_xy(p$x, p$y, p)
  ok("round trip to lon/lat", near(u$lon[2], 11.59, 1e-9) &&
                              near(u$lat[1], 53.37, 1e-9))

  # Rasterise
  r <- rasterise_sum(x = c(5, 15, 15), y = c(5, 5, 5), value = c(1, 2, 3),
                     cell = 10)
  ok("values summed into the right cells", near(sum(r$z), 6))
  ok("co-located points combine", max(r$z) >= 5)
  ok("lookup returns the cell value",
     near(density_at_points(r, 15, 5), 5))
  ok("lookup off the grid returns zero", near(density_at_points(r, 1e6, 1e6), 0))

  # Demand table and classification
  dt <- demand_table(class = c("house", "apartment"),
                     specific_demand = c(150, 120), levels = c(2, 4),
                     dhw_fraction = c(0.15, 0.2),
                     connect_probability = c(0.5, 0.8))
  ok("demand table builds", inherits(dt, "gd_demand_table") && nrow(dt) == 2)
  ok("impossible dhw fraction rejected",
     inherits(try(demand_table("x", 100, 2, 1.5), silent = TRUE), "try-error"))

  b <- data.frame(osm_id = 1:5, building = c("house", "apartments", "yes",
                                             "yes", "garage"),
                  amenity = c("", "", "school", "", ""), shop = rep("", 5),
                  levels = c(NA, 3, NA, NA, NA), height = rep(NA, 5),
                  footprint_m2 = c(90, 400, 1200, 50, 30),
                  x = 0, y = 0, stringsAsFactors = FALSE)
  bc <- classify_buildings(b,
          rules = list(house = "house", apartment = "apartments"),
          amenity_rules = list(public = "school"),
          default = "unknown", exclude = "garage")
  ok("excluded structures dropped", nrow(bc) == 4)
  ok("building tag mapped",  bc$class[bc$osm_id == 1] == "house")
  ok("amenity beats building tag", bc$class[bc$osm_id == 3] == "public")
  ok("untagged falls back", bc$class[bc$osm_id == 4] == "unknown")

  bs <- infer_class_by_size(bc, from = "unknown", breaks = c(70, 300),
                            classes = c("house", "apartment", "commercial"))
  ok("small untagged becomes a house", bs$class[bs$osm_id == 4] == "house")
  ok("inference is flagged", isTRUE(bs$class_inferred[bs$osm_id == 4]))
  ok("already-classified rows untouched", bs$class[bs$osm_id == 1] == "house")

  # Demand estimation
  dt2 <- demand_table(c("house", "apartment", "public", "commercial"),
                      c(150, 120, 130, 110), c(2, 4, 3, 1),
                      c(0.15, 0.2, 0.1, 0.05), heated_fraction = 1)
  be <- estimate_demand(bs, dt2)
  ok("tagged storeys are used",
     near(be$levels_used[be$osm_id == 2], 3))
  ok("class storeys fill the gap",
     near(be$levels_used[be$osm_id == 1], 2))
  ok("floor area = footprint x storeys x heated fraction",
     near(be$floor_area_m2[be$osm_id == 1], 90 * 2 * 1))
  ok("demand = floor area x specific demand",
     near(be$demand_MWh_yr[be$osm_id == 1], 90 * 2 * 150 / 1000))
  ok("missing demand-table row is an error",
     inherits(try(estimate_demand(bs, demand_table("nope", 100, 2, 0.1)),
                  silent = TRUE), "try-error"))

  # Climate and load profile
  cl <- climate_spec(t_mean = 9, t_amplitude = 9.5, t_heating_limit = 15,
                     t_design = -12, synoptic_sd = 3.6)
  ta <- hourly_temperature(cl)
  ok("8760 hours", length(ta) == 8760)
  ok("annual mean is preserved", abs(mean(ta) - 9) < 0.6)
  ok("the series reaches near the design temperature", min(ta) < -8)
  ok("weather is reproducible",
     identical(hourly_temperature(cl), hourly_temperature(cl)))
  ok("a noise-free climate is smooth",
     {
       c0 <- climate_spec(9, 9.5, 15, -12, synoptic_sd = 0, t_daily_amplitude = 0)
       near(min(hourly_temperature(c0)), -0.5, 1e-3)
     })

  lp <- heat_load_profile(annual_MWh = 20000, dhw_fraction = 0.2, climate = cl)
  ok("annual energy is preserved", near(sum(lp$load_kW) / 1000, 20000, 1e-9))
  ok("peak is positive and finite", lp$peak_kW > 0 && is.finite(lp$peak_kW))
  ok("full-load hours identity",
     near(lp$full_load_hours, 20000 * 1000 / lp$peak_kW))
  ok("full-load hours are plausible for space heating",
     lp$full_load_hours > 1200 && lp$full_load_hours < 4500)
  ok("load duration curve is monotone", all(diff(lp$ldc_kW) <= 1e-9))
  ok("summer base load is hot water only",
     near(min(lp$load_kW), 20000 * 0.2 * 1000 / 8760, 1e-6))
  ok("more hot water raises the load factor",
     heat_load_profile(20000, 0.4, cl)$full_load_hours > lp$full_load_hours)
  ok("a colder design temperature raises the design peak",
     heat_load_profile(20000, 0.2,
                       climate_spec(9, 9.5, 15, -20))$peak_kW > lp$peak_kW)

  # Coverage
  cov <- base_load_coverage(lp, lp$peak_kW)
  ok("full capacity covers everything", near(cov[["base_share"]], 1))
  ok("no capacity covers nothing",
     near(base_load_coverage(lp, 0)[["base_share"]], 0))
  cov2 <- base_load_coverage(lp, 0.5 * lp$peak_kW)
  ok("half the peak still covers most of the energy",
     cov2[["base_share"]] > 0.7 && cov2[["base_share"]] < 1)
  ok("base plus peak equals the total",
     near(cov2[["base_MWh"]] + cov2[["peak_MWh"]], sum(lp$load_kW) / 1000))

  # Diversity
  ok("a single client has no diversity", near(diversified_peak(100)[["factor"]], 1))
  ok("many clients approach the asymptote",
     abs(diversified_peak(rep(10, 10000))[["factor"]] - 0.62) < 0.02)
  ok("diversified peak is below the sum",
     diversified_peak(rep(10, 50))[["diversified_kW"]] < 500)
  ok("client peak load identity",
     near(client_peak_load(18, 1800), 10))

  # Street graph
  # a 3x3 grid of 100 m blocks, built as 6 straight ways
  mkway <- function(id, xs, ys) {
    data.frame(osm_id = id, highway = "residential", name = "",
               seq = seq_along(xs) - 1, x = xs, y = ys)
  }
  ways <- vector("list", 6)
  for (i in 1:3) {
    ways[i] <- list(mkway(i, c(0, 100, 200), rep((i - 1) * 100, 3)))
  }
  for (j in 1:3) {
    ways[3 + j] <- list(mkway(10 + j, rep((j - 1) * 100, 3), c(0, 100, 200)))
  }
  grid <- do.call(rbind, ways)
  g <- build_street_graph(grid, max_edge_length = 100)
  ok("grid nodes welded at junctions", nrow(g$nodes) == 9)
  ok("grid has 12 edges", nrow(g$edges) == 12)
  ok("total street length is 1200 m", near(sum(g$edges$length_m), 1200))
  gd <- build_street_graph(grid, max_edge_length = 25)
  ok("subdivision adds nodes but not length",
     nrow(gd$nodes) > nrow(g$nodes) && near(sum(gd$edges$length_m), 1200))
  ok("largest component of a connected graph is itself",
     nrow(graph_largest_component(g)$nodes) == 9)
  g2 <- build_street_graph(rbind(grid, mkway(99, c(900, 1000), c(900, 900))),
                           max_edge_length = 100)
  ok("the island is present before pruning", nrow(g2$nodes) == 11)
  ok("an island is dropped", nrow(graph_largest_component(g2)$nodes) == 9)

  # Shortest paths
  origin <- which(vnear(g$nodes$x, 0) & vnear(g$nodes$y, 0))
  sp <- dijkstra(g, origin)
  corner <- which(vnear(g$nodes$x, 200) & vnear(g$nodes$y, 200))
  ok("Manhattan distance across the grid", near(sp$dist[corner], 400))
  ok("source has zero distance", near(sp$dist[origin], 0))
  ok("all nodes reachable", all(is.finite(sp$dist)))

  # Snapping and routing
  sn <- snap_to_graph(c(10, 205), c(0, 200), g)
  ok("snaps to the nearest node", near(sn$service_m[1], 10))
  ok("service distance for the far point", near(sn$service_m[2], 5))

  rt <- route_network(g, origin, c(corner), 100)
  ok("route reaches the client", all(rt$reached))
  ok("route length equals the shortest path", near(rt$trench_m, 400))
  ok("every routed edge carries the load", all(rt$edges$load_kW == 100))

  # A chain forces sharing, with no ambiguity from tied shortest paths.
  chain <- mkway(1, c(0, 100, 200, 300), c(0, 0, 0, 0))
  gc <- build_street_graph(chain, max_edge_length = 100)
  o2 <- which(vnear(gc$nodes$x, 0))
  c200 <- which(vnear(gc$nodes$x, 200))
  c300 <- which(vnear(gc$nodes$x, 300))
  rt2 <- route_network(gc, o2, c(c200, c300), c(100, 50))
  ok("shared trunk is counted once", near(rt2$trench_m, 300))
  ok("it is shorter than the sum of the paths", rt2$trench_m < 200 + 300)
  ok("loads accumulate towards the plant", max(rt2$edges$load_kW) == 150)
  ok("the far section carries only its own client",
     min(rt2$edges$load_kW) == 50)

  # Pruning
  far <- which(vnear(g$nodes$x, 200) & vnear(g$nodes$y, 200))
  near_n <- which(vnear(g$nodes$x, 100) & vnear(g$nodes$y, 0))
  pr <- prune_network_by_density(g, origin, c(near_n, far), c(500, 1), threshold = 1)
  ok("a dense client is kept", pr$keep[1])
  ok("a remote trivial client is cut", !pr$keep[2])
  ok("pruning raises linear heat density", pr$lhd > 1)
  pr0 <- prune_network_by_density(g, origin, c(near_n, far), c(500, 500),
                                  threshold = 0)
  ok("a zero threshold cuts nothing", all(pr0$keep))

  # Pipe sizing
  dn <- dn_series_en253()
  sz <- size_pipe(c(20, 200, 2000, 20000), delta_t = 40, dn_series = dn)
  ok("diameter increases with load", all(diff(sz$dn_mm) > 0))
  ok("velocity limit respected", all(sz$velocity_ms <= 2.5 + 1e-9))
  ok("gradient limit respected", all(sz$gradient_Pa_m <= 150 + 1e-9))
  ok("mass flow = P / (cp dT)",
     {
       cp <- brine_heat_capacity(5e5, 65, 0)
       near(sz$mass_flow_kg_s[2], 200 * 1000 / (cp * 40))
     })
  ok("a wider delta-T needs a smaller pipe",
     size_pipe(2000, 60, dn)$dn_mm <= size_pipe(2000, 20, dn)$dn_mm)
  ok("a tighter velocity limit needs a bigger pipe",
     size_pipe(2000, 40, dn, v_max = 0.8)$dn_mm >= size_pipe(2000, 40, dn)$dn_mm)

  # Losses, pumping and cost
  hl <- network_heat_loss(c(100, 200), c(1000, 500), 80, 50, 10)
  ok("heat loss is positive", hl[["loss_kW"]] > 0)
  ok("annual loss follows from the rate",
     near(hl[["loss_MWh_yr"]], hl[["loss_kW"]] * 8760 / 1000))
  ok("a colder network loses less",
     network_heat_loss(100, 1000, 60, 40, 10)[["loss_kW"]] <
     network_heat_loss(100, 1000, 90, 60, 10)[["loss_kW"]])
  pw <- network_pump_power(2000, 100, 0.05)
  ok("pump power is positive", pw[["power_kW"]] > 0)
  ok("pump head includes the substation allowance", pw[["head_Pa"]] > 1e5)
  nc <- network_cost(c(100, 200), c(1000, 1000), a = 400, b = 2)
  ok("network cost arithmetic",
     near(nc[["total"]], (400 + 200) * 1000 + (400 + 400) * 1000))
  ok("mean cost per metre", near(nc[["per_m_mean"]], 700))

  # End-to-end network design
  cls <- data.frame(x = c(100, 200, 0), y = c(0, 100, 200))
  nd <- design_network(grid, cls, c(100, 80, 60), plant_xy = c(0, 0),
                       delta_t = 40, dn_series = dn, cost_a = 400, cost_b = 2,
                       service_cost_per_m = 100)
  ok("all clients routed", nd$n_reached == 3)
  ok("trench length is positive and bounded", nd$trench_m > 0 &&
                                              nd$trench_m <= 1200)
  ok("diversity applied", nd$diversity_factor < 1)
  ok("cost totals add up",
     near(nd$cost_total, nd$cost_main + nd$cost_service))
  ok("printing works", is.character(utils::capture.output(print(nd))[1]))

  # Surface coupling
  aq <- aquifer_spec(2000, 2000, 60, mdarcy_to_m2(500), 0.9,
                     ppm_to_massfraction(150000), 1300)
  mk <- function(nm, pump) well_spec(nm, c(700, 2050), c(700, 2050),
                                     inch_to_m(c(9.625, 7)),
                                     milliinch_to_m(c(1.38, 1.38)),
                                     inch_to_m(8.5), 100, 0, pump, 400, 0.6)
  dbl <- doublet_spec(aq, mk("p", TRUE), mk("i", FALSE),
                      geotherm(9, 0.038), 45, bar_to_pa(15))
  sf <- surface_spec(t_supply = 80, t_return = 45, hx_approach = 4)
  lp2 <- heat_load_profile(15000, 0.2, cl)
  cp <- couple_doublet(dbl, sf, lp2)

  ok("injection temperature follows the return temperature",
     near(cp$injection_temp, 45 + 4))
  ok("production temperature is below reservoir temperature",
     cp$production_temp < cp$doublet_result$aquifer_temp)
  ok("geothermal plus peak equals the total",
     near(cp$energy_geo_MWh + cp$energy_peak_MWh, cp$energy_total_MWh, 1e-9))
  ok("geothermal share in [0, 1]",
     cp$geothermal_share >= 0 && cp$geothermal_share <= 1)
  ok("hourly split is non-negative", all(cp$hourly$peak_kW >= -1e-9))
  ok("geothermal never exceeds capacity",
     all(cp$hourly$geo_kW <= cp$geo_capacity_kW + 1e-9))
  ok("system COP exceeds one", cp$system_cop > 1)

  sf_cold <- surface_spec(80, 35, hx_approach = 4)
  cp_cold <- couple_doublet(dbl, sf_cold, lp2)
  ok("a lower return temperature raises doublet output",
     cp_cold$doublet_result$thermal_power_mw >
     cp$doublet_result$thermal_power_mw)
  ok("a lower return temperature raises the geothermal share",
     cp_cold$geothermal_share >= cp$geothermal_share)

  sf_hot <- surface_spec(t_supply = 120, t_return = 60, hx_approach = 4)
  cp_hot <- couple_doublet(dbl, sf_hot, lp2)
  ok("an unreachable supply temperature is flagged",
     isTRUE(cp_hot$temperature_limited))
  ok("the temperature fraction is below one when limited",
     cp_hot$temperature_fraction < 1)

  # Economics bridge
  br <- as_economics_result(cp, basis = "delivered")
  ok("bridge reproduces annual energy",
     near(br$result$thermal_power_mw * br$full_load_hours, cp$energy_total_MWh))
  ok("bridge reproduces electricity",
     near(br$result$pump_power_gross_kw * br$full_load_hours / 1000,
          cp$electricity_MWh))
  brg <- as_economics_result(cp, basis = "geothermal")
  ok("geothermal basis sells less heat", brg$annual_MWh <= br$annual_MWh)
  ok("peak fuel opex is non-negative",
     peak_fuel_opex_per_GJ(cp, fuel_price = 40) >= 0)
  ok("carbon price raises the fuel opex",
     peak_fuel_opex_per_GJ(cp, 40, carbon_price = 100, emission_factor = 0.2) >
     peak_fuel_opex_per_GJ(cp, 40))

  # CAPEX
  sub <- capex_subsurface(2250, 2, c(2.2e-7, 7e-4, 2.5e-2), 1.5,
                          esp_cost = 4e5, testing_cost = 3e5)
  ok("two wells cost twice one",
     near(sub[["wells"]],
          2 * well_cost_polynomial(2250, c(2.2e-7, 7e-4, 2.5e-2), 1.5) * 1e6))
  pl <- capex_plant(5000, 4000, c_hx = 90, c_boiler = 70, c_building = 1e6)
  ok("plant cost scales with capacity", near(pl[["heat_exchanger"]], 5000 * 90))
  cn <- capex_connections(100, rep(30, 100), 4000, 80, 500, 1000)
  ok("connection cost arithmetic",
     near(cn[["substations"]], 100 * 4000 + 3000 * 80))

  cx <- capex_build(sub, pl, c(mains = 5e6, services = 2e6), cn,
                    contingency = 0.1, development = 0.05)
  ok("indirect costs are a markup on direct",
     near(cx$total, cx$direct * 1.15))
  ok("items sum to the total", near(sum(cx$items$cost), cx$total))
  ok("groups sum to the total", near(sum(cx$by_group), cx$total))
  ec <- as_economics_capex(cx)
  ok("bridge conserves the total",
     near(sum(unlist(ec)) * 1e6, cx$total, 1e-9))
  ok("bridge returns the four cash-flow arguments",
     setequal(names(ec), c("capex_wells", "capex_heat_exchanger",
                           "capex_pumps", "capex_other")))
  ind <- capex_indicators(cx, cp, nd, 100)
  ok("specific costs are positive", all(ind[c("per_kW_geo", "per_connection",
                                              "per_m_trench")] > 0))
  ok("group shares are fractions",
     ind[["network_share"]] > 0 && ind[["network_share"]] < 1)


  # Regression: bugs fixed in phase 3

  # (1) diversity must be per section: a single-client branch carries the full peak
  nd2 <- design_network(grid, cls, c(100, 80, 60), plant_xy = c(0, 0),
                        delta_t = 40, dn_series = dn, cost_a = 400, cost_b = 2)
  leaf <- nd2$edges[nd2$edges$n_clients == 1, ]
  ok("single-client sections get no diversity", all(leaf$diversity == 1))
  ok("single-client sections carry the full client peak",
     all(abs(leaf$load_div_kW - leaf$load_kW) < 1e-9))
  trunk <- nd2$edges[which.max(nd2$edges$n_clients), ]
  ok("the trunk gets the most diversity", trunk$diversity == min(nd2$edges$diversity))
  ok("diversity never exceeds one", all(nd2$edges$diversity <= 1))

  # (2) heat sold must exclude network losses
  cpn <- couple_doublet(dbl, sf, lp2, nd)
  ok("plant output exceeds heat delivered when there are pipes",
     cpn$energy_total_MWh > cpn$energy_delivered_MWh)
  ok("delivered heat equals client demand",
     near(cpn$energy_delivered_MWh, sum(lp2$load_kW) / 1000, 1e-9))
  ok("losses close the balance",
     near(cpn$energy_delivered_MWh + cpn$energy_loss_MWh, cpn$energy_total_MWh, 1e-9))
  brn <- as_economics_result(cpn, "delivered")
  ok("the cash flow is credited only with delivered heat",
     near(brn$annual_MWh, cpn$energy_delivered_MWh, 1e-9))

  # (3) parasitic electricity at part load, with a turndown floor
  full_power_MWh <- cpn$doublet_result$pump_power_gross_kw * 8760 / 1000
  ok("well pump is not charged at full power all year",
     cpn$electricity_split_MWh[["well"]] < full_power_MWh)
  cp_floor <- couple_doublet(dbl, sf, lp2, nd, well_min_turndown = 1)
  ok("a turndown floor of 1 restores full power whenever geothermal runs",
     cp_floor$electricity_split_MWh[["well"]] >= cpn$electricity_split_MWh[["well"]])
  ok("hourly electricity sums to the annual total",
     near(sum(cpn$hourly$electricity_kW) / 1000, cpn$electricity_MWh, 1e-9))

  # (4) peak plant sized at the design condition
  ok("peak plant covers design load minus geothermal",
     cpn$peak_capacity_required_kW >=
       (lp2$peak_kW + cpn$network_loss_kW) -
       min((lp2$peak_kW + cpn$network_loss_kW) * cpn$temperature_fraction,
           cpn$geo_capacity_kW) - 1e-6)

  # (5) heat pump: physically consistent, and refuses an impossible spec
  ok("heat pump needs t_brine_out",
     inherits(try(surface_spec(80, 45, heat_pump = list(cop = 4)), silent = TRUE),
              "try-error"))
  ok("heat pump cannot extract above the HX outlet",
     inherits(try(surface_spec(80, 45, hx_approach = 4,
                               heat_pump = list(cop = 4, t_brine_out = 55)),
                  silent = TRUE), "try-error"))
  sf_hp <- surface_spec(80, 45, hx_approach = 4,
                        heat_pump = list(cop = 4, t_brine_out = 25))
  cp_hp <- couple_doublet(dbl, sf_hp, lp2)
  ok("with a heat pump the brine is reinjected colder", near(cp_hp$injection_temp, 25))
  ok("a heat pump raises geothermal capacity",
     cp_hp$geo_capacity_kW > cp$geo_capacity_kW)
  ok("heat-pump output = direct + evaporator x COP/(COP-1)",
     {
       p_brine <- cp_hp$doublet_result$thermal_power_mw * 1000
       p_evap <- p_brine - cp_hp$geo_direct_kW
       near(cp_hp$heat_pump_kW, p_evap * 4 / 3, 1e-9)
     })
  ok("heat pump draws electricity", cp_hp$electricity_split_MWh[["heat_pump"]] > 0)

  # (6) portable I/O
  tf <- tempfile(fileext = ".csv")
  con <- file(tf, open = "wb")
  writeBin(charToRaw(enc2utf8(paste0(
    "osm_id,building,amenity,shop,levels,height,name,footprint_m2,lon,lat\n",
    "1,house,,,,,Mühlenstraße 3,100,11.58,53.37\n"))), con)
  close(con)
  rb <- read_osm_buildings(tf)
  ok("UTF-8 names survive any locale", nrow(rb) == 1 && rb$footprint_m2 == 100)
  tp <- tempfile(fileext = ".png")
  gd_png(tp, 600, 600, res = 72)
  plot(1)
  grDevices::dev.off()
  ok("portable PNG device writes a file", file.exists(tp) && file.size(tp) > 0)


  # (7) pruning must not drop a dense district because of a marginal spur
  spur <- rbind(mkway(1, c(0, 100, 200), c(0, 0, 0)),
                mkway(2, c(100, 100), c(0, 1000)))
  gs <- build_street_graph(spur, max_edge_length = 100)
  o3 <- which(vnear(gs$nodes$x, 0) & vnear(gs$nodes$y, 0))
  n100 <- which(vnear(gs$nodes$x, 100) & vnear(gs$nodes$y, 0))
  n200 <- which(vnear(gs$nodes$x, 200) & vnear(gs$nodes$y, 0))
  ntip <- which(vnear(gs$nodes$x, 100) & vnear(gs$nodes$y, 1000))
  prs <- prune_network_by_density(gs, o3, c(n100, n200, ntip), c(500, 500, 1),
                                  threshold = 1)
  ok("the marginal spur is cut", !prs$keep[3])
  ok("the dense clients behind it survive", all(prs$keep[1:2]))
  ok("the surviving network is only the dense part", near(prs$trench_m, 200))
  ok("its density clears the threshold", prs$lhd >= 1)
  ok("raising the threshold never adds clients",
     {
       a <- prune_network_by_density(gs, o3, c(n100, n200, ntip), c(500, 500, 1), 1)
       b <- prune_network_by_density(gs, o3, c(n100, n200, ntip), c(500, 500, 1), 4)
       all(b$keep <= a$keep)
     })
})
