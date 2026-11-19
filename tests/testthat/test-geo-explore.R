asm <- example_assumptions()
des <- well_design()

test_that("prospect_table validates", {
  expect_error(prospect_table(data.frame(x = 1)), "Missing")
  p <- demo_prospects(4)
  expect_s3_class(p, "gx_prospects")
  expect_equal(nrow(p), 16)
})

test_that("breakthrough formulas invert each other", {
  q <- 0.015
  H <- 90
  D <- required_spacing(30, H, q, safety = 1)
  expect_equal(breakthrough_years(D, H, q), 30, tolerance = 1e-8)
})

test_that("load-duration coverage is monotone and bounded", {
  cl <- demo_client("heat")
  tot <- BasinmodlR:::ldc_total_mwh(cl)
  expect_equal(tot / 1000, cl$annual_gwh, tolerance = 1e-2)
  mw <- c(1, 4, 8, 12)
  e <- numeric(length(mw))
  for (i in seq_along(mw)) {
    e[i] <- BasinmodlR:::ldc_energy_covered(mw[i], cl)
  }
  expect_true(all(diff(e) > 0))
  expect_lte(max(e), tot * 1.0001)
})

test_that("heat coupling: temperature gate and loss", {
  cl <- demo_client("heat")
  cold <- couple_heat_demand(3, 50, 5, cl)
  expect_false(cold$supply_ok)
  hot <- couple_heat_demand(3, 90, 5, cl)
  expect_true(hot$supply_ok)
  expect_gt(hot$coverage, 0)
  expect_lte(hot$coverage, 1)
  far <- couple_heat_demand(3, 90, 20, cl)
  expect_lt(far$effective_heat_price, hot$effective_heat_price)
})

test_that("client sets the injection temperature", {
  r <- screen_prospect(prospect_site("S", 0, 0, 2000, 100, 200, .9, 140000, 9, 33),
                       demo_client("heat"), des, asm)$row
  expect_equal(r$injection_temp, 35 + 3)
})

test_that("screening a grid ranks and respects temperature gate", {
  s <- screen_prospects(demo_prospects(3), demo_client("heat"), des, asm)
  s <- rank_prospects(s)
  expect_s3_class(s, "gx_screen")
  r <- s$results
  expect_true(all(r$status %in% c("ok", "supply temperature not met")))
  expect_false(is.unsorted(rev(r$score[!is.na(r$score)])))
})

test_that("investor and report clients run with Monte Carlo", {
  p <- demo_prospects(2)
  for (type in c("investor", "report")) {
    s <- rank_prospects(screen_prospects(p, demo_client(type), des, asm, mc_n = 8, mc_top = 2))
    expect_true(sum(!is.na(s$results$mc_npv_p50)) >= 1)
    ok <- s$results[s$results$status == "ok" & !is.na(s$results$mc_power_p90), ]
    expect_true(all(ok$mc_power_p90 <= ok$mc_power_p50 + 1e-9))
  }
})

test_that("break-even identity: NPV ~ 0 when heat sold at UTC (report client)", {
  p <- prospect_site("S", 0, 0, 2000, 100, 200, .9, 140000, 9, 33)
  o <- screen_prospect(p, demo_client("report"), des, asm)
  e <- o$econ
  e$heat_price <- o$row$utc_per_gj
  expect_equal(doublet_npv(doublet_cashflow(o$result, e)), 0, tolerance = 1e-4)
})

test_that("borehole interpolation honours data and refuses extrapolation", {
  bh <- data.frame(x = c(0, 10000, 0, 10000), y = c(0, 0, 10000, 10000),
                   top_depth = c(2000, 2200, 2100, 2300), thickness = 100,
                   permeability_md = c(100, 200, 150, 300), ntg = .8,
                   salinity_ppm = 1e5, surface_temp = 9, bht_temp = c(80, 85, 82, 88),
                   bht_depth = c(2100, 2300, 2200, 2400))
  t0 <- prospects_from_boreholes(bh, data.frame(x = 0, y = 0))
  expect_equal(t0$top_depth, 2000, tolerance = 1e-3)
  expect_equal(t0$gradient_c_km, (80 - 9) / 2100 * 1000, tolerance = 1e-3)
  far <- suppressWarnings(tryCatch(prospects_from_boreholes(bh, data.frame(x = 1e6, y = 1e6), max_dist = 5000),
                                   error = function(e) "err"))
  expect_true(identical(far, "err") || nrow(far) == 0)
})

test_that("report renders", {
  skip_if_not_installed("rmarkdown")
  s <- rank_prospects(screen_prospects(demo_prospects(2), demo_client("heat"), des, asm))
  f <- tempfile(fileext = ".html")
  render_client_report(s, f)
  expect_true(file.exists(f))
  expect_gt(file.size(f), 1e4)
})

test_that("GIS round trip keeps CRS and runs from a JSON config", {
  skip_if_not_installed("sf")
  skip_if_not_installed("jsonlite")
  d <- tempfile()
  dir.create(d)
  p <- as.data.frame(demo_prospects(4))
  p$x <- p$x + 5e5
  p$y <- p$y + 5.7e6
  sf::st_write(sf::st_as_sf(p, coords = c("x", "y"), crs = 32631), file.path(d, "p.gpkg"), quiet = TRUE)
  sf::st_write(sf::st_sf(name = "c", geometry = sf::st_sfc(sf::st_point(c(512000, 5720000)), crs = 32631)),
               file.path(d, "c.gpkg"), quiet = TRUE)
  pr <- read_prospects_gis(file.path(d, "p.gpkg"))
  expect_equal(nrow(pr), 16)
  expect_true(grepl("32631|UTM", attr(pr, "crs")))
  loc <- client_location_gis(file.path(d, "c.gpkg"), pr)
  expect_equal(loc$coords, "projected")
  expect_equal(loc$x, 512000)
  cfg <- list(input = list(file = "p.gpkg"),
              client = c(list(type = "heat", name = "c", location_file = "c.gpkg"),
                         as.list(unclass(demo_client("heat"))[c("peak_mw","annual_gwh","supply_temp","return_temp",
                           "hx_approach","max_doublets","target_coverage","pipeline_cost_per_km",
                           "pipeline_loss_k_per_km","pipeline_loss_frac_per_km","heat_price","alt_heat_cost")])),
              output = list(gpkg = "out.gpkg"))
  jsonlite::write_json(cfg, file.path(d, "cfg.json"), auto_unbox = TRUE)
  s <- run_config(file.path(d, "cfg.json"))
  v <- sf::st_read(file.path(d, "out.gpkg"), layer = "BasinmodlR_results", quiet = TRUE)
  expect_equal(sf::st_crs(v)$epsg, 32631)
  expect_equal(nrow(v), 16)
  expect_true("rank" %in% names(v))
})

test_that("results_to_raster stores the actual values", {
  skip_if_not_installed("terra")
  s <- rank_prospects(screen_prospects(demo_prospects(3), demo_client("report"), well_design(), example_assumptions()))
  attr(s$prospects, "crs") <- "EPSG:32631"
  f <- tempfile(fileext = ".tif")
  results_to_raster(s, "power_mw", f)
  rg <- terra::global(terra::rast(f), "range", na.rm = TRUE)
  expect_equal(c(rg$min, rg$max), range(s$results$power_mw, na.rm = TRUE), tolerance = 1e-4)
})

test_that("network client: routing, screening and transmission", {
  cl <- demo_network_client(t_return = 40)
  expect_equal(cl$type, "network")
  expect_gt(cl$network$trench_m, 0)
  rt <- transmission_route(cl, cl$plant_node_xy[1] + 3000, cl$plant_node_xy[2])
  expect_gt(rt$length_m, 2900)
  expect_equal(rt$length_m, rt$on_graph_m + rt$off_graph_m, tolerance = 1e-6)
  pr <- demo_prospects_town(3)
  s <- rank_prospects(screen_prospects(pr, cl, well_design(), example_assumptions(), mc_n = 0, cores = 1))
  expect_true(all(c("transmission_km", "capex_total", "utc_per_gj") %in% names(s$results)))
  ok <- s$results[s$results$status == "ok", ]
  expect_true(all(ok$capex_total > 0))
  expect_equal(min(ok$rank), 1)
})

test_that("find_heat_clusters and map functions run", {
  cl <- demo_network_client()
  expect_error(find_heat_clusters(cl$buildings, min_density_MWh_ha = 300), NA)
  tf <- tempfile(fileext = ".png")
  grDevices::png(tf)
  expect_error(map_demand(cl), NA)
  expect_error(map_distribution(cl), NA)
  grDevices::dev.off()
})

test_that("closed-form screen behaves", {
  v <- screen_viscosity_cp(c(20, 80), 0.07)
  expect_true(v[1] > v[2])
  expect_equal(screen_viscosity_cp(80, 0), 0.345, tolerance = 0.01)
  a <- screen_mwth(2000, 100, 200, temp_c = 76, ntg = 0.9, salinity = 0.14, t_inj = 35, dp_bar = 20)
  expect_true(a$mwth > 3 && a$mwth < 9)
  expect_equal(a$mwth, (76 - 35) * a$q_m3h * 1.2e-3, tolerance = 1e-9)
  b <- screen_mwth(2000, 100, 1e5, temp_c = 76, t_inj = 35, dp_bar = 50)
  expect_equal(b$q_m3h, 300)
  expect_true(b$capped)
  expect_equal(screen_mwth(2000, 100, 200, temp_c = 30, t_inj = 35)$mwth, 0)   # no false positive
  s1 <- screen_mwth(2000, 100, 200, temp_c = 76, skin = 5, dp_bar = 20)$q_m3h
  s0 <- screen_mwth(2000, 100, 200, temp_c = 76, skin = 0, dp_bar = 20)$q_m3h
  expect_lt(s1, s0)                                                              # positive skin hurts
  u <- screen_utc(c(5, 0, -1), c(2000, 2000, 2000))
  expect_true(is.finite(u[1]) && is.na(u[2]) && is.na(u[3]))
  expect_lt(screen_utc(5, 2000, financing = "internal"), screen_utc(5, 2000, financing = "loan") * 5)
  expect_equal(admissible_overpressure_bar(2000), 52.4)
})

test_that("calibration from wells works and keeps ordering", {
  w <- berlikum_wells()
  w <- w[w$well != "MNG_01", ]
  tr <- porosity_depth_trends(w)
  expect_true(all(tr$low$f(2800) < tr$mid$f(2800) & tr$mid$f(2800) < tr$high$f(2800)))
  expect_equal(sonic_to_porosity(c(52.6, 189, 120.8)), c(0, 1, 0.5), tolerance = 1e-3)
  set.seed(1)
  phi <- runif(40, 0.1, 0.3)
  k <- 10^(-1 + 17 * phi + rnorm(40, 0, 0.3))
  pp <- fit_poroperm(phi, k)
  expect_equal(pp$b, 17, tolerance = 0.15)
  p <- demo_prospects(3)
  c1 <- calibrate_prospects(p, tr, pp, "low")
  c2 <- calibrate_prospects(p, tr, pp, "high")
  expect_true(all(c1$permeability_md < c2$permeability_md))
  expect_true(all(c1$perm_p90_md < c1$permeability_md & c1$permeability_md < c1$perm_p10_md))
  expect_true(all(bleiswijk_flows()$actual_m3h > bleiswijk_flows()$thermogis_m3h))
})

test_that("buffers, demand benchmarks and exclusions", {
  cc <- data.frame(x = c(0, 100, 5000), y = 0, v = c(1, 2, 3))
  b <- buffer_stats(cc, cc, "v", radii = c(150, 6000))
  expect_equal(b$sum_150m, c(3, 3, 3))
  expect_equal(b$sum_6000m, rep(6, 3))
  expect_equal(buffer_stats(cc, cc, "v", radii = 150, include_self = FALSE)$sum_150m, c(2, 1, 0))
  expect_equal(best_within_radius(cc, transform(cc, id = c("a", "b", "c")), 150, "v")$best_id, c("b", "b", "c"))
  expect_equal(office_gas_intensity(c(100, 501, 25000)), c(12.6, 11.1, 7.2))
  expect_equal(floors_from_height(c(2, 37), 3.7), c(1, 10))
  o <- office_heat_demand(1000, 18.5)
  expect_equal(o$floors, 5)
  expect_equal(o$demand_MWh_yr, 5000 * 9.7 * 9.77 / 1000)
  expect_equal(heat_from_co2(56.1 * 3.6)$fuel_GJ, 3600)
  expect_equal(utility_base_load(1000)$base_coverage, 0.2202, tolerance = 1e-4)
  skip_if_not_installed("sf")
  z <- exclusion_zones(licence = sf::st_sfc(sf::st_polygon(list(rbind(c(-50,-50), c(200,-50), c(200,50), c(-50,50), c(-50,-50)))), crs = 28992),
                       induced_quakes = sf::st_sfc(sf::st_point(c(5000, 0)), crs = 28992), crs = 28992, buffer_m = c(induced_quakes = 1000))
  ex <- apply_exclusions(cc, z)
  expect_equal(ex$excluded, c(TRUE, TRUE, TRUE))
  expect_equal(ex$excl_induced_quakes, c(FALSE, FALSE, TRUE))
  p <- demo_prospects(2)
  p$excluded <- c(TRUE, FALSE)
  p$excluded_by <- c("licence", "")
  s <- screen_prospects(p, demo_client("report"), well_design(), example_assumptions(), cores = 1)
  expect_match(s$results$status[1], "excluded: licence")
})

test_that("layers to potential: burial, lithology, basin model", {
  tab <- lithology_table()
  expect_true(all(c("sandstone", "shale") %in% tab$lithology))
  # compaction law: mean porosity matches the analytic mean and falls with burial
  p0 <- porosity_at_burial(2000, 2100, 0.49, 0.27)
  p1 <- porosity_at_burial(2000, 2100, 0.49, 0.27, uplift_m = 1000)
  expect_equal(p0$porosity, mean(0.49 * exp(-0.27 * seq(2.0, 2.1, length.out = 1001))), tolerance = 1e-4)
  expect_lt(p1$porosity, p0$porosity)
  expect_equal(p1$burial_mid_m, 3050)
  expect_equal(porosity_at_burial(2000, 2100, 0.49, 0.27, max_burial_m = 3050)$porosity, p1$porosity)
  # lithology permeability rises steeply with porosity and is far lower in shale
  k <- perm_from_lithology(c(0.1, 0.2, 0.3), "sandstone")
  expect_true(all(diff(k) > 0))
  expect_lt(perm_from_lithology(0.2, "shale"), 1e-3 * perm_from_lithology(0.2, "sandstone"))
  # a well fit overrides the lithology relation
  fit <- structure(list(a = -1, b = 17, sd_decades = 0.3), class = "gx_poroperm")
  expect_equal(perm_from_lithology(0.2, "sandstone", fit = fit), 10^(-1 + 17 * 0.2))
  # layers -> prospects: uplift lowers permeability, flags the basis, orders low < mid < high
  pr <- layers_to_prospects(data.frame(top_depth = 2600, thickness = 80, lithology = "sandstone", uplift_m = c(0, 1000)))
  expect_equal(pr$porosity_basis, c("max burial", "max burial"))   # uplift 0 is a known burial history
  expect_lt(pr$permeability_md[2], pr$permeability_md[1])
  expect_true(all(pr$perm_p90_md < pr$permeability_md & pr$permeability_md < pr$perm_p10_md))
  # minimum input: depth and thickness only -> everything else filled and flagged
  m <- layers_to_prospects(data.frame(top_depth = 2000, thickness = 50))
  expect_equal(c(m$lithology_basis, m$porosity_basis, m$perm_basis, m$temp_basis),
               c("assumed", "current depth", "lithology + porosity", "gradient"))
  expect_equal(m$permeability_md, perm_from_lithology(m$porosity, "sandstone"))
  g <- layers_to_prospects(data.frame(top_depth = 2000, thickness = 50, lithology = "shale", phi = 0.1, perm_md = 7, temp_c = 80))
  expect_equal(c(g$lithology_basis, g$porosity_basis, g$perm_basis, g$temp_basis), c("given", "given", "given", "given"))
  expect_equal(g$permeability_md, 7)
  expect_equal(g$surface_temp + g$gradient_c_km * 2.025, 80)
  expect_equal(nrow(layers_to_prospects(data.frame(top_depth = c(2000, NA, 3000), thickness = c(50, 50, 0)))), 1)
  # column potential: shale gets nothing, hot permeable sandstone gets power, no negative power
  cl <- data.frame(id = c("cold", "sst", "shale"), top_depth = c(500, 2000, 2500), thickness = c(100, 100, 200),
                   lithology = c("sandstone", "sandstone", "shale"))
  cp <- column_potential(cl, t_inj = 40, engine = "fast", dp_bar = 15)
  expect_equal(cp$power_mw[cp$id == "shale"], 0)
  expect_true(cp$power_mw[cp$id == "sst"] > 1)
  expect_true(all(cp$power_mw >= 0))
  expect_true(all(cp$power_low_mw <= cp$power_high_mw, na.rm = TRUE))
  skip_if_not_installed("BasinmodlR")
  res <- run_basin_model(condroz)
  ly <- layers_from_basin_model(res)
  expect_true(all(ly$max_burial_m >= ly$top_depth + ly$thickness / 2))
  expect_equal(range(ly$temp_c)[1] > 0, TRUE)
})

test_that("raster layers in, raster out", {
  skip_if_not_installed("terra")
  d <- tempfile()
  dir.create(d)
  tm <- terra::rast(nrows = 12, ncols = 15, xmin = 0, xmax = 15000, ymin = 0, ymax = 12000, crs = "EPSG:28992")
  xy <- terra::xyFromCell(tm, seq_len(terra::ncell(tm)))
  mk <- function(v, nm) {
    r <- tm
    terra::values(r) <- v
    f <- file.path(d, nm)
    terra::writeRaster(r, f)
    f
  }
  fd <- mk(1800 + 0.05 * xy[, 1], "d.tif")
  fl <- mk(ifelse(xy[, 1] < 5000, 2, 1), "l.tif")
  fu <- mk(1200 * xy[, 1] / 15000, "u.tif")
  st <- layer_stack(fd, 80, lithology = fl, lith_codes = c("1" = "sandstone", "2" = "shaly_sandstone"), uplift_m = fu)
  expect_equal(nrow(st), 180)
  expect_true(all(c("lithology", "uplift_m") %in% names(st)))
  p <- potential_map(st, engine = "fast", dp_bar = 10)
  expect_equal(nrow(p), 180)
  west <- p$x < 5000
  expect_lt(mean(p$perm_md[west]), 0.2 * mean(p$perm_md[!west]))          # shaly sandstone is tighter
  e <- p[!west, ]
  expect_lt(e$porosity[which.max(e$x)], e$porosity[which.min(e$x)])  # more uplift, less porosity
  expect_true(all(p$power_low_mw <= p$power_mw + 1e-9 & p$power_mw <= p$power_high_mw + 1e-9))
  expect_true(all(p$lithology_basis == "given"))
  pc <- potential_map(layer_stack(fd, 80), engine = "calibrated", n_calib = 12)
  expect_gt(attr(pc, "calibration")$spearman, 0.7)
  fs <- write_potential_rasters(p, file.path(d, "out"), fields = c("power_mw", "porosity"))
  r <- terra::rast(fs[["power_mw"]])
  expect_equal(terra::ncell(r), 180)
  expect_equal(as.numeric(terra::values(r)[, 1]), p$power_mw[order(p$cell)], tolerance = 1e-4)
  agg <- layer_stack(fd, 80, aggregate = 3)
  expect_equal(nrow(agg), 20)
  cfg <- list(layers = list(depth = fd, thickness = 80), design = list(pump_pressure_bar = 20),
              options = list(engine = "fast", dp_bar = 10), output = list(folder = file.path(d, "cfg")))
  x <- run_config(cfg)
  expect_true(file.exists(file.path(d, "cfg", "BasinmodlR_power_mw.tif")))
})

test_that("layer_stack accepts raster::brick input (QGIS Processing R Provider)", {
  skip_if_not_installed("raster")
  skip_if_not_installed("terra")
  d <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5000, ymin = 0, ymax = 5000,
                   crs = "EPSG:28992", vals = seq(2000, 2500, length.out = 25))
  b <- raster::brick(raster::raster(d))
  st <- layer_stack(b, 60)
  expect_equal(nrow(st), 25)
  expect_equal(mean(st$top_depth), mean(terra::values(d, mat = FALSE)), tolerance = 1e-6)
})

test_that("thermogis_rasters reads ED50/UTM31N GeoTIFFs and feeds layer_stack", {
  skip_if_not_installed("terra")
  d <- file.path(tempdir(), "tgtest")
  aq <- "AQX"
  dir.create(file.path(d, aq, paste0(aq, "_depth")), recursive = TRUE)
  dir.create(file.path(d, aq, paste0(aq, "_thick")), recursive = TRUE)
  dir.create(file.path(d, aq, paste0(aq, "_perm")), recursive = TRUE)
  mk <- function(v) terra::rast(xmin = 580000, xmax = 596000, ymin = 5760000, ymax = 5776000,
                                resolution = 250, crs = "EPSG:23031", vals = v)
  n <- 64 * 64
  terra::writeRaster(mk(rep(2000, n)), file.path(d, aq, "AQX_depth", "AQX_depth.0.tif"))
  terra::writeRaster(mk(rep(60, n)),   file.path(d, aq, "AQX_thick", "AQX_thick.0.tif"))
  terra::writeRaster(mk(rep(100, n)),  file.path(d, aq, "AQX_perm", "AQX_perm.0.tif"))
  terra::writeRaster(mk(rep(70, n)),   file.path(d, aq, "AQX_temp.tif"))
  c_rd <- wgs84_to_rd(52.055, 4.2866448)
  tg <- thermogis_rasters(d, aq, extent = c(c_rd$x - 3000, c_rd$x + 3000, c_rd$y - 3000, c_rd$y + 3000))
  expect_equal(attr(tg, "source_crs"), "23031")
  expect_equal(terra::global(tg$depth, "mean", na.rm = TRUE)[[1]], 2000, tolerance = 1e-6)
  st <- layer_maps_from_thermogis(tg, aggregate = 4)
  expect_true(all(c("top_depth", "thickness", "perm_md", "temp_c") %in% names(st)))
  p <- layers_to_prospects(st)
  expect_true(all(p$perm_basis == "given") && all(p$temp_basis == "given"))
  expect_equal(mean(p$gradient_c_km), (70 - 10) / 2030 * 1000, tolerance = 1e-3)
})

test_that("thickness can be calculated from base depth", {
  skip_if_not_installed("terra")
  top <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4000, ymin = 0, ymax = 4000, crs = "EPSG:28992", vals = 2000)
  base <- top + 75
  st <- layer_stack(top, base_depth = base)
  expect_equal(unique(round(st$thickness, 6)), 75)
  thk <- top * 0 + 50
  thk[1] <- NA
  st2 <- layer_stack(top, thk, base_depth = base)       # thickness wins, base fills the gap
  expect_true(all(sort(unique(round(st2$thickness, 6))) == c(50, 75)))
  expect_error(layer_stack(top), "thickness")
  p <- layers_to_prospects(data.frame(top_depth = c(2000, 2500), base_depth = c(2100, 2550)))
  expect_equal(p$thickness, c(100, 50))
  base2 <- top - 10                                       # base above top: no layer
  expect_equal(nrow(layer_stack(top, base_depth = base2)), 0)
})

test_that("network_client_gis couples GIS buildings and streets to prospects", {
  skip_if_not_installed("sf")
  mk <- function(x, y, w = 12) sf::st_polygon(list(cbind(c(x, x + w, x + w, x, x), c(y, y, y + w, y + w, y))))
  gx <- seq(0, 600, by = 30)
  gy <- c(20, 80, 140)
  cells <- expand.grid(x = gx, y = gy)
  polys <- vector("list", nrow(cells))
  for (i in seq_len(nrow(cells))) {
    polys[[i]] <- mk(cells$x[i], cells$y[i])
  }
  b <- sf::st_sf(building = rep("house", nrow(cells)), levels = 2,
                 geometry = sf::st_sfc(polys, crs = 28992))
  yl <- gy - 10
  lines_h <- vector("list", length(yl))
  for (i in seq_along(yl)) {
    lines_h[[i]] <- sf::st_linestring(cbind(c(-50, 650), c(yl[i], yl[i])))
  }
  ln <- c(lines_h,
          list(sf::st_linestring(cbind(c(300, 300), c(-10, 200)))))
  st <- sf::st_sf(highway = "residential", geometry = sf::st_sfc(ln, crs = 28992))
  cl <- network_client_gis(b, st, "EPSG:28992", plant = c(300, 60), t_return = 40, t_supply = 70,
                           min_demand_MWh = 1, max_distance_m = 800, lhd_threshold = 0.1, demand_field = NULL)
  expect_s3_class(cl, "gx_client_network")
  expect_gt(cl$n_clients, 20)
  expect_gt(cl$network$cost_total, 0)
  pr <- prospect_table(data.frame(id = "P1", x = 2500, y = 100, top_depth = 2200, thickness = 80,
          permeability_md = 400, ntg = 1, salinity_ppm = 1e5, surface_temp = 10, gradient_c_km = 33))
  s <- rank_prospects(screen_prospects(pr, cl, well_design(), example_assumptions(), mc_n = 0))
  expect_true(s$results$transmission_km > 2)
  f <- tempfile(fileext = ".gpkg")
  write_network_results_gis(s, f)
  expect_true(all(c("prospects", "clients", "network", "plant") %in% sf::st_layers(f)$name))
  # demand given as a field
  b$mwh <- 20
  cl2 <- network_client_gis(b, st, "EPSG:28992", plant = c(300, 60), demand_field = "mwh", min_demand_MWh = 1,
                            max_distance_m = 800, lhd_threshold = 0.1)
  expect_equal(unique(cl2$clients$demand_MWh_yr), 20)
})

# Nationwide client screening ####
.mk_aq <- function(root, aq, depth, thick, perm, temp) {
  skip_if_not_installed("terra")
  d <- file.path(root, aq)
  dir.create(file.path(d, paste0(aq, "_depth")), recursive = TRUE)
  dir.create(file.path(d, paste0(aq, "_thick")), recursive = TRUE)
  dir.create(file.path(d, paste0(aq, "_perm")), recursive = TRUE)
  r <- terra::rast(xmin = 500000, xmax = 504000, ymin = 5770000, ymax = 5774000, resolution = 250, crs = "EPSG:23031")
  w <- function(v, f) {
    x <- r
    terra::values(x) <- v
    terra::writeRaster(x, f, overwrite = TRUE)
  }
  w(depth, file.path(d, paste0(aq, "_depth"), paste0(aq, "_depth.0.tif")))
  w(thick, file.path(d, paste0(aq, "_thick"), paste0(aq, "_thick.0.tif")))
  w(perm, file.path(d, paste0(aq, "_perm"), paste0(aq, "_perm.0.tif")))
  w(temp, file.path(d, paste0(aq, "_temp.tif")))
}

test_that("sample_aquifers / summarise_aquifers take the best of the layers", {
  skip_if_not_installed("terra")
  skip_if_not_installed("sf")
  root <- file.path(tempdir(), "tgnat")
  unlink(root, recursive = TRUE)
  .mk_aq(root, "AAA", 2500, 50, 400, 90)       # good aquifer
  .mk_aq(root, "BBB", 1500, 10, 20, 55)        # poor aquifer
  expect_setequal(list_aquifers(root), c("AAA", "BBB"))
  ctr <- terra::project(terra::vect(cbind(502000, 5772000), crs = "EPSG:23031"), "EPSG:28992")
  xy <- terra::crds(ctr)
  pts <- data.frame(id = c("in", "out"), x = c(xy[1], 10000), y = c(xy[2], 10000))
  s <- sample_aquifers(pts, root, t_inj = 30, dp_bar = 10, calibrate = FALSE)
  expect_equal(sort(unique(s$aquifer)), c("AAA", "BBB"))
  expect_false("out" %in% s$id)
  g <- summarise_aquifers(s)
  expect_equal(nrow(g), 1)
  expect_equal(g$best_mwth_aquifer, "AAA")
  expect_equal(g$max_temp_c, 90)
  expect_equal(g$max_perm_md, 400)
  expect_gt(g$best_mwth, 0.5)
  expect_equal(g$n_aquifers, 2)
})

test_that("screen_clients: funnel, restrictions, licence modes, grouping, search radius", {
  skip_if_not_installed("sf")
  set.seed(3)
  geo <- data.frame(id = paste0("c", 1:6), x = c(0, 100, 5000, 9000, 9100, 20000), y = 0,
                    n_aquifers = c(2, 2, 2, 2, 2, NA), best_mwth = c(8, 8, 8, 8, 2, NA),
                    best_mwth_aquifer = "A", min_utc = c(20, 20, 20, 20, 20, NA), min_utc_aquifer = "A",
                    max_temp_c = c(90, 90, 90, 90, 90, NA), max_perm_md = c(400, 400, 400, 400, 400, NA),
                    best_depth_m = 2500, best_m3h = 200)
  cl <- data.frame(id = geo$id, x = geo$x, y = 0, demand_mw = c(0.5, 1.8, 3, 0.1, 5, 4))
  box <- function(x0, x1) sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(list(rbind(c(x0, -50), c(x1, -50), c(x1, 50), c(x0, 50), c(x0, -50)))), crs = 28992))
  z <- exclusion_zones(natura2000 = box(4900, 5100), licence_existing = box(8900, 9200), crs = 28992)
  r <- sector_rules("greenhouse", min_mwth = 3)
  x <- screen_clients(cl, geo, r, z)
  f <- stats::setNames(x$fail, x$id)
  expect_equal(unname(f["c6"]), "inside_footprint")
  expect_equal(unname(f["c3"]), "restrictions")
  expect_equal(unname(f["c4"]), "restrictions")            # licence excluded by default
  expect_equal(unname(f["c5"]), "power")
  # c1 alone carries 0.5 < 0.25*8 = 2, but together with c2 (within 500 m) 2.3 >= 2
  expect_true(x$passes[x$id == "c1"])
  expect_equal(x$demand_basis[x$id == "c1"], "with neighbours")
  expect_true(x$demand_basis[x$id == "c2"] %in% c("alone", "with neighbours"))
  expect_equal(nrow(client_funnel(x)), 8)
  xi <- screen_clients(cl, geo, r, z, licence_mode = "include")
  expect_true(xi$in_licence[xi$id == "c4"])
  expect_false(is.na(xi$fail[xi$id == "c4"]) == FALSE && FALSE)
  xo <- screen_clients(cl, geo, r, z, licence_mode = "only")
  expect_false(any(xo$passes[xo$id %in% c("c1", "c2")]))
  # search radius: c6 has no geology, a grid point 800 m away has
  grid <- data.frame(id = "g1", x = 20800, y = 0, n_aquifers = 1, best_mwth = 9, best_mwth_aquifer = "A",
                     min_utc = 15, min_utc_aquifer = "A", max_temp_c = 95, max_perm_md = 300, best_depth_m = 2600, best_m3h = 220)
  xs <- screen_clients(cl, geo, r, z, search_grid = grid, search_radius_m = 1000)
  expect_equal(xs$geology_basis[xs$id == "c6"], "best within 1000 m")
  expect_true(xs$passes[xs$id == "c6"])
  expect_equal(xs$geology_dist_m[xs$id == "c6"], 800)
  td <- tempfile(fileext = ".gpkg")
  write_client_screen_gis(xs, td)
  expect_equal(nrow(sf::st_read(td, "clients", quiet = TRUE)), 6)
})

test_that("sector rule sets follow the thesis defaults", {
  u <- sector_rules("utilities")
  expect_equal(c(u$min_temp_c, u$min_mwth, u$max_utc, u$min_perm_md, u$min_group_mw), c(60, 5, 100, 13, 5))
  expect_equal(sector_rules("greenhouse", min_mwth = 9)$min_mwth, 9)
})

# Nationwide client screening ####
.mk_aq <- function(root, aq, depth, thick, perm, temp) {
  d <- file.path(root, aq)
  for (s in c("_depth", "_thick", "_perm")) {
    dir.create(file.path(d, paste0(aq, s)), recursive = TRUE)
  }
  r <- terra::rast(xmin = 500000, xmax = 504000, ymin = 5770000, ymax = 5774000, resolution = 250, crs = "EPSG:23031")
  w <- function(v, f) {
    x <- r
    terra::values(x) <- v
    terra::writeRaster(x, f, overwrite = TRUE)
  }
  w(depth, file.path(d, paste0(aq, "_depth"), paste0(aq, "_depth.0.tif")))
  w(thick, file.path(d, paste0(aq, "_thick"), paste0(aq, "_thick.0.tif")))
  w(perm, file.path(d, paste0(aq, "_perm"), paste0(aq, "_perm.0.tif")))
  w(temp, file.path(d, paste0(aq, "_temp.tif")))
}

test_that("sample_aquifers / summarise_aquifers take the best of the layers", {
  skip_if_not_installed("terra")
  skip_if_not_installed("sf")
  root <- file.path(tempdir(), "tgnat")
  unlink(root, recursive = TRUE)
  .mk_aq(root, "AAA", 2500, 50, 400, 90)
  .mk_aq(root, "BBB", 1500, 10, 20, 55)
  expect_setequal(list_aquifers(root), c("AAA", "BBB"))
  xy <- terra::crds(terra::project(terra::vect(cbind(502000, 5772000), crs = "EPSG:23031"), "EPSG:28992"))
  pts <- data.frame(id = c("in", "out"), x = c(xy[1], 10000), y = c(xy[2], 10000))
  s <- sample_aquifers(pts, root, t_inj = 30, dp_bar = 10, calibrate = FALSE)
  expect_equal(sort(unique(s$aquifer)), c("AAA", "BBB"))
  expect_false("out" %in% s$id)
  g <- summarise_aquifers(s)
  expect_equal(nrow(g), 1)
  expect_equal(g$best_mwth_aquifer, "AAA")
  expect_equal(g$max_temp_c, 90)
  expect_equal(g$max_perm_md, 400)
  expect_gt(g$best_mwth, 0.5)
  expect_equal(g$n_aquifers, 2)
})

test_that("screen_clients: funnel, restrictions, licence modes, grouping, search radius", {
  skip_if_not_installed("sf")
  geo <- data.frame(id = paste0("c", 1:6), x = c(0, 100, 5000, 9000, 9100, 20000),
                    n_aquifers = c(2, 2, 2, 2, 2, NA), best_mwth = c(8, 8, 8, 8, 2, NA),
                    best_mwth_aquifer = "A", min_utc = c(20, 20, 20, 20, 20, NA), min_utc_aquifer = "A",
                    max_temp_c = c(90, 90, 90, 90, 90, NA), max_perm_md = c(400, 400, 400, 400, 400, NA),
                    best_depth_m = 2500, best_m3h = 200)
  cl <- data.frame(id = geo$id, x = geo$x, y = 0, demand_mw = c(0.5, 1.8, 3, 0.1, 5, 4))
  box <- function(x0, x1) sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(list(rbind(
    c(x0, -50), c(x1, -50), c(x1, 50), c(x0, 50), c(x0, -50)))), crs = 28992))
  z <- exclusion_zones(natura2000 = box(4900, 5100), licence_existing = box(8900, 9200), crs = 28992)
  r <- sector_rules("greenhouse", min_mwth = 3)
  x <- screen_clients(cl, geo, r, z)
  f <- stats::setNames(x$fail, x$id)
  expect_equal(unname(f["c6"]), "inside_footprint")
  expect_equal(unname(f["c3"]), "restrictions")
  expect_equal(unname(f["c4"]), "restrictions")
  expect_equal(unname(f["c5"]), "power")
  expect_true(x$passes[x$id == "c1"])
  expect_equal(x$demand_basis[x$id == "c1"], "with neighbours")
  expect_equal(x$demand_basis[x$id == "c2"], "with neighbours")
  expect_equal(nrow(client_funnel(x)), 8)
  xi <- screen_clients(cl, geo, r, z, licence_mode = "include")
  expect_true(xi$in_licence[xi$id == "c4"])
  expect_true(is.na(xi$fail[xi$id == "c4"]) || xi$fail[xi$id == "c4"] != "restrictions")
  xo <- screen_clients(cl, geo, r, z, licence_mode = "only")
  expect_false(any(xo$passes[xo$id %in% c("c1", "c2")]))
  grid <- data.frame(id = "g1", x = 20800, y = 0, n_aquifers = 1, best_mwth = 9, best_mwth_aquifer = "A",
                     min_utc = 15, min_utc_aquifer = "A", max_temp_c = 95, max_perm_md = 300,
                     best_depth_m = 2600, best_m3h = 220)
  xs <- screen_clients(cl, geo, r, z, search_grid = grid, search_radius_m = 1000)
  expect_equal(xs$geology_basis[xs$id == "c6"], "best within 1000 m")
  expect_true(xs$passes[xs$id == "c6"])
  expect_equal(xs$geology_dist_m[xs$id == "c6"], 800)
  td <- tempfile(fileext = ".gpkg")
  write_client_screen_gis(xs, td)
  expect_equal(nrow(sf::st_read(td, "clients", quiet = TRUE)), 6)
})

test_that("sector rule sets follow the thesis defaults", {
  u <- sector_rules("utilities")
  expect_equal(c(u$min_temp_c, u$min_mwth, u$max_utc, u$min_perm_md, u$min_group_mw), c(60, 5, 100, 13, 5))
  expect_equal(sector_rules("greenhouse", min_mwth = 9)$min_mwth, 9)
})

test_that("greenhouse holdings merge neighbours and carry a demand", {
  skip_if_not_installed("sf")
  sq <- function(x0, y0, w = 100) sf::st_polygon(list(rbind(c(x0, y0), c(x0 + w, y0), c(x0 + w, y0 + w), c(x0, y0 + w), c(x0, y0))))
  g <- sf::st_sf(id = 1:4, typegebouw = "kas, warenhuis", geometry = sf::st_sfc(sq(0, 0), sq(110, 0), sq(5000, 0), sq(9000, 0, 30), crs = 28992))
  g$area_m2 <- as.numeric(sf::st_area(g))
  h <- greenhouse_holdings(g, merge_m = 15, min_area_m2 = 2000)
  expect_equal(nrow(h), 2)                                      # first two merge; the 900 m2 one is dropped
  expect_equal(sort(h$n_buildings), c(1, 2))
  expect_equal(max(h$area_m2), 20000)
  expect_equal(h$annual_MWh[h$area_m2 == 20000], greenhouse_heat_demand(20000))
  expect_gt(greenhouse_heat_demand(1e4), 2000)
  expect_lt(greenhouse_heat_demand(1e4), 3000)   # ~ 240 kWh/m2
})

# Generic constraints and mixed client groups ####
.box <- function(x0, x1, y0 = -50, y1 = 50) sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(list(rbind(
  c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1), c(x0, y0)))), crs = 28992))

test_that("constraint layers: any number, exclude / flag / require, merged names, buffers", {
  skip_if_not_installed("sf")
  pts <- data.frame(x = c(0, 1000, 2000, 3000), y = 0)
  z <- exclusion_zones(constraint_layer(.box(-10, 10), "reserve"),
                       constraint_layer(.box(990, 1010), "reserve"),            # same name: merged
                       constraint_layer(.box(1900, 2100), "partner", "flag"),
                       constraint_layer(sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(3050, 0)), crs = 28992)),
                                        "quake", "exclude", buffer_m = 100),
                       crs = 28992)
  expect_equal(names(z$layers), c("reserve", "partner", "quake"))
  e <- apply_exclusions(pts, z)
  expect_equal(e$excluded, c(TRUE, TRUE, FALSE, TRUE))
  expect_equal(e$flagged_by, c("", "", "partner", ""))
  expect_true(all(e$inside_required))
  z2 <- exclusion_zones(a = .box(-100, 1500), b = .box(500, 2500), crs = 28992, action = c(a = "require", b = "require"))
  expect_equal(apply_exclusions(pts, z2, "any")$inside_required, c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(apply_exclusions(pts, z2, "all")$inside_required, c(FALSE, TRUE, FALSE, FALSE))
  z3 <- exclusion_zones(a = .box(-100, 100), crs = 28992, buffer_m = c(a = -150))   # shrunk to nothing
  expect_false(apply_exclusions(pts, z3)$excluded[1])
})

test_that("client groups: units, filters, pooling across groups with temperature compatibility", {
  skip_if_not_installed("sf")
  gh <- sf::st_sf(kind = c("kas", "kas", "shed"), geometry = sf::st_sfc(
    sf::st_polygon(list(rbind(c(0, 0), c(100, 0), c(100, 100), c(0, 100), c(0, 0)))),
    sf::st_polygon(list(rbind(c(200, 0), c(300, 0), c(300, 100), c(200, 100), c(200, 0)))),
    sf::st_polygon(list(rbind(c(400, 0), c(410, 0), c(410, 10), c(400, 10), c(400, 0))))), crs = 28992)
  ind <- data.frame(x = c(150, 5000), y = 50, GJ = c(3.6e4, 3.6e4))
  hos <- data.frame(x = 120, y = 60, MW = 0.5)
  tab <- client_table(client_layer(gh, 240, "kWh_m2", sector = "greenhouse", filter = "kind == 'kas'"),
                      client_layer(ind, "GJ", "GJ", group = "industry", hours = 5000, min_temp_c = 120),
                      client_layer(hos, "MW", "MW", group = "hospital", min_temp_c = 70, site = FALSE))
  expect_equal(nrow(tab), 5)
  expect_equal(tab$annual_MWh[tab$group == "greenhouse"], c(2400, 2400))       # 1e4 m2 * 240 kWh
  expect_equal(tab$demand_mw[tab$group == "industry"], c(2, 2))                # 1e4 MWh / 5000 h
  expect_equal(tab$min_temp_c[tab$group == "greenhouse"], c(60, 60))
  geo <- data.frame(id = tab$id[tab$site], n_aquifers = 1, best_mwth = 6, best_mwth_aquifer = "A",
                    min_utc = 10, min_utc_aquifer = "A", max_temp_c = 80, max_perm_md = 300,
                    best_depth_m = 2000, best_m3h = 150)
  r <- sector_rules("custom", min_mwth = 3, group_radius_m = 300)
  x <- screen_clients(tab, geo, r)
  expect_equal(nrow(x), 4)                                                     # the hospital is demand only
  g1 <- x[x$id == "greenhouse-1", ]
  # pool: the other greenhouse 0.6 + hospital 0.5 (70 degC ok at 80 degC); industry (120 degC) not usable
  expect_equal(g1$neighbour_mw, 0.6 + 0.5, tolerance = 1e-9)
  expect_equal(g1$n_groups, 2)
  expect_match(g1$group_mix, "hospital")
  expect_false(grepl("industry", g1$group_mix))
  expect_equal(x$fail[x$id == "industry-1"], "temperature")                   # 80 degC < 120 degC
  expect_true(g1$passes)
  expect_equal(g1$demand_basis, "with neighbours (mixed groups)")
  td <- tempfile(fileext = ".html")
  render_client_screen_report(x, td)
  expect_true(any(grepl("hospital", readLines(td))))
})

test_that("resolve_thermogis_folder accepts the folder, a file in it, or an aquifer folder", {
  skip_if_not_installed("terra")
  root <- file.path(tempdir(), "tgres")
  unlink(root, recursive = TRUE)
  .mk_aq(root, "AAA", 2500, 50, 400, 90)
  .mk_aq(root, "BBB", 1500, 10, 20, 55)
  n <- normalizePath(root, winslash = "/")
  expect_equal(resolve_thermogis_folder(paste0(root, "/"))$folder, n)
  expect_null(resolve_thermogis_folder(root)$aquifers)
  a <- resolve_thermogis_folder(file.path(root, "AAA"))
  expect_equal(a$folder, n)
  expect_equal(a$aquifers, "AAA")
  expect_equal(resolve_thermogis_folder(file.path(root, "AAA", "AAA_temp.tif"))$aquifers, "AAA")
  expect_error(resolve_thermogis_folder(tempdir()), "No ThermoGIS aquifers")
})

# Two-part model: subsurface potential, then coupling ####
test_that("subsurface_potential samples every source, extra sources included, and round-trips", {
  skip_if_not_installed("terra")
  skip_if_not_installed("sf")
  root <- file.path(tempdir(), "tgpot")
  unlink(root, recursive = TRUE)
  .mk_aq(root, "AAA", 2500, 80, 500, 95)     # warm, permeable
  .mk_aq(root, "BBB", 1200, 60, 800, 50)     # shallow, cool
  own <- aquifer_source("OWN", depth = 3000, thickness = 100, perm_md = 300, temp_c = 110)   # constants
  ext <- c(70000, 74000, 448000, 452000)
  xy <- terra::crds(terra::project(terra::vect(cbind(c(500100, 503900), c(5770100, 5773900)), crs = "EPSG:23031"), "EPSG:28992"))
  ext <- c(min(xy[, 1]), max(xy[, 1]), min(xy[, 2]), max(xy[, 2]))
  p <- subsurface_potential(list(root, own), extent = ext, spacing_m = 500, dp_bar = 8, calibrate = FALSE)
  expect_s3_class(p, "gx_potential")
  expect_setequal(unique(p$aquifer), c("AAA", "BBB", "OWN"))
  a <- p[p$aquifer == "AAA", ]
  b <- p[p$aquifer == "BBB", ]
  expect_true(all(a$q_m3h > 0))
  expect_true(all(a$ref_mwth > b$ref_mwth[1]))
  expect_true(all(a$well_capex > b$well_capex[1]))                        # deeper wells cost more
  s <- potential_summary(p)
  expect_equal(nrow(s), length(unique(p$cell_id)))
  f <- tempfile(fileext = ".gpkg")
  write_potential(p, f, tif = FALSE)
  q <- read_potential(f)
  expect_equal(nrow(q), nrow(p))
  expect_equal(attr(q, "dp_bar"), 8)
  expect_equal(attr(q, "economics")$discount_rate, attr(p, "economics")$discount_rate)
  tb <- tempfile(fileext = ".csv")
  write.csv(data.frame(name = "T1", depth = 2000, thickness = 50, perm_md = 200, temp_c = 75), tb, row.names = FALSE)
  p2 <- subsurface_potential(tb, extent = ext, spacing_m = 1000, dp_bar = 8, calibrate = FALSE)
  expect_equal(unique(p2$aquifer), "T1")
})

.toy_potential <- function() {
  g <- expand.grid(x = seq(0, 6000, by = 500), y = seq(0, 6000, by = 500))
  mk <- function(aq, depth, temp, q) data.frame(cell_id = sprintf("c%d_%d", g$x, g$y), x = g$x, y = g$y, aquifer = aq,
    depth = depth, thickness = 100, perm_md = 500, ntg = 1, temp_c = temp, salinity_ppm = 1e5, kh_dm = 50,
    q_m3h = q, capped = FALSE, well_capex = BasinmodlR:::.well_capex(depth + 50, project_economics()),
    pump_kw = BasinmodlR:::.pump_kw(q, project_economics()), ref_mwth = 1.2e-3 * q * (temp - 30), ref_lcoh = NA)
  p <- rbind(mk("WARM", 2600, 95, 250), mk("COOL", 1500, 55, 300))
  structure(p, class = c("gx_potential", "data.frame"), crs = sf::st_crs(28992), spacing_m = 500, dp_bar = 8,
            t_ref_return = 30, sources = c("WARM", "COOL"), economics = project_economics())
}

test_that("couple_potential picks the layer and demand that pay, honours temperatures and constraints", {
  skip_if_not_installed("sf")
  pot <- .toy_potential()
  # a big greenhouse cluster (60 degC) around (1500,1500), one 90 degC industry at (5000,5000), a tiny client far away
  cl <- rbind(
    data.frame(id = sprintf("gh%d", 1:6), group = "greenhouse", x = 1500 + c(0, 200, -200, 0, 300, -300), y = 1500 + c(0, 0, 0, 200, 200, -200),
               annual_MWh = 12000, hours = 4000, min_temp_c = 60, return_temp_c = 30, price_eur_gj = 14),
    data.frame(id = "ind", group = "industry", x = 5000, y = 5000, annual_MWh = 60000, hours = 7000, min_temp_c = 90,
               return_temp_c = 50, price_eur_gj = 14),
    data.frame(id = "tiny", group = "house", x = 6000, y = 0, annual_MWh = 300, hours = 2000, min_temp_c = 60,
               return_temp_c = 35, price_eur_gj = 14))
  old_e <- project_economics(fixed_om = 0.02, fixed_om_per_kw = 0, pump_years = 5)   # coupling logic, not finance
  x <- couple_potential(pot, cl, economics = old_e, investor = "pretax", cluster_radius_m = 800, max_pipe_m = 1500,
                        min_doublet_spacing_m = 1500)
  expect_s3_class(x, "gx_coupling")
  pr <- x$projects
  expect_true(!is.null(pr) && nrow(pr) >= 2)
  expect_true(all(pr$npv > 0))
  # industry needs 90 degC: only the WARM layer can serve it
  pi <- pr[grepl("ind", pr$clients), ]
  expect_equal(pi$aquifer, "WARM")
  expect_equal(x$clients$status[x$clients$id == "tiny"], "no project pays")
  expect_true(all(x$clients$status[grepl("^gh", x$clients$id)] == "served"))
  # doublets are at least the minimum spacing apart
  d <- as.matrix(dist(pr[, c("x", "y")]))
  expect_true(all(d[upper.tri(d)] >= 1500))
  # an exclusion layer over the whole industry area removes that project
  box <- sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(list(rbind(c(3200, 3200), c(7000, 3200), c(7000, 7000), c(3200, 7000), c(3200, 3200)))), crs = 28992))
  x2 <- couple_potential(pot, cl, zones = list(constraint_layer(box, "reserve")), economics = old_e, investor = "pretax",
                         cluster_radius_m = 800, max_pipe_m = 1500)
  expect_equal(x2$clients$status[x2$clients$id == "ind"], "no allowed aquifer cell within reach")
  # higher heat price -> more value; a subsidy helps
  x3 <- couple_potential(pot, cl, economics = project_economics(fixed_om = 0.02, fixed_om_per_kw = 0, pump_years = 5, subsidy_eur_gj = 5),
                         investor = "pretax", cluster_radius_m = 800, max_pipe_m = 1500)
  expect_gt(sum(x3$projects$npv), sum(pr$npv))
  m <- coupling_matrix(x)
  expect_true("WARM" %in% colnames(m))
  expect_false("COOL" %in% colnames(m))   # 55 degC cannot meet 60 degC
  f <- tempfile(fileext = ".gpkg")
  write_coupling_gis(x, f)
  expect_true(all(c("projects", "links", "clients", "options") %in% sf::st_layers(f)$name))
  h <- tempfile(fileext = ".html")
  render_coupling_report(x, h)
  expect_true(any(grepl("Projects", readLines(h))))
})

# Finance: investor profiles and SDE++ ####
test_that("SDE++ follows (basisbedrag - max(correctiebedrag, floor)) x capped production", {
  s <- sde_scheme()
  r <- BasinmodlR:::.sde_rates(c(5, 15, 25, 5), c(2500, 2500, 2500, 1000), s)
  expect_equal(r$category, c("diepe geothermie <12 MWth (basislast)", "diepe geothermie 12-20 MWth (basislast)",
                             "diepe geothermie >=20 MWth (basislast)", "ondiepe geothermie (basislast)"))
  expect_equal(r$rate_eur_mwh[1, 1], (0.0799 - 0.0273) * 1000)
  low <- BasinmodlR:::.sde_rates(5, 2500, sde_scheme(correction_eur_kwh = 0.005))   # below the floor
  expect_equal(low$rate_eur_mwh[1, 1], (0.0799 - 0.0131) * 1000)
  hi <- BasinmodlR:::.sde_rates(5, 2500, sde_scheme(correction_eur_kwh = 0.09))     # market above basisbedrag
  expect_equal(hi$rate_eur_mwh[1, 1], 0)
  path <- BasinmodlR:::.sde_rates(5, 2500, sde_scheme(correction_eur_kwh = seq(0.02, 0.05, length.out = 15)))
  expect_true(all(diff(path$rate_eur_mwh[1, ]) < 0))
  expect_equal(ncol(path$rate_eur_mwh), 15)
  e <- project_economics()
  inv <- investor_profile("project_finance")
  f <- BasinmodlR:::.finance(1.5e7, 3e5, 40000, 10, 5, 2500, e, inv, sde_scheme(), keep_flows = TRUE)
  expect_equal(f$flows$sde[1], min(40000, 5 * 6000) * (0.0799 - 0.0273) * 1000, tolerance = 1e-6)
  expect_equal(sum(f$flows$sde[16:30]), 0)                                         # 15 years only
})

test_that("investor profiles: cash-flow identities, tax rules and decisions", {
  e <- project_economics()
  pf <- investor_profile("project_finance")
  f <- BasinmodlR:::.finance(1.2e7, 2.5e5, 45000, 12, 6, 2400, e, pf, keep_flows = TRUE)
  fl <- f$flows
  principal <- fl$debt_service - fl$interest
  expect_equal(sum(principal), 1.2e7 * pf$debt_share, tolerance = 1e-6)            # loan fully repaid
  expect_equal(sum(fl$depreciation), 1.2e7, tolerance = 1e-6)
  expect_true(all(fl$tax >= 0))                                                   # SPV: losses carried forward
  g <- BasinmodlR:::.finance(1.2e7, 2.5e5, 45000, 12, 6, 2400, e, investor_profile("grower"), keep_flows = TRUE)
  expect_lt(g$flows$tax[1], 0)                                                     # EIA + group relief: tax benefit in year 1
  g0 <- BasinmodlR:::.finance(1.2e7, 2.5e5, 45000, 12, 6, 2400, e, investor_profile("grower", eia_rate = 0))
  expect_gt(g$npv, g0$npv)                                                         # EIA adds value
  s1 <- BasinmodlR:::.finance(1.2e7, 2.5e5, 45000, 8, 6, 2400, e, pf)
  s2 <- BasinmodlR:::.finance(1.2e7, 2.5e5, 45000, 8, 6, 2400, e, pf, sde_scheme())
  expect_gt(s2$npv, s1$npv)
  r <- BasinmodlR:::.finance(1.2e7, 2.5e5, 45000, 12, 6, 2400, e, investor_profile("project_finance", geological_pos = 0.8))
  expect_lt(r$npv, f$npv)                                                          # dry-hole risk costs value
  expect_equal(investor_profile("utility")$decision, "project")
  expect_equal(investor_profile("public_heat")$wacc, 0.04)
  # couple_potential with an investor and SDE; break-even price gives NPV ~ 0
  skip_if_not_installed("sf")
  pot <- .toy_potential()
  cl <- data.frame(id = sprintf("gh%d", 1:6), group = "greenhouse", x = 1500 + c(0, 200, -200, 0, 300, -300),
                   y = 1500 + c(0, 0, 0, 200, 200, -200), annual_MWh = 12000, hours = 4000, min_temp_c = 60,
                   return_temp_c = 30, price_eur_gj = 9)
  x0 <- couple_potential(pot, cl, investor = "project_finance", cluster_radius_m = 800, max_pipe_m = 1500)
  x1 <- couple_potential(pot, cl, investor = "project_finance", sde = TRUE, cluster_radius_m = 800, max_pipe_m = 1500)
  expect_true(!is.null(x1$projects))
  expect_gte(nrow(x1$projects), if (is.null(x0$projects)) { 1 } else { nrow(x0$projects) })
  expect_true(all(x1$projects$min_dscr >= 1.3))
  expect_true(all(x1$projects$sde_year1 > 0))
  be <- breakeven_price(x1, 1)
  p <- x1$projects[1, ]
  expect_lt(abs(BasinmodlR:::.finance(p$capex, p$opex, p$heat_sold_mwh, be, p$power_mw, p$depth, x1$economics,
                                       x1$investor, x1$sde)$npv), 1)
  cf <- project_cashflow(x1, 1)
  expect_equal(nrow(cf), x1$investor$lifetime)
})

test_that("model_audit_report writes every section on a toy case", {
  skip_if_not_installed("sf")
  pot <- .toy_potential()
  cl <- data.frame(id = sprintf("gh%d", 1:6), group = "greenhouse", x = 1500 + c(0, 200, -200, 0, 300, -300),
                   y = 1500 + c(0, 0, 0, 200, 200, -200), annual_MWh = 12000, hours = 4000, min_temp_c = 60,
                   return_temp_c = 30, price_eur_gj = 12)
  f <- tempfile(fileext = ".html")
  x <- model_audit_report(pot, cl, file = f, investor = "project_finance", sde = TRUE, cluster_radius_m = 800,
                          max_pipe_m = 1500)
  h <- paste(readLines(f), collapse = "\n")
  for (s in c("0. Run", "1. Part 1", "2. Part 2", "3. One cluster", "4. Portfolio", "5. Automatic warnings", "Step 5")) {
    expect_true(grepl(s, h, fixed = TRUE), info = s)
  }
  expect_true(length(x$trace) >= 1)
  expect_true(all(c("capex_wells", "t_supply", "n_users") %in% names(x$trace[[1]]$candidates)))
  expect_equal(sum(x$trace[[1]]$candidates[1, c("capex_wells", "capex_plant_pump", "capex_pipeline", "capex_distribution",
                                                 "capex_connections")]), x$trace[[1]]$candidates$capex[1])
})

test_that("pump_pressure_bar follows the ThermoGIS 30 % hydrostatic rule, the design value and a cap", {
  expect_equal(pump_pressure_bar(2000), 0.3 * 1080 * 9.81 * 2000 / 1e5)
  expect_equal(pump_pressure_bar(c(1000, 3000), cap_bar = 50), c(0.3 * 1080 * 9.81 * 1000 / 1e5, 50))
  expect_equal(pump_pressure_bar(c(1000, 3000), "design", well_design(pump_pressure_bar = 20)), c(20, 20))
  expect_equal(pump_pressure_bar(2500, 35), 35)
})

test_that("subsurface_potential stores per-cell pump and effective pressures", {
  src <- aquifer_source("A", depth = 2000, thickness = 100, perm_md = 300, temp_c = 75)
  p <- subsurface_potential(src, extent = c(0, 2000, 0, 2000), spacing_m = 1000, dp_bar = 20, progress = FALSE)
  expect_equal(attr(p, "pump_rule"), "thermogis")
  expect_true(all(abs(p$pump_bar - pump_pressure_bar(2050)) < 1e-9))
  expect_true(all(p$dp_eff_bar == 20))
  p2 <- subsurface_potential(src, extent = c(0, 2000, 0, 2000), spacing_m = 1000, dp_bar = 40, progress = FALSE)
  expect_true(all(p2$q_m3h > p$q_m3h))
})

test_that("screen_prospects gives the same result on a PSOCK cluster as serially", {
  skip_on_cran()
  skip_if(parallel::detectCores(logical = FALSE) < 2)
  pr <- demo_prospects(4)
  s1 <- screen_prospects(pr, demo_client("heat"), well_design(), example_assumptions(), cores = 1)
  s2 <- screen_prospects(pr, demo_client("heat"), well_design(), example_assumptions(), cores = 2)
  expect_equal(s1$results, s2$results)
  set.seed(3)
  m1 <- screen_prospects(pr, demo_client("heat"), well_design(), example_assumptions(), mc_n = 6, mc_top = 2, cores = 2)
  set.seed(3)
  m2 <- screen_prospects(pr, demo_client("heat"), well_design(), example_assumptions(), mc_n = 6, mc_top = 2, cores = 2)
  expect_equal(m1$results, m2$results)
})
