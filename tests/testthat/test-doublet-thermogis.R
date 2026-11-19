# Regression checks of the doublet engine (from the stand-alone test scripts of geothermdoublet)

ok <- function(label, condition) {
  testthat::expect_true(isTRUE(condition), label = label)
}
near <- function(a, b, tol = 1e-6) isTRUE(abs(a - b) <= tol * max(1, abs(b)))

test_that("ThermoGIS readers and coordinate conversion", {
  # RD New <-> WGS84
  o <- rd_to_wgs84(155000, 463000)
  ok("RD origin maps to Amersfoort", near(o$lat, 52.15517440, 1e-9) &&
                                     near(o$lon, 5.38720621, 1e-9))
  r0 <- wgs84_to_rd(52.15517440, 5.38720621)
  ok("Amersfoort maps to the RD origin", abs(r0$x - 155000) < 0.01 &&
                                         abs(r0$y - 463000) < 0.01)
  pts <- data.frame(lat = c(52.08, 53.20, 51.44, 52.37, 50.85),
                    lon = c(4.30, 5.80, 5.48, 4.89, 5.69))
  rr <- wgs84_to_rd(pts$lat, pts$lon)
  bb <- rd_to_wgs84(rr$x, rr$y)
  ok("round trip across the country within ~0.2 m",
     all(abs(bb$lat - pts$lat) < 2e-6 & abs(bb$lon - pts$lon) < 3e-6))
  hav <- function(a1, o1, a2, o2) {
    r <- pi / 180
    d <- sin((a2 - a1) * r / 2)^2 +
      cos(a1 * r) * cos(a2 * r) * sin((o2 - o1) * r / 2)^2
    2 * 6371008.8 * asin(sqrt(d))
  }
  dr <- sqrt(diff(rr$x[1:2])^2 + diff(rr$y[1:2])^2)
  dh <- hav(pts$lat[1], pts$lon[1], pts$lat[2], pts$lon[2])
  # A spherical great circle cannot resolve better than ~0.2 % here: the
  # Bessel ellipsoid's meridian curvature at 52.6 N exceeds the mean radius.
  ok("RD distances agree with great-circle distances to 0.3 %",
     abs(dr / dh - 1) < 3e-3)
  ok("RD x increases eastwards", rr$x[2] > rr$x[1])
  ok("RD y increases northwards", rr$y[2] > rr$y[1])

  # NetCDF-3 reader against SciPy
  TG <- system.file("extdata", "thermogis", package = "BasinmodlR")
  if (!dir.exists(TG)) {
    cat("  (bundled ThermoGIS grids missing; skipping)\n")
  } else {
    base <- file.path(TG, "SLDN_STACKED", "BaseCase")
    nc <- read_netcdf3(file.path(base, "SLDN_STACKED_temperature.nc"))
    ok("dimensions read", nc$dims[["x"]] == 113 && nc$dims[["y"]] == 128)
    ok("CRS variable carries RD New",
       grepl("28992", nc$vars$oblique_stereographic$attributes$crs_wkt))
    g <- read_raster_any(file.path(base, "SLDN_STACKED_temperature.nc"))
    ok("x and y increase", !is.unsorted(g$x) && !is.unsorted(g$y))
    ok("1 km cells", near(g$cell, 1000))
    ok("valid-cell count matches SciPy", sum(is.finite(g$z)) == 4119)
    ok("grid sum matches SciPy", near(sum(g$z, na.rm = TRUE), 289445.2452, 1e-7))
    ok("cell value matches SciPy",
       near(grid_value(g, 80000, 452000), 94.721848, 1e-7))
    for (nm in c("permeability_p50", "depth")) {
      gg <- read_raster_any(file.path(base, paste0("SLDN_STACKED_", nm, ".nc")))
      ref <- c(permeability_p50 = 82.864517, depth = 2125.660645)[[nm]]
      ok(paste(nm, "matches SciPy"), near(grid_value(gg, 80000, 452000), ref, 1e-7))
    }
    ok("fill values become NA", any(is.na(g$z)) && min(g$z, na.rm = TRUE) > -1000)
    ok("non-NetCDF input is refused",
       inherits(try(read_netcdf3(system.file("DESCRIPTION", package = "BasinmodlR")), silent = TRUE),
                "try-error"))

    # ThermoGIS folders
    ok("aquifer listing finds SLDN_STACKED", "SLDN_STACKED" %in% thermogis_aquifers(TG))
    tg <- read_thermogis_aquifer(TG, "SLDN_STACKED")
    ok("base case reads all eleven layers", length(tg) == 11)
    ok("base case excludes heat-pump files",
       !grepl("_HP", tg$power_p50$name))
    tgh <- read_thermogis_aquifer(TG, "SLDN_STACKED", case = "HP")
    ok("heat-pump case reads the _HP files", grepl("_HP$", tgh$power_p50$name))
    ok("missing aquifer gives a helpful error",
       grepl("Available aquifers",
             tryCatch(read_thermogis_aquifer(TG, "NOPE"), error = conditionMessage)))
    v <- thermogis_at(tg, c(80000, 1e7), c(452000, 1e7))
    ok("point lookup returns every property", all(names(tg) %in% names(v)))
    ok("outside the grid gives NA", is.na(v$temperature[2]))

    a <- aquifer_from_thermogis(v[1, ], salinity = 0.1, well_distance = 1500)
    ok("transmissivity = k x H x N/G",
       near(transmissivity(a$aquifer$permeability, a$aquifer$thickness,
                           a$aquifer$ntg),
            mdarcy_to_m2(v$permeability_p50[1]) * v$thickness_p50[1] *
              v$net_to_gross[1], 1e-12))
    ok("geotherm reproduces ThermoGIS temperature at mid-aquifer",
       near(temperature_at(a$geotherm, v$depth[1] + v$thickness_p50[1] / 2),
            v$temperature[1], 1e-9))
    ok("missing ThermoGIS values are refused",
       inherits(try(aquifer_from_thermogis(list(depth = 2000), 0.1, 1500),
                    silent = TRUE), "try-error"))
  }

  # Grids, sampling and QGIS exchange
  sg <- structure(list(x = c(0, 10, 20), y = c(0, 10), cell = 10, crs = "EPSG:28992",
                       z = matrix(c(1, 2, 3, 4, 5, 6), 3, 2)), class = "gd_grid")
  ok("nearest sampling", near(grid_value(sg, 9, 1), 2))
  ok("bilinear sampling interpolates", near(grid_value(sg, 5, 5, "bilinear"), 3))
  ok("sampling outside is NA", is.na(grid_value(sg, 100, 100)))
  tf <- tempfile(fileext = ".asc")
  sg2 <- sg
  sg2$z[2, 2] <- NA
  write_ascii_grid(sg2, tf)
  rb <- read_ascii_grid(tf)
  ok("ASCII grid round trip keeps values",
     isTRUE(all.equal(rb$z[!is.na(rb$z)], sg2$z[!is.na(sg2$z)])))
  ok("ASCII grid round trip keeps NA", is.na(rb$z[2, 2]))
  ok("ASCII grid round trip keeps geometry", near(rb$x[1], 0) && near(rb$cell, 10))
  ok("a .prj is written for QGIS", file.exists(sub("\\.asc$", ".prj", tf)))
  ok("unsupported raster formats are refused",
     inherits(try(read_raster_any("x.jpg"), silent = TRUE), "try-error"))
  tw <- tempfile(fileext = ".csv")
  write_wkt_csv(tw, edges = data.frame(x0 = 0, y0 = 0, x1 = 1, y1 = 1, dn = 100),
                keep = "dn")
  ww <- utils::read.csv(tw)
  ok("WKT linestrings for QGIS", grepl("^LINESTRING", ww$wkt[1]) && ww$dn == 100)
  ref <- project_lonlat(4.27, 52.05)
  lr <- local_to_rd(0, 0, ref)
  dd <- wgs84_to_rd(52.05, 4.27)
  ok("local coordinates map onto RD New", abs(lr$x - dd$x) < 0.01 &&
                                          abs(lr$y - dd$y) < 0.01)

  # Age-based demand
  b <- data.frame(demand_MWh_yr = c(10, 10, 10, 10),
                  start_date = c("1930", "1966-05", "2020", NA))
  ba <- adjust_demand_by_age(b, breaks = c(1945, 1975), factors = c(1.2, 1, 0.5))
  ok("pre-war stock scaled up", near(ba$demand_MWh_yr[1], 12))
  ok("partial OSM dates are parsed", ba$year[2] == 1966 && near(ba$demand_MWh_yr[2], 10))
  ok("new stock scaled down", near(ba$demand_MWh_yr[3], 5))
  ok("unknown year leaves demand unchanged", near(ba$demand_MWh_yr[4], 10))

  # Market sized to a source
  mkway <- function(id, xs, ys) {
    data.frame(osm_id = id, highway = "residential", name = "",
               seq = seq_along(xs) - 1, x = xs, y = ys)
  }
  gl <- build_street_graph(mkway(1, seq(0, 1000, 100), rep(0, 11)),
                           max_edge_length = 100)
  o0 <- which(abs(gl$nodes$x) < 1e-6)
  xs <- seq(100, 1000, 100)
  nodes <- integer(length(xs))
  for (i in seq_along(xs)) {
    nodes[i] <- which(abs(gl$nodes$x - xs[i]) < 1e-6)
  }
  dem <- c(400, 350, 300, 250, 200, 150, 100, 60, 30, 10)
  sm <- select_market_for_capacity(gl, o0, nodes, dem, annual_target_MWh = 1300)
  ok("selected demand is near the target", abs(sm$annual_MWh - 1300) / 1300 < 0.25)
  ok("the nearest, densest clients are chosen first", all(sm$keep[1:3]))
  ok("the far, thin tail is dropped", !sm$keep[10])
  big <- select_market_for_capacity(gl, o0, nodes, dem, annual_target_MWh = 1e6)
  ok("a source bigger than the market takes everything", all(big$keep))
})
