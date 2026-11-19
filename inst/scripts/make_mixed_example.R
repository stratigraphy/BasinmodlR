# Builds the SYNTHETIC mixed-client example in inst/examples (no real client data):
# greenhouses.gpkg  polygons, demand = 240 kWh/m2/yr of footprint, 4000 h, 60 degC, doublet site
# industry_lowT.gpkg  points, field GJ (annual), 6000 h, needs 90 degC (food, dairy), doublet site
# industry_highT.gpkg point, field GJ (annual), 6000 h, needs 120 degC (paper drying): cannot use these doublets
# housing.gpkg      points, field MWh (annual), 2500 h, 70 degC, demand only (no doublet site)
# study_area.gpkg   one polygon, used as a 'require' layer
# Two clusters: A near Katwijk/Wassenaar (good SLDND in ThermoGIS 2018), B east of Gouda (weak).
suppressMessages(library(sf))
set.seed(42)
out <- if (length(commandArgs(TRUE))) { commandArgs(TRUE)[1] } else { "inst/examples" }
sq <- function(x, y, a) {
  h <- sqrt(a) / 2
  st_polygon(list(rbind(c(x-h,y-h), c(x+h,y-h), c(x+h,y+h), c(x-h,y+h), c(x-h,y-h))))
}
cen <- rbind(A = c(77300, 463000), B = c(108000, 446500))
cen_names <- rownames(cen)
gh <- vector("list", length(cen_names))
for (j in seq_along(cen_names)) {
  k <- cen_names[j]
  n <- 14
  x <- cen[k, 1] + runif(n, -700, 700)
  y <- cen[k, 2] + runif(n, -700, 700)
  a <- round(runif(n, 4000, 15000))
  polys <- vector("list", n)
  for (m in seq_len(n)) {
    polys[[m]] <- sq(x[m], y[m], a[m])
  }
  gh[[j]] <- st_sf(name = sprintf("GH-%s%02d", k, 1:n), area_ha = a / 1e4, geometry = st_sfc(polys, crs = 28992))
}
gh <- do.call(rbind, gh)
ind <- st_sf(name = c("IND-A1 food", "IND-A2 paper", "IND-B1 dairy"), GJ = c(30000, 90000, 40000),
             process = c("low temperature", "high temperature", "low temperature"),
             geometry = st_sfc(st_point(cen["A", ] + c(300, -200)), st_point(cen["A", ] + c(-400, 350)),
                               st_point(cen["B", ] + c(200, 100)), crs = 28992))
hs <- st_sf(name = sprintf("HOUSING-%s", c("A1", "A2", "B1")), MWh = c(6000, 4000, 8000),
            geometry = st_sfc(st_point(cen["A", ] + c(100, 250)), st_point(cen["A", ] + c(-250, -300)),
                              st_point(cen["B", ] + c(-300, 0)), crs = 28992))
area <- st_sf(name = "study area", geometry = st_sfc(st_polygon(list(rbind(c(60000, 430000), c(125000, 430000),
              c(125000, 480000), c(60000, 480000), c(60000, 430000)))), crs = 28992))
dir.create(out, FALSE, TRUE)
for (f in c("greenhouses", "industry", "industry_lowT", "industry_highT", "housing", "study_area")) {
  unlink(file.path(out, paste0(f, ".gpkg")))
}
st_write(gh, file.path(out, "greenhouses.gpkg"), quiet = TRUE)
st_write(ind[ind$process == "low temperature", ], file.path(out, "industry_lowT.gpkg"), quiet = TRUE)
st_write(ind[ind$process == "high temperature", ], file.path(out, "industry_highT.gpkg"), quiet = TRUE)
st_write(hs, file.path(out, "housing.gpkg"), quiet = TRUE)
st_write(area, file.path(out, "study_area.gpkg"), quiet = TRUE)
cat("written to", out, "\n")
