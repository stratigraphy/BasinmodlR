
library(BasinmodlR)
library(terra)
f <- "D:/geothermal/thermogis_webmaps_TNO_RD_new/"   # your ThermoGIS download
set.seed(1)
cl <- demo_denhaag_client(t_return = 40)
ref <- attr(cl, "ref")
c_rd <- wgs84_to_rd(52.0482961, 4.2766821)
tg <- thermogis_rasters(f, "SLDND", extent = c(c_rd$x-16000, c_rd$x+16000, c_rd$y-16000, c_rd$y+16000))
st <- layer_maps_from_thermogis(tg, aggregate = 6)   # 1.5 km cells
pr <- prospects_from_layer_maps(st, ref, half_width_m = 12000, salinity_ppm = 1e5, surface_temp = 10.5)
cat("prospects:", nrow(pr), "\n")
print(summary(pr[,c("top_depth","thickness","permeability_md","gradient_c_km")]))
print(table(pr$perm_basis))
print(table(pr$porosity_basis))
d <- well_design(skin_prod = -1, skin_inj = -1, pump_depth = 500, pump_efficiency = 0.6,
                 well_distance_m = 1300, p_min_bar = 2, p_max_bar = 35, shoe_fraction = 0.35)
a <- example_assumptions()
a$well_cost_coef <- c(2.2e-7, 7e-4, 2.5e-2)
a$well_cost_scaling <- 1.5
t0 <- Sys.time()
s <- rank_prospects(screen_prospects(pr, cl, d, a, mc_n = 40, mc_top = 3, cores = 2))
cat("screen", format(Sys.time() - t0), "\n")
saveRDS(list(s=s, pr=pr, st=st, tg=tg), "s_nl18.rds")
print(head(s$results[, intersect(c("id","rank","status","power_mw","production_temp","top_depth","thickness","permeability_md","utc_per_gj","npv_total"), names(s$results))], 8))
print(table(s$results$status))
