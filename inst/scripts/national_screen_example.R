# Portfolio screen with SYNTHETIC clients (random greenhouse-like clusters; no real client data)
# against the real ThermoGIS aquifers and public restriction layers.
# Usage: Rscript national_screen_example.R <thermogis_folder> <restriction_folder> <outdir>
args <- commandArgs(TRUE)
tg <- args[1]
rl <- args[2]
out <- args[3]
dir.create(out, FALSE, TRUE)
suppressMessages({
  library(BasinmodlR)
  library(sf)
})
set.seed(11)
# synthetic grower clusters: 60 clusters of 20-120 greenhouses around random centres in the west of NL
cen <- data.frame(x = runif(60, 65000, 135000), y = runif(60, 425000, 480000))
cl <- vector("list", nrow(cen))
for (i in seq_len(nrow(cen))) {
  n <- sample(20:120, 1)
  cl[[i]] <- data.frame(x = cen$x[i] + rnorm(n, 0, 600), y = cen$y[i] + rnorm(n, 0, 600),
                        MWh = round(rlnorm(n, log(6000), 0.7)))
}
cl <- do.call(rbind, cl)
cl$name <- sprintf("synthetic-%04d", seq_len(nrow(cl)))
cls <- st_as_sf(cl, coords = c("x", "y"), crs = 28992, remove = FALSE)
zones <- list(
  induced_quakes = file.path(rl, "aardbevingen/aarbevingen_induced_RD_New.shp"),
  licence_existing = file.path(rl, "Exploratie vergunningen - nlog/vergunningen_bestaand_Mei_2018_RD_new.shp"),
  licence_applied = file.path(rl, "Exploratie vergunningen - nlog/vergunningen_aangevraagd_Mei_2018_RD_new.shp"),
  natura2000 = file.path(rl, "Nederland beschermde gebieden/natuur_shp/natura 2000.shp"),
  national_park = file.path(rl, "Nederland beschermde gebieden/natuur_shp/nationale_parken.shp"))
run <- function(...) screen_clients_gis(cls, tg, demand_field = "MWh", id_field = "name", zones = zones,
                                        sector = "greenhouse", min_mwth = 2, min_perm_md = 50, ...)
res <- list(
  `licences excluded` = run(licence_mode = "exclude"),
  `licences allowed (partners)` = run(licence_mode = "include"),
  `+ best geology within 1 km` = run(licence_mode = "exclude", search_radius_m = 1000),
  `same layer for all criteria` = run(licence_mode = "exclude", same_layer = TRUE))
res_names <- names(res)
summ <- vector("list", length(res_names))
for (i in seq_along(res_names)) {
  n <- res_names[i]
  summ[[i]] <- data.frame(variant = n, pass = sum(res[[n]]$passes),
                          demand_mw = round(sum(res[[n]]$demand_mw[res[[n]]$passes]), 1))
}
summ <- do.call(rbind, summ)
print(summ)
saveRDS(list(res = res, summ = summ, cls = cls), file.path(out, "national_example.rds"))
x <- res[[1]]
write_client_screen_gis(x, file.path(out, "national_example.gpkg"))
render_client_screen_report(x, file.path(out, "national_example_report.html"))
print(x)
