# Mixed client groups + free constraint layers (SYNTHETIC clients from inst/examples; no real client data).
# Usage: Rscript mixed_clients_example.R <thermogis_folder> [<public_layers_folder>] [<outdir>]
# <public_layers_folder>: the NUON\Qgis\layers folder with natura 2000, induced earthquakes, licences (optional)
suppressMessages({
  library(BasinmodlR)
  library(sf)
})
a <- commandArgs(TRUE)
tg <- a[1]
pub <- if (length(a) > 1) { a[2] } else { "" }
out <- if (length(a) > 2) { a[3] } else { "." }
ex <- system.file("examples", package = "BasinmodlR")
groups <- list(
  client_layer(file.path(ex, "greenhouses.gpkg"), 240, "kWh_m2", group = "greenhouse", sector = "greenhouse", id_field = "name"),
  client_layer(file.path(ex, "industry_lowT.gpkg"), "GJ", "GJ", group = "industry 90C", hours = 6000, min_temp_c = 90, id_field = "name"),
  client_layer(file.path(ex, "industry_highT.gpkg"), "GJ", "GJ", group = "industry 120C", hours = 6000, min_temp_c = 120, id_field = "name"),
  client_layer(file.path(ex, "housing.gpkg"), "MWh", "MWh", group = "housing", hours = 2500, min_temp_c = 70, site = FALSE, id_field = "name"))
zones <- list(constraint_layer(file.path(ex, "study_area.gpkg"), "study_area", "require"))
if (nzchar(pub)) {
  zones <- c(zones, list(
  constraint_layer(file.path(pub, "Nederland beschermde gebieden/natuur_shp/natura 2000.shp"), "natura2000", "exclude"),
  constraint_layer(file.path(pub, "aardbevingen/aarbevingen_induced_RD_New.shp"), "induced_quakes", "exclude", 1000),
  constraint_layer(file.path(pub, "Exploratie vergunningen - nlog/vergunningen_bestaand_Mei_2018_RD_new.shp"), "licence_existing", "flag")))
}
x <- screen_clients_gis(groups, tg, zones = zones, sector = "custom", min_mwth = 2, max_utc = 30, min_perm_md = 50,
                        min_share = 0.25, group_radius_m = 800, file = file.path(out, "mixed_example.gpkg"))
print(x)
print(head(as.data.frame(x)[, c("id", "group", "demand_mw", "group_mw", "group_mix", "best_mwth", "max_temp_c", "fail", "flagged_by")], 15))
render_client_screen_report(x, file.path(out, "mixed_example_report.html"))
