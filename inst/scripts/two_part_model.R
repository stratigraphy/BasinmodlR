# The two-part model in R
#
# PART 1  subsurface_potential()  all subsurface data -> potential per grid cell and aquifer (no clients)
# PART 2  couple_potential()      potential x any client groups x constraints x economics
# -> which aquifer, location and demand make a paying project
#
# Usage: Rscript two_part_model.R <thermogis_folder> <public_layers_folder> <outdir>
suppressMessages({
  library(BasinmodlR)
  library(sf)
})
a <- commandArgs(TRUE)
tg  <- if (length(a) > 0) { a[1] } else { "D:/geothermal/thermogis_webmaps_TNO_RD_new" }
pub <- if (length(a) > 1) { a[2] } else { "D:/geothermal/NUON/Qgis/layers" }
out <- if (length(a) > 2) { a[3] } else { "D:/geothermal/two_part_example" }
dir.create(out, FALSE, TRUE)
ex <- system.file("examples", package = "BasinmodlR")

# Part 1: everything in the subsurface, once ####
# All aquifers of the ThermoGIS download; add your own grids with aquifer_source() or a CSV table.
# For the whole country use spacing_m = 1000 and no area (about 2 minutes, 29 layers).
pot <- subsurface_potential(list(tg), area = file.path(ex, "study_area.gpkg"), spacing_m = 1000, progress = TRUE)
pot
write_potential(pot, file.path(out, "potential.gpkg"))          # open in QGIS: layers 'potential' and 'cells'

# Part 2: couple to any client groups ####
# greenhouses_top10nl.gpkg: real greenhouse footprints from the open Top10NL (PDOK), merged into holdings, demand
# from the sector benchmark (about 240 kWh/m2/yr) -- open data, no client data; the other groups are synthetic.
clients <- list(
  client_layer(file.path(ex, "greenhouses_top10nl.gpkg"), "annual_MWh", "MWh", group = "greenhouse",
               sector = "greenhouse", id_field = "id"),                     # 60 degC in, 30 degC back, 10 EUR/GJ
  client_layer(file.path(ex, "industry_lowT.gpkg"), "GJ", "GJ", group = "industry 90C", hours = 6000,
               min_temp_c = 90, return_temp_c = 50, price_eur_gj = 12, id_field = "name"),
  client_layer(file.path(ex, "industry_highT.gpkg"), "GJ", "GJ", group = "industry 120C", hours = 6000,
               min_temp_c = 120, return_temp_c = 70, price_eur_gj = 12, id_field = "name"),
  client_layer(file.path(ex, "housing.gpkg"), "MWh", "MWh", group = "housing", hours = 2500,
               min_temp_c = 70, return_temp_c = 40, price_eur_gj = 18, id_field = "name"))
zones <- list(   # where a DOUBLET may not / should go
  constraint_layer(file.path(pub, "Nederland beschermde gebieden/natuur_shp/natura 2000.shp"), "natura2000"),
  constraint_layer(file.path(pub, "aardbevingen/aarbevingen_induced_RD_New.shp"), "induced_quakes", buffer_m = 1000),
  constraint_layer(file.path(pub, "Exploratie vergunningen - nlog/vergunningen_bestaand_Mei_2018_RD_new.shp"),
                   "licence_existing", "flag"))
for (s in c(0, 8)) {
  x <- couple_potential(pot, clients, zones, economics = project_economics(subsidy_eur_gj = s),
                        cluster_radius_m = 1000, max_pipe_m = 3000)
  cat("\n== production subsidy", s, "EUR/GJ\n")
  print(x)
  print(coupling_matrix(x, 10))                                  # which aquifer serves which demand (NPV, MEUR)
  write_coupling_gis(x, file.path(out, sprintf("coupling_subsidy%g.gpkg", s)))
  render_coupling_report(x, file.path(out, sprintf("coupling_subsidy%g.html", s)))
}
