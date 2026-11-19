##BasinmodlR=group
##Geothermal heat-demand screening=name
##Prospects=vector point
##Client=vector point
##Output=output vector
##Output_report=output html
##Map_top_depth_field=optional field Prospects
##Map_permeability_field=optional field Prospects
##Peak_demand_MW=number 12
##Annual_demand_GWh=number 50
##Supply_temp_C=number 65
##Return_temp_C=number 35
##HX_approach_K=number 3
##Max_doublets=number 3
##Target_coverage=number 0.8
##Pipeline_cost_M_per_km=number 1
##Pipe_loss_K_per_km=number 0.2
##Pipe_loss_fraction_per_km=number 0.005
##Heat_price_per_GJ=number 14
##Alt_heat_cost_per_GJ=number 30
##Pump_pressure_bar=number 20
##Monte_Carlo_realisations=number 0
##Cores=number 1

# Requires the QGIS "Processing R Provider" plugin and the R packages
# BasinmodlR, sf.  Economics use example_assumptions():
# edit below (or use the JSON route) to set local costs and tax.
library(BasinmodlR)
library(sf)
map <- c()
if (!is.null(Map_top_depth_field) && nzchar(Map_top_depth_field)) {
  map["top_depth"] <- Map_top_depth_field
}
if (!is.null(Map_permeability_field) && nzchar(Map_permeability_field)) {
  map["permeability_md"] <- Map_permeability_field
}
pr  <- read_prospects_gis(Prospects, map = map)
loc <- client_location_gis(Client, pr)
cl  <- do.call(client_heat_demand, c(list(name = "QGIS client", peak_mw = Peak_demand_MW,
  annual_gwh = Annual_demand_GWh, supply_temp = Supply_temp_C, return_temp = Return_temp_C,
  hx_approach = HX_approach_K, max_doublets = Max_doublets, target_coverage = Target_coverage,
  pipeline_cost_per_km = Pipeline_cost_M_per_km, pipeline_loss_k_per_km = Pipe_loss_K_per_km,
  pipeline_loss_frac_per_km = Pipe_loss_fraction_per_km, heat_price = Heat_price_per_GJ,
  alt_heat_cost = Alt_heat_cost_per_GJ), loc))
s <- rank_prospects(screen_prospects(pr, cl, well_design(pump_pressure_bar = Pump_pressure_bar),
       example_assumptions(), mc_n = Monte_Carlo_realisations, cores = Cores))
tmp <- tempfile(fileext = ".gpkg")
write_results_gis(s, tmp)
Output <- st_read(tmp, layer = "BasinmodlR_results", quiet = TRUE)
if (!is.null(Output_report) && nzchar(Output_report)) {
  render_client_report(s, Output_report)
}
