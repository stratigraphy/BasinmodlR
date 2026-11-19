##BasinmodlR=group
##Geothermal network client screening=name
##Buildings=vector
##Streets=vector line
##Prospects=vector point
##Energy_centre=optional vector
##Building_demand_field=optional field Buildings
##Building_type_field=optional field Buildings
##Building_levels_field=optional field Buildings
##Building_year_field=optional field Buildings
##Map_top_depth_field=optional field Prospects
##Map_permeability_field=optional field Prospects
##Default_net_to_gross=number 1
##Default_salinity_ppm=number 100000
##Default_surface_temp_C=number 10.5
##Default_gradient_C_per_km=number 31
##Supply_temp_C=number 75
##Return_temp_C=number 40
##HX_approach_K=number 4
##Ground_temp_C=number 10
##Doublet_capacity_kW_limit_market=number 7000
##Geothermal_share_of_peak=number 0.55
##Min_building_demand_MWh=number 10
##Max_distance_from_centre_m=number 2000
##Min_linear_heat_density_MWh_per_m=number 1
##Mean_air_temp_C=number 10.5
##Air_temp_amplitude_C=number 7.5
##Design_air_temp_C=number -10
##Heat_price_per_GJ=number 30
##Fuel_price_per_GJ=number 45
##Pump_pressure_bar=number 20
##Monte_Carlo_realisations=number 0
##Cores=number 1
##Output_prospects=output vector
##Output_gpkg=output file gpkg
##Output_report=output html

# Couples heat demand at the surface to the subsurface: buildings -> demand -> routed network ->
# transmission main from each prospect -> sized doublet -> bottom-up cost -> ranking.
# Requires the R packages BasinmodlR, sf, terra.
library(BasinmodlR)
library(sf)
has <- function(x) !is.null(x) && !(is.character(x) && (length(x) != 1 || is.na(x) || !nzchar(x)))
map <- c()
if (has(Map_top_depth_field)) {
  map["top_depth"] <- Map_top_depth_field
}
if (has(Map_permeability_field)) {
  map["permeability_md"] <- Map_permeability_field
}
pr <- read_prospects_gis(Prospects, map = map,
        constants = list(ntg = Default_net_to_gross, salinity_ppm = Default_salinity_ppm,
                         surface_temp = Default_surface_temp_C, gradient_c_km = Default_gradient_C_per_km))
crs <- attr(pr, "crs")
fields <- c()
if (has(Building_type_field)) {
  fields["building"] <- Building_type_field
}
if (has(Building_levels_field)) {
  fields["levels"] <- Building_levels_field
}
if (has(Building_year_field)) {
  fields["start_date"] <- Building_year_field
}
plant <- if (has(Energy_centre)) { Energy_centre } else { NULL }
cl <- network_client_gis(Buildings, Streets, crs, plant = plant, fields = fields,
        demand_field = if (has(Building_demand_field)) { Building_demand_field } else { NULL },
        t_mean = Mean_air_temp_C, t_amplitude = Air_temp_amplitude_C, t_design = Design_air_temp_C,
        t_supply = Supply_temp_C, t_return = Return_temp_C, hx_approach = HX_approach_K, t_ground = Ground_temp_C,
        design_capacity_kW = if (Doublet_capacity_kW_limit_market > 0) { Doublet_capacity_kW_limit_market } else { NULL },
        geo_fraction = Geothermal_share_of_peak, min_demand_MWh = Min_building_demand_MWh,
        max_distance_m = Max_distance_from_centre_m, lhd_threshold = Min_linear_heat_density_MWh_per_m,
        finance = list(heat_price = Heat_price_per_GJ, fuel_price = Fuel_price_per_GJ))
print(cl)
s <- rank_prospects(screen_prospects(pr, cl, well_design(pump_pressure_bar = Pump_pressure_bar),
       example_assumptions(), mc_n = Monte_Carlo_realisations, cores = Cores))
write_network_results_gis(s, Output_gpkg)
Output_prospects <- st_read(Output_gpkg, layer = "prospects", quiet = TRUE)
render_client_report(s, Output_report)
