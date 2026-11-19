##BasinmodlR=group
##Geothermal 1 - subsurface potential (all layers)=name
##ThermoGIS_folder=optional folder
##Aquifers_comma_separated=optional string
##Extra_aquifers_table=optional file
##Area_of_interest=optional vector
##Grid_spacing_m=number 1000
##Reference_return_temp_C=number 30
##Pump_pressure_rule=enum literal thermogis;design;fixed thermogis
##Fixed_pump_pressure_bar=number 30
##Pump_pressure_cap_bar_0_none=number 0
##Skin_producer=number -1
##Skin_injector=number -1
##Overpressure_bar_0_calibrate=number 0
##Output_potential=output file gpkg
##Output_cells=output vector

# PART 1 of the two-part model: what the subsurface can deliver, independent of any client.
# All aquifers of the ThermoGIS download (and any extra layers in the table) are sampled on one grid; per cell and
# aquifer: depth, thickness, permeability, temperature, flow, well cost and pump power. Couple it to clients with
# "Geothermal 2 - couple potential to clients". Requires the R packages BasinmodlR, sf, terra.
library(BasinmodlR)
library(sf)
has <- function(x) !is.null(x) && length(x) > 0 && !(is.character(x) && (is.na(x[1]) || !nzchar(trimws(x[1]))))
src <- list()
if (has(ThermoGIS_folder)) {
  aq <- if (has(Aquifers_comma_separated)) { trimws(strsplit(Aquifers_comma_separated, ",")[[1]]) } else { NULL }
  src <- c(src, thermogis_sources(ThermoGIS_folder, aq))
}
if (has(Extra_aquifers_table)) {
  src <- c(src, aquifer_sources_table(Extra_aquifers_table))
}
if (!length(src)) {
  stop("Give a ThermoGIS folder and/or an extra aquifers table.")
}
area <- if (has(Area_of_interest) && inherits(Area_of_interest, "sf")) { Area_of_interest } else { NULL }
rule <- if (is.numeric(Pump_pressure_rule)) { c("thermogis", "design", "fixed")[Pump_pressure_rule + 1] } else { Pump_pressure_rule }
pp <- if (identical(rule, "fixed")) { Fixed_pump_pressure_bar } else { rule }
des <- well_design(skin_prod = Skin_producer, skin_inj = Skin_injector, pump_pressure_bar = Fixed_pump_pressure_bar)
pot <- subsurface_potential(src, area = area, spacing_m = Grid_spacing_m, t_ref_return = Reference_return_temp_C,
                            design = des, pump_pressure = pp,
                            pump_cap_bar = if (Pump_pressure_cap_bar_0_none > 0) { Pump_pressure_cap_bar_0_none } else { Inf },
                            dp_bar = if (Overpressure_bar_0_calibrate > 0) { Overpressure_bar_0_calibrate } else { NULL },
                            progress = TRUE)
print(pot)
write_potential(pot, Output_potential)
Output_cells <- st_read(Output_potential, layer = "cells", quiet = TRUE)
