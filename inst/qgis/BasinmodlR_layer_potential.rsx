##BasinmodlR=group
##Geothermal layer potential (raster in, raster out)=name
##Depth_to_top_m=raster
##Base_depth_raster=optional raster
##Thickness_raster=optional raster
##Thickness_m_if_no_raster=number 80
##Lithology_codes_raster=optional raster
##Code_1=string sandstone
##Code_2=string shaly_sandstone
##Code_3=string shale
##Porosity_raster=optional raster
##Permeability_mD_raster=optional raster
##Temperature_C_raster=optional raster
##Uplift_m_raster=optional raster
##Default_lithology=string sandstone
##Gradient_C_per_km=number 31
##Surface_temp_C=number 10
##Salinity_ppm=number 100000
##Injection_temp_C=number 40
##Pump_pressure_bar=number 20
##Output_power_MW=output raster
##Output_power_P90_MW=output raster
##Output_power_P10_MW=output raster

# Requires the QGIS "Processing R Provider" plugin and the R packages
# BasinmodlR, terra.  Only Depth_to_top_m is mandatory; whatever is missing is
# calculated: lithology -> default, porosity -> compaction law at maximum burial (uplift) or
# current depth, permeability -> lithology + porosity, temperature -> gradient.
library(BasinmodlR)
# rasters arrive as raster::brick objects (length > 1): treat any non-NULL, non-empty-string as supplied
has <- function(x) !is.null(x) && !(is.character(x) && (length(x) != 1 || is.na(x) || !nzchar(x)))
f <- function(x) if (has(x)) { x } else { NULL }
codes <- c("1" = Code_1, "2" = Code_2, "3" = Code_3)
st <- layer_stack(Depth_to_top_m,
                  if (has(Thickness_raster)) { Thickness_raster } else if (has(Base_depth_raster)) { NULL } else { Thickness_m_if_no_raster },
                  lithology = f(Lithology_codes_raster), lith_codes = codes,
                  porosity = f(Porosity_raster), perm_md = f(Permeability_mD_raster),
                  temp_c = f(Temperature_C_raster), uplift_m = f(Uplift_m_raster),
                  base_depth = f(Base_depth_raster))
x <- potential_map(st, t_inj = Injection_temp_C, design = well_design(pump_pressure_bar = Pump_pressure_bar),
                   gradient_c_km = Gradient_C_per_km, surface_temp = Surface_temp_C,
                   salinity_ppm = Salinity_ppm, default_lithology = Default_lithology)
print(x)
# Processing R convention: assign raster objects to the output names; the provider writes them.
Output_power_MW     <- potential_raster(x, "power_mw")
Output_power_P90_MW <- potential_raster(x, "power_low_mw")
Output_power_P10_MW <- potential_raster(x, "power_high_mw")
library(terra)   # attach last so the provider's writeRaster() is terra's
