# Using BasinmodlR from QGIS

Three routes, from simplest to most integrated. In every case your data stay in
QGIS formats (GeoPackage, shapefile, GeoTIFF) and the results come back as a
GeoPackage / GeoTIFF with the same CRS.

## 1. Export from QGIS, run in R, load the result
1. Export prospects as a point GeoPackage (or polygons - centroids are used), with one field per
   property: `top_depth, thickness, permeability_md, ntg, salinity_ppm, surface_temp, gradient_c_km`
   (other field names can be mapped, see `read_prospects_gis(map=)`). Or give single-band GeoTIFFs
   per property.
2. In R:
   ```r
   library(BasinmodlR)
   pr <- read_prospects_gis("prospects.gpkg", map = c(top_depth = "Z_TOP"))
   loc <- client_location_gis("client.gpkg", pr)
   cl <- do.call(client_heat_demand, c(list(name = "Client", ...), loc))
   s  <- rank_prospects(screen_prospects(pr, cl, well_design(), example_assumptions()))
   write_results_gis(s, "result.gpkg")            # layers: BasinmodlR_results, client
   results_to_raster(s, "score", "score.tif")     # optional
   ```
3. Add `result.gpkg` to QGIS; style `BasinmodlR_results` by `score`, `rank` or `meets_criteria`.

## 2. JSON configuration + command line (any client type)
Copy `scripts/example_config.json`, edit paths and parameters (client `type` can be `heat`,
`investor` or `report`), then run

    Rscript geothermal_cli.R my_config.json

from a terminal, or call it from a QGIS Python Processing script / a plain QGIS "Execute" step
via `subprocess`. Outputs (GeoPackage, rasters, HTML report) are written to the paths in the file.

## 3. Processing Toolbox (R Provider plugin)
Install the "Processing R Provider" plugin, add `qgis/BasinmodlR_heat_screen.rsx` to the R scripts
folder, and run **BasinmodlR > Geothermal heat-demand screening** from the Processing Toolbox:
pick your prospect layer and client point layer, set the parameters, and the ranked result is
added to the project. (Economics use illustrative defaults in this script; edit it, or use route 2,
to set local costs.)

## CRS notes
Use a projected CRS in metres for spacing and distance. If your layers are geographic (EPSG:4326)
distances to the client use great-circle formulae; set `"crs": "EPSG:xxxx"` in the config `input` block
to reproject on reading. Layers without a CRS are refused.

## Tested in QGIS

Both scripts were run through the real Processing R Provider (QGIS 3.34 LTR, plugin 4.1.0,
headless on Linux) and the output rasters / GeoPackage / HTML report were written and checked
(the layer-potential raster equals a direct `potential_map()` run to 2e-7 MW). Not yet tried
on a Windows desktop QGIS; if something differs there, send the Processing log.

What the provider does that matters for the scripts:

* Raster inputs reach R as `raster::brick` objects, not file paths. `layer_stack()` accepts them.
* Outputs are R objects assigned to the output name (`Output_power_MW <- ...`); the provider
  writes them. Output parameters cannot be `optional`, so all three power rasters and the
  HTML report are always written.
* Vector inputs arrive as `sf` objects. Optional inputs left empty are `NULL`.
* The algorithm id is derived from the display name (`r:geothermallayerpotentialrasterinrasterout`);
  use it in `processing.run()` / the Python console.
* Libraries load from the R user library, so install BasinmodlR, terra, sf there.
* Prospect layers need the columns `top_depth, thickness, permeability_md, temperature, ntg,
  salinity_ppm, surface_temp, gradient_c_km` (or map fields in the dialog).

## User guide

The package vignette "From observations to project cost" (`vignette("geothermal_project", package = "BasinmodlR")`)
walks through the whole chain in R; the QGIS tools run the same functions. Each `.rsx` has a `.rsx.help` file next to it
that fills the help panel of the dialog; copy both into your R scripts folder.

## Third tool: network client screening

`BasinmodlR_network_screen.rsx` (+ `.rsx.help`) couples surface heat demand to the subsurface from QGIS layers:
buildings and streets in, ranked prospects, connected buildings, distribution network and routed transmission
mains out. In R: `network_client_gis()`, `screen_prospects()`, `write_network_results_gis()`.
The layer-potential tool also accepts a base-depth raster (thickness = base - top).

## Fourth tool: portfolio screening (any clients, any constraints)

`Geothermal portfolio screening (nationwide)` (`BasinmodlR_portfolio_screen.rsx`) screens thousands of clients at
once, after the 2018 NUON model, but nothing in it is tied to greenhouses or to particular restriction layers:

* **Client layers** (one or more): every layer is a client group (greenhouses, industry, hospitals, pools, housing,
  network substations ...). Per group, comma-separated in layer order: demand field or a constant, unit
  (`MWh`, `GJ`, `MW`, `kWh_m2` of polygon area), full-load hours, required supply temperature, and whether a doublet
  may be placed there (`yes`) or the group only adds demand (`no`).
* **Pooling**: a site passes if it takes the stated share of the doublet alone or together with clients of *any* group
  within the group radius. A neighbour only counts if the temperature available at the site meets its requirement
  (a 120 degC industrial client does not help a 75 degC doublet). The output column `group_mix` shows the pooled MW per group.
* **Constraint layers**: any number of `Exclude` layers (removed), `Flag` layers (kept, marked in `flagged_by`) and
  `Require` layers (site must lie inside one / all), each with an optional name and buffer. Licences, nature areas,
  water protection, earthquakes etc. are just layers you put in the slot that matches what you want them to do.
* Every aquifer of the ThermoGIS download is sampled at every site; best power / lowest cost / highest temperature and
  permeability over the layers (or all in one layer). Optional: best geology within a search radius.

In R: `screen_clients_gis(list(client_layer(...), client_layer(...)), folder, zones = list(constraint_layer(...)))`,
or step by step `client_table()`, `sample_aquifers()`, `summarise_aquifers()`, `exclusion_zones()`, `screen_clients()`,
`client_funnel()`. Outputs: sites layer (loaded into QGIS), a GeoPackage (`clients`, `funnel`) and an HTML summary.
The ThermoGIS folder may be the download folder itself, a file in it or one aquifer folder (`resolve_thermogis_folder()`).

## The two-part model (recommended): tools 1 and 2

**Part 1 - `Geothermal 1 - subsurface potential (all layers)`** (`BasinmodlR_subsurface_potential.rsx`).
Feeds ALL subsurface data into one grid: every aquifer of the ThermoGIS download plus any extra layers you list in a
CSV (`name, depth, thickness, perm_md, temp_c[, ntg, salinity_ppm]`, each a raster path or a number). Per grid cell
and aquifer it stores depth, thickness, permeability, temperature, flow (closed-form screen calibrated on the full
doublet engine), well cost and pump power. No client enters, so it is run once (nationally at 1 km in about two
minutes) and saved as a GeoPackage (`potential`, `cells`, `meta`).

**Part 2 - `Geothermal 2 - couple potential to clients (find paying projects)`** (`BasinmodlR_couple_potential.rsx`).
Takes that GeoPackage and any client groups (each with demand, full-load hours, required supply temperature,
return temperature and heat price). For every cluster of nearby clients it tries every allowed grid cell within
pipeline reach and every aquifer under it: power from the flow and the clients' own return temperature, heat sold on
the pooled load-duration curve, capex (wells, pump, plant, pipeline, distribution, connections), opex, revenue,
NPV, IRR and levelised cost. The best combinations become projects (greedy by NPV, doublets kept apart, large
clusters can take several doublets). Constraint layers (exclude / flag / require) act on the doublet location.
Outputs: `projects`, `links`, `clients` (status and best option), `options` (best per demand cluster and aquifer),
`doublet_cells`, and an HTML report with the aquifer-by-demand NPV matrix.

In R: `subsurface_potential()` -> `write_potential()` / `read_potential()` -> `couple_potential()` ->
`write_coupling_gis()`, `render_coupling_report()`, `coupling_matrix()`; see `inst/scripts/two_part_model.R`.
