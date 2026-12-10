# BasinmodlR <a href="https://github.com/stratigraphy/BasinmodlR"><img src="man/figures/logo.png" align="right" height="139" alt="BasinmodlR hex sticker" /></a>

[![R-CMD-check](https://github.com/stratigraphy/BasinmodlR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/stratigraphy/BasinmodlR/actions/workflows/R-CMD-check.yaml)
[![CRAN status](https://www.r-pkg.org/badges/version/BasinmodlR)](https://CRAN.R-project.org/package=BasinmodlR)
[![License: GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](DESCRIPTION)

**One-dimensional (1D) sedimentary basin burial, compaction and thermal history modelling, carried all the way through to geothermal doublet physics, street-routed heat networks and project valuation in R.**

BasinmodlR is built for geologists, stratigraphers and geothermal analysts who want a transparent, scriptable workflow from a stratigraphic column or subsurface grid to hydrocarbon maturity and geothermal project economics. Describe a basin with two small tables (one row per stratigraphic unit, one row per erosion event) to reconstruct irreversible compaction, steady-state conductive geotherms with radiogenic heat production, hydrocarbon generation windows and petroleum system event charts. Carry the same reservoir properties — or well logs, boreholes, gridded maps and ThermoGIS rasters — through a DoubletCalc-compatible doublet engine, Monte Carlo uncertainty, OpenStreetMap heat-network routing and investor-specific cash flows.

Everything runs locally in R, from the command line, through a built-in **Shiny application** (`run_app()`), or directly inside **QGIS** via the included Processing Toolbox scripts (`inst/qgis`).

![Burial path, conductive temperature field, isotherms and hydrocarbon generation windows of the Huy section (Condroz Inlier, Belgium)](man/figures/README-basin.png)

## What it does

| Module | Capabilities & key functions |
|---|---|
| **1D Basin Modelling** | Irreversible exponential porosity-depth compaction, automatic deposition/erosion/hiatus timelines, grain (solid) thicknesses, steady-state layered conductive geotherm with radiogenic heat production (Allen & Allen, 2013); composite burial/temperature/generation-window plots and petroleum system event charts (`run_basin_model()`, `plot_basin_model()`, `plot_event_chart()`, datasets `condroz`, `brabant`, `ardennes`) |
| **Reservoir & Subsurface** | Build aquifer prospects from a 1D basin model (`layers_from_basin_model()`), a lithology layer table (`project_reservoir()`, `lithology_table()`), sonic/porosity-permeability well-log calibration (`sonic_to_porosity()`, `fit_poroperm()`, `calibrate_prospects()`), borehole interpolation (`prospects_from_boreholes()`), gridded maps (`prospects_from_grid()`, `layer_stack()`), or ThermoGIS NetCDF rasters (`read_thermogis_aquifer()`) |
| **Geothermal Doublet & Uncertainty** | Full DoubletCalc-style doublet engine (Van Wees et al., 2012) with brine properties (Batzle & Wang, 1992), multi-section deviated well hydraulics, pressure balance, pump-pressure sweeps, COP matching, fast closed-form screening (`screen_mwth()`) and split-triangular Monte Carlo uncertainty (`doublet_spec()`, `doublet_simulate()`, `doublet_pump_sweep()`, `doublet_monte_carlo()`, `project_doublet()`) |
| **Heat Demand & Street Networks** | Multi-sector client groups (greenhouses, housing, industry, district heating), OpenStreetMap building classification and age-adjusted demand estimation, load-duration curves, street-graph shortest-path routing, density pruning and EN 253 pipe sizing (`project_demand()`, `project_network()`, `read_osm_buildings()`, `read_osm_streets()`, `estimate_demand()`, `design_network()`, `map_network()`) |
| **Costs, Subsidies & Valuation** | Design-driven CAPEX (wells, plant, pumps, mains, connections), OPEX, pooled load-duration heat sales, country/company presets (`project_setup()`), Dutch SDE++ (`sde_scheme()`) and generic investment grants / production premiums (`subsidy_investment()`, `subsidy_production()`), investor profiles (`investor_profile()`), nominal cash flow, NPV, DSCR, IRR and break-even heat price (`project_costs()`, `project_value()`, `geothermal_project()`, `project_cashflow()`) |
| **Regional & National Screening** | Two-part grid workflow: compute multi-aquifer subsurface potential once (`subsurface_potential()`), then couple against arbitrary client layers and exclude/flag/require spatial constraints (`client_layer()`, `constraint_layer()`, `couple_potential()`, `potential_map()`, `model_audit_report()`) |
| **Shiny App, QGIS & CLI** | Interactive local web interface (`run_app()`), six QGIS Processing Toolbox `.rsx` tools (`inst/qgis/`), and a JSON-configured command-line runner (`inst/scripts/geothermal_cli.R`) |

## Installation

### From CRAN (stable release)

```r
install.packages("BasinmodlR")
```

### Development version from GitHub (v0.3.0 — includes the geothermal project chain)

```r
# install.packages("remotes")
remotes::install_github("stratigraphy/BasinmodlR")
```

Core basin modelling, doublet physics, Monte Carlo and economics use only base R (`graphics`, `grDevices`, `parallel`, `stats`, `utils`) — no compilers or Rtools are required.

### Optional packages for GIS, Shiny app and reports

Install only what you need for your workflow:

```r
# Spatial GIS layers, GeoPackages, GeoTIFFs and regional screening
install.packages(c("sf", "terra"))

# Interactive Shiny workbench (run_app())
install.packages(c("shiny", "bslib", "DT", "plotly"))

# JSON CLI configuration and HTML audit/client reports
install.packages(c("jsonlite", "rmarkdown", "knitr"))
```

---

## Workflows

### 1. 1D Basin Burial, Thermal History & Petroleum Event Chart

Three Lower Palaeozoic Belgian basins are shipped ready to run: `condroz` (Huy section, Condroz Inlier), `brabant` (Brabant Massif) and `ardennes` (Cambro-Ordovician inliers of the Ardennes).

```r
library(BasinmodlR)

# Run the 1D burial, compaction and conductive thermal model for Huy (Condroz Inlier)
res <- run_basin_model(condroz)
res

# Composite figure: ICS periods, deposition/erosion/hiatus events,
# temperature raster, burial paths, isotherms and generation windows
plot_basin_model(res)

# Petroleum system event chart
plot_event_chart(res,
                 source_units    = c(2, 4),
                 reservoir_units = 5,
                 seal_units      = 5,
                 trap_formation  = data.frame(start = 320, end = 295),
                 critical_moment = 310)
```

![Petroleum system event chart of the Huy section](man/figures/README-event.png)

#### Describing your own basin

A basin is a plain R `list` with five required elements (plus optional `name` and `source_units`). Gaps between unit deposition intervals and erosion events automatically become hiatuses, and maximum-burial depth windows are derived automatically:

| Element | Structure | Columns / contents |
|---|---|---|
| `units` | `data.frame` (oldest first) | `name`, `start` (Ma), `end` (Ma), `thickness` (km at max burial), `phi0` (depositional porosity), `ck` (1/km), `K` (grain thermal conductivity, W/m/K), `A` (radiogenic heat production, uW/m3), optional `rho` (kg/m3) |
| `erosions` | `data.frame` | `start` (Ma), `end` (Ma), `amount` (km removed from top of column) |
| `water_depth` | 2-column matrix/data frame | `age` (Ma), water depth (m) — linearly interpolated between knots |
| `heat_flow` | 2-column matrix/data frame | `age` (Ma), basal heat flow (mW/m2) |
| `surface_temp` | `data.frame` | `age` (Ma), sediment-water interface temperature (°C) |

Inspect any built-in dataset with `str(condroz, max.level = 1)` and `condroz$units` to use it as a template.

---

### 2. From Subsurface Observations to Geothermal Project Value

The geothermal project chain breaks evaluation into six transparent steps. Every function returns a plain table, so you can inspect, replace or feed external data into any stage:

| Step | Function | What it computes & inputs accepted |
|---|---|---|
| 1. Reservoir | `project_reservoir()` | Aquifer depth, thickness, porosity, permeability and temperature from a `basin_model`, a lithology layer table, well-calibrated porosity-permeability logs, boreholes, gridded maps, ThermoGIS rasters, or a single site |
| 2. Doublet | `project_doublet()` | Flow rate, production temperature, thermal power and COP using the full doublet engine (DoubletCalc) or the fast closed-form screen |
| 3. Demand | `project_demand()` | Heat demand, full-load hours, temperature requirements and heat price for client groups, a client table, or classified buildings |
| 4. Network | `project_network()` | Straight-line transport pipelines, or a street-routed and EN 253 pipe-sized distribution network |
| 5. Costs | `project_costs()` | Heat sold on the pooled load-duration curve, CAPEX (wells, plant, pump, pipes, connections) and OPEX |
| 6. Value | `project_value()` | Nominal investor cash flow, NPV, debt-service cover ratio (DSCR), IRR, LCOH and break-even heat price |

`geothermal_project()` runs all six steps at once, while country- and company-specific assumptions live in a single `project_setup()` object.

```r
library(BasinmodlR)

# Option A: carry a 1D basin model directly into aquifer prospects
bm <- run_basin_model(brabant)
aq_from_bm <- project_reservoir(bm, site = c(0, 0),
                                lithology = c("layer 4" = "sandstone", "layer 2" = "sandstone"))

# Option B: start from a layer table (missing porosity/permeability estimated from lithology)
layers <- data.frame(
  id        = c("upper sand", "lower sand"),
  top_depth = c(1800, 2400),
  thickness = c(80, 120),
  lithology = "sandstone",
  perm_md   = c(250, 400),
  temp_c    = c(70, 88)
)

users <- project_demand(
  data.frame(
    id         = c("greenhouses", "hospital", "district"),
    x          = c(1500, 1800, 2100),
    y          = c(200, -300, 400),
    annual_MWh = c(40000, 25000, 30000)
  ),
  hours = 5000, min_temp_c = 60, return_temp_c = 35, price_eur_gj = 14
)

# 1) Netherlands preset: project finance with PBL SDE++ 2026 cost basis & subsidy
nl <- project_setup("NL")
p_nl <- geothermal_project(layers, users, nl, site = c(0, 0))
p_nl

# 2) Same geology for a greenhouse grower without subsidy
grower <- project_setup("NL", investor = "grower", subsidy = NULL)
p_grower <- geothermal_project(layers, users, grower, site = c(0, 0))

# 3) Custom country / utility set-up with an investment grant and production premium
custom <- project_setup(
  "custom",
  economics = project_economics(well_cost_coef = c(0.25, 800, 3e5),
                                elec_price = 150, fixed_om_per_kw = 90),
  investor  = "utility",
  investor_args = list(tax_rate = 0.30),
  subsidy   = list(subsidy_investment(0.40, cap = 1e7),
                   subsidy_production(eur_mwh = 15, years = 10)),
  description = "Utility with 40% capital grant and EUR 15/MWh premium"
)
p_custom <- geothermal_project(layers, users, custom, site = c(0, 0))

# Inspect the year-by-year nominal cash flow of the winning aquifer
head(project_cashflow(p_nl))
```

---

### 3. Doublet Physics & Monte Carlo Uncertainty

For detailed engineering studies, the DoubletCalc-compatible doublet engine (`doublet_spec()`, `doublet_simulate()`, `doublet_pump_sweep()`, `doublet_monte_carlo()`) can be driven directly with custom well trajectories, brine salinities and split-triangular subsurface uncertainties (`uncertain()`):

```r
gt   <- geotherm(surface_temp = 10, gradient = 0.032)
aq   <- aquifer_spec(
  top_depth_prod = 2200, top_depth_inj = 2200, thickness = 100,
  permeability   = mdarcy_to_m2(250), ntg = 0.85,
  salinity       = ppm_to_massfraction(120000), well_distance = 1500
)

prod <- well_spec("producer", section_md = c(600, 2250), section_tvd = c(600, 2250),
                  d_inner = inch_to_m(c(9.625, 7.0)), roughness = milliinch_to_m(c(1.38, 1.38)),
                  d_outer = inch_to_m(8.5), segment_length_target = 100,
                  skin = 1.5, pump_present = TRUE, pump_depth = 500, pump_efficiency = 0.6)
inj  <- well_spec("injector", section_md = c(600, 2250), section_tvd = c(600, 2250),
                  d_inner = inch_to_m(c(9.625, 7.0)), roughness = milliinch_to_m(c(1.38, 1.38)),
                  d_outer = inch_to_m(8.5), segment_length_target = 100,
                  skin = 0.5, pump_present = FALSE)

dbl <- doublet_spec(aq, prod, inj, gt, injection_temp = 35, pump_pressure = bar_to_pa(25))
doublet_simulate(dbl)

# Stratified Monte Carlo over permeability, thickness and net-to-gross
mc <- doublet_monte_carlo(
  dbl, n = 200,
  permeability = uncertain(mdarcy_to_m2(250), p90 = mdarcy_to_m2(120), p10 = mdarcy_to_m2(480)),
  thickness    = uncertain(100, minus_sd = 80, plus_sd = 125),
  ntg          = uncertain(0.85, min = 0.65, max = 1.0),
  seed = 42
)
round(summary(mc)[c("flow_m3h", "power_MW", "cop"), ], 2)
prob_exceeds(mc, "power_MW", 5)
```

![Cumulative investor cash flows from geothermal_project() and Monte Carlo thermal power from doublet_monte_carlo()](man/figures/README-geothermal.png)

---

### 4. Building Heat Demand & Street-Routed Heat Networks

BasinmodlR ships with sample OpenStreetMap extracts (`inst/extdata`) so you can classify buildings, estimate annual and peak heat demand, route trunk and distribution mains along real streets, and size every pipe segment to EN 253 diameters:

```r
ext_dir <- system.file("extdata", package = "BasinmodlR")

# Read projected OpenStreetMap buildings, streets and footprints
bd   <- read_osm_buildings(file.path(ext_dir, "buildings.csv"))
ref  <- attr(bd, "ref")
st   <- read_osm_streets(file.path(ext_dir, "streets.csv"), ref)
outl <- read_osm_outlines(file.path(ext_dir, "building_outlines.csv"), ref)

# Classify buildings and estimate annual & peak heat demand
bd <- classify_buildings(
  bd,
  rules = list(
    house      = c("house", "terrace", "detached", "semidetached_house", "bungalow"),
    apartment  = c("apartments", "residential", "dormitory"),
    commercial = c("commercial", "retail", "office", "industrial", "warehouse", "supermarket", "hotel"),
    public     = c("school", "kindergarten", "hospital", "church", "civic", "public", "university")
  ),
  default = "unknown",
  exclude = c("garage", "garages", "shed", "roof", "carport", "hut", "construction")
)
bd <- infer_class_by_size(bd, "unknown", breaks = c(150, 600),
                          classes = c("house", "apartment", "commercial"))
dt <- demand_table(
  class = c("house", "apartment", "commercial", "public"),
  specific_demand = c(125, 105, 95, 110), levels = c(2, 4, 1, 2),
  dhw_fraction = c(0.18, 0.22, 0.06, 0.10),
  heated_fraction = c(0.85, 0.85, 0.80, 0.85),
  connect_probability = c(0.40, 0.85, 0.55, 0.90)
)
bd <- estimate_demand(bd, dt)

# Route & size the district heating network from a central plant
plant_xy   <- c(median(bd$x), median(bd$y))
cl         <- select_clients(bd, min_demand_MWh = 25, plant_xy = plant_xy, max_distance_m = 900)
cl$peak_kW <- client_peak_load(cl$demand_contracted_MWh_yr, 1800)
net        <- design_network(st, cl, cl$peak_kW, plant_xy, delta_t = 35,
                             dn_series = dn_series_en253(),
                             cost_a = 900, cost_b = 3.2, service_cost_per_m = 450)

# Visualise the routed & pipe-sized network
map_canvas(cl$x, cl$y, main = "Street-routed & sized heat network")
map_buildings(outl, border = NA, default_col = "#e6ebf0")
map_streets(st, col = "#c5cdd6", lwd = 0.55)
map_network(net$edges, lwd_range = c(1.0, 4.0))
points(cl$x[net$reached], cl$y[net$reached], pch = 16, cex = 0.45, col = "#0d2a4a")
points(plant_xy[1], plant_xy[2], pch = 24, cex = 1.6, bg = "#ffb703", col = "#0d2a4a", lwd = 1.6)
map_scalebar()
map_north()
```

![Street-routed and EN 253 pipe-sized district heating network generated with BasinmodlR](man/figures/README-network.png)

---

### 5. Regional & National Potential Screening (Two-Part Model)

For regional or national screenings (requiring `sf` and `terra`), the two-part workflow separates subsurface grid sampling from demand coupling so the subsurface grid is computed only once:

```r
# Part 1: sample every aquifer on a grid (ThermoGIS download and/or your own rasters)
pot <- subsurface_potential("path/to/thermogis_webmaps_TNO_RD_new", spacing_m = 1000)
write_potential(pot, "subsurface_potential.gpkg")

# Part 2: couple potential to multi-sector client groups and spatial constraints
groups <- list(
  client_layer("greenhouses.gpkg", 240, "kWh_m2", sector = "greenhouse"),
  client_layer("industry.gpkg", "GJ", "GJ", group = "industry", hours = 6000, min_temp_c = 90)
)
zones <- list(
  constraint_layer("natura2000.shp", "natura2000", action = "exclude")
)

nl <- project_setup("NL")
coupled <- couple_potential(pot, groups, zones, investor = nl$investor, sde = sde_scheme())
write_coupling_gis(coupled, "geothermal_projects.gpkg")

# Generate a transparent HTML audit report of every intermediate step
model_audit_report(pot, groups, zones, file = "audit_report.html")
```

---

## Interactive Interfaces & Vignettes

### Shiny workbench

Launch the local point-and-click Shiny application to configure clients, upload prospect CSVs/GeoPackages, run screenings and export reports without writing scripts:

```r
BasinmodlR::run_app()
```

### QGIS Processing Toolbox & CLI

Six ready-to-use `.rsx` scripts (with built-in `.rsx.help` dialog documentation) ship inside `system.file("qgis", package = "BasinmodlR")`:

* `BasinmodlR_subsurface_potential.rsx` — Part 1: multi-aquifer subsurface potential grid
* `BasinmodlR_couple_potential.rsx` — Part 2: couple potential to client groups and constraints
* `BasinmodlR_layer_potential.rsx` — Raster-in / raster-out aquifer potential maps
* `BasinmodlR_heat_screen.rsx` — Heat-demand prospect screening
* `BasinmodlR_network_screen.rsx` — Building + street heat-network screening
* `BasinmodlR_portfolio_screen.rsx` — Nationwide multi-client portfolio screening

See [inst/qgis/README_QGIS.md](inst/qgis/README_QGIS.md) for installation with the QGIS *Processing R Provider* plugin and for headless execution via `inst/scripts/geothermal_cli.R` and JSON configs.

### Vignette & worked case-study scripts

* **Package vignette**: `vignette("geothermal_project", package = "BasinmodlR")` walks step by step from observations to project value.
* **Worked scripts**: `list.files(system.file("scripts", package = "BasinmodlR"))` includes full end-to-end case studies (including Den Haag Leyweg / ThermoGIS validation, national greenhouse screening and two-part regional coupling).

---

## Feedback and help

* **Found a bug or unexpected result?** [Open an issue](https://github.com/stratigraphy/BasinmodlR/issues).
* **Suggestions or regional presets?** Pull requests and country cost/subsidy presets are very welcome.

## Citation & References

If BasinmodlR contributes to your research or project, please cite it (`citation("BasinmodlR")`):

* Arts, M. (2026). *BasinmodlR: Basin Burial, Thermal and Geothermal Project Modelling*. R package version 0.3.0. <https://github.com/stratigraphy/BasinmodlR>

Key methodological references implemented in the package:

* Allen, P.A. and Allen, J.R. (2013). *Basin Analysis: Principles and Application to Petroleum Play Assessment*, 3rd ed. Wiley-Blackwell, Chichester, 632 p. ISBN 978-0-470-67377-5.
* Batzle, M. and Wang, Z. (1992). Seismic properties of pore fluids. *Geophysics*, 57(11), 1396–1408. <https://doi.org/10.1190/1.1443207>
* Gradstein, F.M., Ogg, J.G., Schmitz, M.D. and Ogg, G.M. (eds) (2020). *Geologic Time Scale 2020*. Elsevier, Amsterdam, 1357 p. <https://doi.org/10.1016/C2020-1-02369-3>
* Hantschel, T. and Kauerauf, A.I. (2009). *Fundamentals of Basin and Petroleum Systems Modeling*. Springer, Berlin, 476 p. <https://doi.org/10.1007/978-3-540-72318-9>
* Van Wees, J.-D., Kronimus, A., van Putten, M., Pluymaekers, M.P.D., Mijnlieff, H., van Hooff, P., Obdam, A. and Kramers, L. (2012). Geothermal aquifer performance assessment for direct heat production – Methodology and application to Rotliegend aquifers. *Netherlands Journal of Geosciences*, 91(4), 651–665. <https://doi.org/10.1017/S0016774600000433>

## Licence

GPL-3. See [DESCRIPTION](DESCRIPTION).
