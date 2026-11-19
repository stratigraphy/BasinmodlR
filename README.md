# BasinmodlR

BasinmodlR is an R package for one-dimensional (1D) burial, compaction and
thermal history modelling of sedimentary basins, and for carrying the result through to the cost of a
geothermal heat project. It is aimed at geologists and
stratigraphers who want to reconstruct how deep a stratigraphic unit was buried,
how much it was compacted and how hot it became through geological time,
starting from a stratigraphic column. A basin is described by two small tables,
one row per stratigraphic unit and one row per erosion event. From these tables
the package derives deposition phases, hiatuses, layer stacks, maximum-burial
windows and grain (solid) thicknesses. Compaction follows an exponential
porosity-depth law and is irreversible, so that uplifted layers keep the
porosity they acquired at their deepest burial. Temperatures are the
steady-state conductive geotherm of the layered column including radiogenic
heat production. The methods follow Allen and Allen (2013). The package
includes functions to draw a composite figure of the burial path, temperature
and hydrocarbon generation windows, and a petroleum system event chart.

## Installation

Install the released version from CRAN with:

``` r
install.packages("BasinmodlR")
```

You can install the development version of BasinmodlR from
[GitHub](https://github.com/stratigraphy/BasinmodlR) with:

``` r
# install.packages("devtools")
devtools::install_github("stratigraphy/BasinmodlR")
```

## Example

``` r
library(BasinmodlR)

# Burial and thermal history of the Huy section (Condroz inlier, Belgium)
res <- run_basin_model(condroz)
res

# Burial path, temperature and hydrocarbon generation windows
plot_basin_model(res)

# Petroleum system event chart
plot_event_chart(res,
                 source_units = c(2, 4),
                 reservoir_units = 5,
                 seal_units = 5,
                 trap_formation = data.frame(start = 320, end = 295),
                 critical_moment = 310)
```

![Burial path, temperature and hydrocarbon generation windows of the Huy section](man/figures/README-basin.png)

![Petroleum system event chart of the Huy section](man/figures/README-event.png)

## From a basin to a geothermal project

The same package carries the subsurface through to the cost and value of a geothermal heat project. Every step
is a function with a plain table as output, so each can be fed with other data or replaced:

| Step | Function | Inputs it accepts |
|---|---|---|
| Reservoir | `project_reservoir()` | a basin model, a layer table with lithologies, well-calibrated porosity-permeability relations, boreholes, grids, ThermoGIS maps, or one site |
| Doublet | `project_doublet()` | the full doublet engine (after DoubletCalc) or a fast screen |
| Demand | `project_demand()` | client groups of any sector, a client table, or buildings with estimated demand |
| Network | `project_network()` | straight-line pipelines, or a network routed and sized on a street graph |
| Costs | `project_costs()` | heat sold on the load-duration curve, investment and running costs |
| Value | `project_value()` | the investor's cash flow with tax, debt and subsidies |

`geothermal_project()` runs the whole chain. What differs between countries and companies sits in one object,
`project_setup()`: the cost basis, subsidies (SDE++, a production premium, an investment grant), the investor
type (project finance, grower, utility, public heat company) and the well design.

``` r
library(BasinmodlR)

layers <- data.frame(id = c("upper sand", "lower sand"), top_depth = c(1800, 2400),
                     thickness = c(80, 120), lithology = "sandstone", perm_md = c(250, 400),
                     temp_c = c(70, 88))
users <- project_demand(data.frame(x = c(1500, 1800, 2100), y = c(200, -300, 400),
                                   annual_MWh = c(40000, 25000, 30000)),
                        hours = 5000, price_eur_gj = 14)

# Netherlands, project finance with SDE++
geothermal_project(layers, users, project_setup("NL"), site = c(0, 0))

# the same project for a greenhouse grower without subsidy
geothermal_project(layers, users, project_setup("NL", investor = "grower", subsidy = NULL),
                   site = c(0, 0))
```

For regions and countries, `subsurface_potential()` and `couple_potential()` screen every aquifer against every
group of clients, and `model_audit_report()` shows each intermediate step. The tools also run from 'QGIS'
(`system.file("qgis", package = "BasinmodlR")`) and in a 'shiny' application (`run_app()`). The vignette
`vignette("geothermal_project", package = "BasinmodlR")` walks through the whole chain.

## Reference

Allen, P.A. and Allen, J.R. (2013). Basin Analysis: Principles and
Application to Petroleum Play Assessment, 3rd ed. Wiley-Blackwell,
Chichester, 632 p. ISBN 978-0-470-67377-5.
