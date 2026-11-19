# Changes in version 0.3.0

The geothermal tools that were developed as two separate packages ('geothermdoublet', the doublet engine, and
'geoexplore', resource screening coupled to clients) are now part of BasinmodlR, so a basin model can be carried
through to the cost and value of a geothermal heat project. All functions keep their names; scripts only need
`library(BasinmodlR)` instead of `library(geothermdoublet)` and `library(geoexplore)`.

new: the project chain, one function per step, each returning a plain table

project_reservoir
aquifer properties at a site from a basin model (porosity at maximum burial, permeability from porosity,
modelled temperature), a layer table or a prospect table

project_doublet
doublet flow, temperature and power for every aquifer with the full doublet engine or the fast screen

project_demand
the heat users: client groups of any sector, a client table or buildings with estimated demand

project_network
transport pipeline and distribution network, straight-line or routed on a street graph and sized

project_costs
heat sold on the pooled load-duration curve, investment and running costs

project_value
nominal cash flow, NPV, debt cover, IRR, levelised cost and break-even heat price for the investor

geothermal_project
runs the whole chain and picks the aquifer that gives the best project

new: country and company set-ups

project_setup, project_setups, register_project_setup
one object with the cost basis, subsidies, investor type and financing terms, and the well design; a Dutch
preset (PBL SDE++ 2026 reference costs, SDE++ 2026, ThermoGIS doublet design) and a custom set-up for other
countries; set-ups can be registered under a name

subsidy_production, subsidy_investment
generic production premium and investment grant, next to the Dutch SDE++ (sde_scheme)

added from geothermdoublet (doublet engine, after DoubletCalc and Van Wees et al. 2012)

brine properties, well hydraulics, doublet pressure balance and power, pump sweeps and COP matching, economics
(cash flow, NPV, unit technical cost), Monte Carlo uncertainty, ThermoGIS grid readers (NetCDF-3 in base R) and
the RD New / WGS84 conversion, OpenStreetMap buildings and streets, heat demand by building class, load profiles,
street-graph routing, density pruning, pipe sizing, surface coupling with heat pumps and peak boilers, and
design-driven capital cost

added from geoexplore (screening and coupling)

prospects from sites, grids and boreholes; layer potential from lithology, compaction and well calibration;
national subsurface potential on a grid with the ThermoGIS pump-pressure rule; client groups of any sector;
generic constraint layers; coupling of the potential to clients; investor profiles and SDE++; nationwide
client screening; heat-network clients from GIS layers; reports, a model audit report, a 'shiny' application
(run_app) and 'QGIS' Processing scripts (inst/qgis)

changes

* the layer-map result of potential_map() now has class gx_layer_potential (it shared gx_potential with
  subsurface_potential(), so it was printed with the wrong method)
* parallel runs of screen_prospects() use a PSOCK cluster and work on Windows, macOS and Linux
* all code follows one style: braces on every body, one statement per line, no apply-family calls

# Changes in version 0.1.0

first release

added functions:

run_basin_model
runs a one-dimensional burial, compaction and thermal history model from a
table of stratigraphic units and a table of erosion events

plot_basin_model
composite figure of the burial path, the temperature raster and the hydrocarbon
generation windows (also available as plot method)

plot_event_chart
petroleum system event chart based on the result of run_basin_model

added methods:

print.basin_model
plot.basin_model

added data sets:

`brabant`, `condroz` and `ardennes`
example basins for the Brabant Massif, the Condroz Inlier (Huy) and the
Cambro-Ordovician inliers of the Ardennes
