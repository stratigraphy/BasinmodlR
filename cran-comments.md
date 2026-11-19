## Update

This is an update of BasinmodlR 0.1.0. Version 0.3.0 adds a geothermal part: an R implementation of the
DoubletCalc doublet model (Van Wees et al. 2012), heat demand and street-graph network routing, the coupling of
subsurface potential to heat users, and a modular cash-flow model for different countries and investor types.
The burial and thermal model of 0.1.0 is unchanged.

* Spatial input and output, the 'shiny' application and the report use the suggested packages 'sf', 'terra',
  'shiny', 'bslib', 'DT', 'plotly', 'jsonlite' and 'rmarkdown'; they are used only when installed
  (requireNamespace) and the examples and tests that need them are skipped otherwise.
* Parallel code uses a PSOCK cluster; examples, tests and the vignette use at most 2 cores.
* No function changes the user's options, par() or working directory.

## R CMD check results

Local check (Ubuntu 24.04, R 4.3.3, `R CMD check --as-cran`): 0 errors | 0 warnings | 1 note

* installed size is 7.5Mb, of which extdata 4.9Mb: example ThermoGIS grids (NetCDF) and an OpenStreetMap
  extract used by the examples, tests and case-study scripts.

(The check environment also reported a locale warning and "unable to verify current time"; both come from the
sandbox, not from the package.) To do before submission: `devtools::check_win_devel()`.
