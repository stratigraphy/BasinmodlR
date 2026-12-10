# BasinmodlR <a href="https://github.com/stratigraphy/BasinmodlR"><img src="man/figures/logo.png" align="right" height="139" alt="BasinmodlR hex sticker" /></a>

[![R-CMD-check](https://github.com/stratigraphy/BasinmodlR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/stratigraphy/BasinmodlR/actions/workflows/R-CMD-check.yaml)
[![CRAN status](https://www.r-pkg.org/badges/version/BasinmodlR)](https://CRAN.R-project.org/package=BasinmodlR)
[![License: GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](DESCRIPTION)

**One-dimensional (1D) sedimentary basin burial, compaction and thermal history modelling in R.**

BasinmodlR is aimed at geologists and stratigraphers who want to reconstruct how deep a stratigraphic unit was buried, how much it was compacted and how hot it became through geological time, starting from a stratigraphic column. A basin is described by two small tables — one row per stratigraphic unit and one row per erosion event. From these tables the package automatically derives deposition phases, hiatuses, layer stacks, maximum-burial windows and grain (solid) thicknesses. Compaction follows an irreversible exponential porosity-depth law so uplifted layers retain the porosity acquired at deepest burial, and temperatures follow the steady-state conductive geotherm of the layered column including radiogenic heat production (Allen & Allen, 2013).

Everything is pure base R (`graphics`, `grDevices`, `parallel`, `stats`, `utils`) and runs locally with no external dependencies or compilers required.

![Burial path, conductive temperature field, isotherms and hydrocarbon generation windows of the Huy section (Condroz Inlier, Belgium)](man/figures/README-basin.png)

## What it does

| Component | Capabilities & key functions |
|---|---|
| **1D Burial & Compaction** | Irreversible exponential porosity-depth compaction ($\phi(z) = \phi_0 e^{-cz}$), automatic deposition/erosion/hiatus timelines, grain (solid) thickness conservation, and exact continuity across phase boundaries (`run_basin_model()`) |
| **Conductive Thermal History** | Steady-state layered conductive geotherm with porosity-weighted grain/pore-water conductivity, radiogenic heat production, time-varying basal heat flow and palaeo-surface temperature (`run_basin_model()`) |
| **Composite Basin Figures** | Multi-panel figures combining Gradstein et al. (2020) ICS geological periods, numbered deposition/erosion/hiatus events, temperature raster, water column, burial paths, labelled isotherms and first-time hydrocarbon generation windows (`plot_basin_model()`, `plot()`) |
| **Petroleum System Event Charts** | Chronological charts of source, reservoir, seal, overburden, uplift/erosion, trap formation, generation/migration/accumulation, preservation and critical moment (`plot_event_chart()`) |
| **Built-in Example Basins** | Three Lower Palaeozoic Belgian sections ready to run or adapt as templates: `condroz` (Huy, Condroz Inlier), `brabant` (Brabant Massif) and `ardennes` (Cambro-Ordovician Ardennes inliers) |

## Installation

### From CRAN (released version)

```r
install.packages("BasinmodlR")
```

### Development version from GitHub

```r
# install.packages("remotes")
remotes::install_github("stratigraphy/BasinmodlR")
```

---

## Workflow: 1D Basin Burial, Thermal History & Event Chart

### 1. Run a built-in basin model

Three worked Belgian Lower Palaeozoic basins (`condroz`, `brabant`, `ardennes`) are included with the package:

```r
library(BasinmodlR)

# Run the 1D burial, compaction and thermal history model for Huy (Condroz Inlier)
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

### 2. Customise generation windows and check phase-boundary continuity

`plot_basin_model()` lets you adjust the hydrocarbon generation temperature window (`window`), pick specific units (`window_units`), choose between quantile and linear colour scaling (`scale`), and print a continuity check (`verbose = TRUE`) comparing depth and temperature steps at phase boundaries against the background rate:

```r
# Narrower oil window on a single source unit, with phase-boundary continuity check
plot_basin_model(res,
                 window       = c(100, 130),
                 window_units = "Mousty eq. (unit 2)",
                 scale        = "linear",
                 verbose      = TRUE)

# Compare the other built-in sections
plot_basin_model(run_basin_model(brabant))
plot_basin_model(run_basin_model(ardennes))
```

### 3. Build your own basin model

A basin is a plain R `list` with five required elements (plus optional `name` and `source_units`). Any gap in time between unit deposition intervals and erosion events automatically becomes a hiatus, and maximum-burial depth windows are computed automatically:

| Element | Structure | Columns / contents |
|---|---|---|
| `units` | `data.frame` (oldest first) | `name`, `start` (Ma), `end` (Ma), `thickness` (km at maximum burial, before any later erosion), `phi0` (depositional porosity), `ck` (porosity-depth coefficient, 1/km), `K` (grain thermal conductivity, W/m/K), `A` (radiogenic heat production, uW/m3), optional `rho` (grain density, kg/m3) |
| `erosions` | `data.frame` | `start` (Ma), `end` (Ma), `amount` (km removed from the top of the column) |
| `water_depth` | 2-column matrix / data frame | `age` (Ma), water depth (m) — linearly interpolated between knots |
| `heat_flow` | 2-column matrix / data frame | `age` (Ma), basal heat flow (mW/m2) |
| `surface_temp` | `data.frame` | `age` (Ma), sediment-water interface temperature (°C) |

Inspect a built-in dataset to use as a starting template:

```r
str(condroz, max.level = 1)
condroz$units
condroz$erosions
```

---

## Feedback and help

* **Found a bug or unexpected result?** [Open an issue](https://github.com/stratigraphy/BasinmodlR/issues).
* **Questions or suggestions?** Contributions and pull requests are very welcome.

## Citation & References

If BasinmodlR contributes to your research, please cite it (`citation("BasinmodlR")`):

* Arts, M. (2026). *BasinmodlR: Basin Burial, Thermal and Geothermal Project Modelling*. R package version 0.3.0. <https://github.com/stratigraphy/BasinmodlR>

Key methodological references:

* Allen, P.A. and Allen, J.R. (2013). *Basin Analysis: Principles and Application to Petroleum Play Assessment*, 3rd ed. Wiley-Blackwell, Chichester, 632 p. ISBN 978-0-470-67377-5.
* Gradstein, F.M., Ogg, J.G., Schmitz, M.D. and Ogg, G.M. (eds) (2020). *Geologic Time Scale 2020*. Elsevier, Amsterdam, 1357 p. <https://doi.org/10.1016/C2020-1-02369-3>
* Hantschel, T. and Kauerauf, A.I. (2009). *Fundamentals of Basin and Petroleum Systems Modeling*. Springer, Berlin, 476 p. <https://doi.org/10.1007/978-3-540-72318-9>
* Tissot, B.P. and Welte, D.H. (1984). *Petroleum Formation and Occurrence*, 2nd ed. Springer, Berlin, 699 p. <https://doi.org/10.1007/978-3-642-87813-8>

## Licence

GPL-3. See [DESCRIPTION](DESCRIPTION).
