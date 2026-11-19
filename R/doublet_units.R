# 01-units.R -- physical constants and unit converters
#
# Part of a country-agnostic R port of the DoubletCalc 1.4.3 geothermal
# doublet model (TNO / Geological Survey of the Netherlands) and of the
# methodology published in:
#
# Van Wees, J.-D., Kronimus, A., Van Putten, M., Pluymaekers, M.P.D.,
# Mijnlieff, H., Van Hooff, P., Obdam, A. & Kramers, L. (2012)
# "Geothermal aquifer performance assessment for direct heat production
# -- Methodology and application to Rotliegend aquifers."
# Netherlands Journal of Geosciences 91-4, 651-665.
#
# DESIGN NOTE -- this port deliberately contains NO country-specific
# defaults.  The original tool hard-codes Dutch values (thermal gradient
# 31 degC/km, Dutch well-cost scaling, Dutch tax/EIA regime, Rotliegend
# porosity-depth trends).  Every such quantity is a mandatory argument
# here, so the same code applies to Germany, Denmark, France, or anywhere
# else, provided the user supplies locally valid inputs.
#
# All internal computation is in SI.  Converters below are for I/O only.

#' Physical constants used by the doublet model
#'
#' @format A named numeric vector.
#' \describe{
#'   \item{g}{Standard gravitational acceleration (m/s2), exact SI value.}
#'   \item{euler}{Euler-Mascheroni constant gamma.}
#'   \item{exp_euler}{exp(gamma); appears in the line-source heat loss solution.}
#' }
#' @export
GD_CONST <- c(
  g         = 9.80665,
  euler     = 0.57721566490153286060651209008240243104215933593992,
  exp_euler = exp(0.57721566490153286060651209008240243104215933593992)
)

# Unit converters.  Each takes a numeric vector and returns SI (or from SI).

#' @rdname unit_conversion
#' @param x numeric vector
#' @export
bar_to_pa    <- function(x) x * 1e5

#' @rdname unit_conversion
#' @export
pa_to_bar    <- function(x) x * 1e-5

#' @rdname unit_conversion
#' @export
atm_to_pa    <- function(x) x * 1.01325e5

#' Permeability conversions
#'
#' The original Java code uses the "engineering" darcy, 1 D = 1e-12 / 1.01325
#' m2 (i.e. defined via the standard atmosphere).  These converters reproduce
#' that convention exactly so results match DoubletCalc.
#' @rdname unit_conversion
#' @export
darcy_to_m2  <- function(x) x * (1e-12 / 1.01325)

#' @rdname unit_conversion
#' @export
m2_to_darcy  <- function(x) x * 1.01325e12

#' @rdname unit_conversion
#' @export
mdarcy_to_m2 <- function(x) x * (1e-15 / 1.01325)

#' @rdname unit_conversion
#' @export
m2_to_mdarcy <- function(x) x * 1.01325e15

#' @rdname unit_conversion
#' @export
inch_to_m    <- function(x) x * 0.0254

#' @rdname unit_conversion
#' @export
m_to_inch    <- function(x) x / 0.0254

#' @rdname unit_conversion
#' @export
milliinch_to_m <- function(x) x * 0.0254e-3

#' Convert salinity from ppm (mg/kg) to the mass fraction used internally
#'
#' The Batzle & Wang (1992) correlations implemented in \code{brine_density()},
#' \code{brine_viscosity()} and \code{brine_heat_capacity()} take salinity as a
#' mass fraction (kg salt / kg brine), NOT ppm.  Supplying ppm directly is the
#' single most common porting error.
#'
#' @param ppm salinity in parts per million by mass (mg/kg).
#' @return salinity as a mass fraction in [0, 1].
#' @examples
#' ppm_to_massfraction(140000)  # 0.14, a typical deep Rotliegend brine
#' @export
ppm_to_massfraction <- function(ppm) ppm * 1e-6

#' @rdname ppm_to_massfraction
#' @param s salinity as a mass fraction
#' @export
massfraction_to_ppm <- function(s) s * 1e6

#' Transmissivity from permeability, thickness and net-to-gross
#'
#' @param k permeability (m2)
#' @param h aquifer thickness penetrated by the well (m)
#' @param ntg net-to-gross ratio (-)
#' @return net transmissivity kH (m3); divide by \code{darcy_to_m2(1)} for Dm.
#' @export
transmissivity <- function(k, h, ntg = 1) k * h * ntg

#' Seconds per year used for the wellbore heat-loss time scale
#' @export
GD_SECONDS_PER_YEAR <- 365 * 24 * 3600
