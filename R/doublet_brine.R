# 02-brine.R -- brine (formation water) properties and the geotherm
#
# Ports tno.geoenergy.doubletcalc.TnoWaterProperties and
# tno.geoenergy.doubletcalc.TnoGeoTemperature, and equations A15-A19 of
# Van Wees et al. (2012).
#
# These correlations are purely physical: nothing in them is specific to
# the Netherlands.  They are valid for NaCl-dominated brines over roughly
# 0-350 degC, 0-100 MPa and 0-0.32 mass fraction salt (Batzle & Wang 1992).

# Internal input guard, mirroring the clamping done in the Java source.
.clamp_ptS <- function(p, temp, s) {
  list(p = pmax(p, 1), temp = pmax(temp, 0), s = pmax(s, 0))
}

#' Brine density (Batzle & Wang, 1992)
#'
#' Equations A15-A16 of Van Wees et al. (2012).  Fresh-water density is
#' evaluated first, then corrected for dissolved salt.
#'
#' @param p pressure (Pa). Values below 1 Pa are clamped to 1 Pa.
#' @param temp temperature (degC). Negative values are clamped to 0 degC.
#' @param s salinity as a MASS FRACTION (kg/kg), not ppm. See
#'   \code{\link{ppm_to_massfraction}}.
#' @return density (kg/m3).
#' @examples
#' brine_density(p = 2.5e7, temp = 90, s = 0.14)
#' @export
brine_density <- function(p, temp, s) {
  cl <- .clamp_ptS(p, temp, s)
  p <- cl$p
  temp <- cl$temp
  s <- cl$s
  P <- p * 1e-6           # Pa -> MPa, as required by the correlation
  T <- temp               # degC

  rho_fresh <- 1 + 1e-6 * (
    -80 * T - 3.3 * T^2 + 0.00175 * T^3 +
      489 * P - 2 * T * P + 0.016 * T^2 * P -
      1.3e-5 * T^3 * P - 0.333 * P^2 - 0.002 * T * P^2
  )

  rho <- rho_fresh + s * (
    0.668 + 0.44 * s +
      1e-6 * (300 * P - 2400 * P * s +
                T * (80 + 3 * T - 3300 * s - 13 * P + 47 * P * s))
  )

  rho * 1000            # g/cm3 -> kg/m3
}

#' Brine dynamic viscosity (Batzle & Wang, 1992)
#'
#' Equation A17 of Van Wees et al. (2012).  Note that this correlation is
#' independent of pressure; \code{p} is accepted only for interface symmetry.
#'
#' @inheritParams brine_density
#' @return dynamic viscosity (Pa s).
#' @examples
#' brine_viscosity(p = 2.5e7, temp = 90, s = 0.14)
#' @export
brine_viscosity <- function(p, temp, s) {
  cl <- .clamp_ptS(p, temp, s)
  temp <- cl$temp
  s <- cl$s
  mu_cp <- 0.1 + 0.333 * s +
    (1.65 + 91.9 * s^3) *
    exp(-(0.42 * (s^0.8 - 0.17)^2 + 0.045) * temp^0.8)
  mu_cp * 1e-3          # cP -> Pa s
}

#' Brine specific heat capacity (Grunnberg, 1970)
#'
#' Equation A18 of Van Wees et al. (2012).  Independent of pressure.
#'
#' The sixth polynomial coefficient is printed as +3.15e-6 in Grunnberg (1970)
#' but is used as -3.15e-6 in DoubletCalc; the paper states explicitly that the
#' published sign is an erratum.  This implementation follows DoubletCalc
#' (\code{-3.15e-6}), with \code{grunnberg_sign_erratum = FALSE} restoring the
#' originally printed sign for comparison.
#'
#' @inheritParams brine_density
#' @param grunnberg_sign_erratum logical; \code{TRUE} (default) uses the
#'   corrected sign as in DoubletCalc.
#' @return specific heat capacity (J/(kg K)).
#' @examples
#' brine_heat_capacity(p = 2.5e7, temp = 90, s = 0.14)
#' @export
brine_heat_capacity <- function(p, temp, s, grunnberg_sign_erratum = TRUE) {
  cl <- .clamp_ptS(p, temp, s)
  temp <- cl$temp
  s <- cl$s
  TK <- temp + 273.15     # degC -> K
  S  <- s * 1e3           # mass fraction -> g/kg

  c6 <- if (grunnberg_sign_erratum) { -3.15e-6 } else { 3.15e-6 }

  cp <- (5.328 - 9.76e-2 * S + 4.04e-4 * S^2) +
    (-6.913e-3 + 7.351e-4 * S + c6 * S^2) * TK +
    (9.6e-6 - 1.927e-6 * S + 8.23e-9 * S^2) * TK^2 +
    (2.5e-9 + 1.666e-9 * S - 7.125e-12 * S^2) * TK^3

  cp * 1e3              # kJ/(kg K) -> J/(kg K)
}

#' Linear geothermal temperature profile
#'
#' Equation A9 of Van Wees et al. (2012): T(d) = T_surface + lambda * d.
#'
#' No default gradient is provided.  Gradients vary strongly by basin
#' (roughly 25-35 degC/km in the North German Basin and the Netherlands,
#' but far higher in volcanic provinces), so the user must always supply one.
#'
#' @param surface_temp mean surface / annual air temperature (degC).
#' @param gradient geothermal gradient (degC per METRE, e.g. 0.031 for
#'   31 degC/km). Supply either this or \code{temp_at_depth} + \code{depth}.
#' @param temp_at_depth measured temperature (degC) at \code{depth} (m),
#'   used to back out the gradient when \code{gradient} is not given.
#' @param depth depth (m TVD below surface) at which \code{temp_at_depth} applies.
#' @return an object of class \code{gd_geotherm}; call
#'   \code{temperature_at(geotherm, depth)} to evaluate it.
#' @examples
#' gt <- geotherm(surface_temp = 10, gradient = 0.031)
#' temperature_at(gt, 2500)
#' # or calibrate on a measured bottom-hole temperature:
#' gt2 <- geotherm(surface_temp = 9, temp_at_depth = 92, depth = 2400)
#' gt2$gradient * 1000  # degC/km
#' @export
geotherm <- function(surface_temp, gradient = NULL,
                     temp_at_depth = NULL, depth = NULL) {
  if (is.null(gradient)) {
    if (is.null(temp_at_depth) || is.null(depth)) {
      stop("Supply either `gradient`, or both `temp_at_depth` and `depth`.")
    }
    if (depth <= 0) {
      stop("`depth` must be positive.")
    }
    gradient <- (temp_at_depth - surface_temp) / depth
  }
  structure(list(surface_temp = surface_temp, gradient = gradient),
            class = "gd_geotherm")
}

#' @rdname geotherm
#' @param x a \code{gd_geotherm} object.
#' @param d depth below surface (m, positive downwards).
#' @export
temperature_at <- function(x, d) {
  stopifnot(inherits(x, "gd_geotherm"))
  x$surface_temp + d * x$gradient
}

#' @export
print.gd_geotherm <- function(x, ...) {
  cat(sprintf("Geotherm: T(d) = %.2f + %.5f * d  [degC, m]  (%.1f degC/km)\n",
              x$surface_temp, x$gradient, x$gradient * 1000))
  invisible(x)
}

#' Depth-dependent static salinity profile
#'
#' Equation A19 of Van Wees et al. (2012).  Used only to build the initial
#' HYDROSTATIC pressure profile of a well before circulation starts; during
#' operation the doublet is treated as a closed system at constant salinity
#' (Eq. 26).  The profile is a simple linear ramp from surface to the
#' mid-point of the aquifer.
#'
#' @param d depth (m, positive downwards).
#' @param s_aquifer aquifer salinity, mass fraction.
#' @param top_depth aquifer top depth at the producer (m TVD).
#' @param thickness aquifer thickness (m).
#' @return salinity mass fraction at depth \code{d}.
#' @export
static_salinity <- function(d, s_aquifer, top_depth, thickness) {
  s_aquifer * d / (top_depth + 0.5 * thickness)
}
