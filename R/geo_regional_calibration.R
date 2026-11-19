# regional_calibration.R -- turning well logs into P10/P50/P90 reservoir input
#
# The Berlikum workflow of Arts (2018): sonic log -> porosity (Wyllie),
# porosity-depth trend per scenario, well-based porosity-permeability
# relation, and the resulting low/mid/high permeability for each prospect.
# It exists because regional maps (ThermoGIS) disagreed with wells by an
# order of magnitude at Berlikum (20-40 mD against ~2000 mD at SAN-01) and
# at Bleiswijk (1-7 m3/h predicted, 140-200 m3/h produced).
#
# NAMING WARNING: the thesis calls the HIGH-porosity case "P90".  BasinmodlR
# uses the petroleum convention where P90 is the LOW
# case (90 % probability of being exceeded).  This file uses low / mid / high.

#' Porosity from a sonic log (Wyllie time-average)
#'
#' \eqn{\phi = (\Delta t - \Delta t_{ma}) / (\Delta t_{w} - \Delta t_{ma})}.
#' Defaults are the sandstone-matrix / water values quoted in the thesis (us/ft).
#' @param dt sonic transit time.
#' @param dt_matrix,dt_fluid matrix and fluid transit times (same unit as \code{dt}).
#' @return porosity (fraction), clipped to 0..1.
#' @export
sonic_to_porosity <- function(dt, dt_matrix = 52.6, dt_fluid = 189) {
  pmin(pmax((dt - dt_matrix) / (dt_fluid - dt_matrix), 0), 1)
}

#' Fit a trend of a property against depth
#' @param depth_m depths.
#' @param y property (porosity).
#' @param model \code{"linear"} or \code{"exponential"} (Athy-type, \code{y = y0 exp(-c z)}).
#' @return \code{gx_trend}: coefficients plus a \code{predict}-like closure in \code{$f}.
#' @export
fit_depth_trend <- function(depth_m, y, model = c("linear", "exponential")) {
  model <- match.arg(model)
  ok <- is.finite(depth_m) & is.finite(y) & (model == "linear" | y > 0)
  if (sum(ok) < 2) {
    stop("Need at least two wells with finite values.")
  }
  if (model == "linear") {
    cf <- stats::coef(stats::lm(y[ok] ~ depth_m[ok]))
    f <- function(z) cf[[1]] + cf[[2]] * z
  } else {
    cf <- stats::coef(stats::lm(log(y[ok]) ~ depth_m[ok]))
    f <- function(z) exp(cf[[1]] + cf[[2]] * z)
  }
  structure(list(model = model, coef = cf, n = sum(ok), f = f,
                 r2 = suppressWarnings(stats::cor(f(depth_m[ok]), y[ok])^2)), class = "gx_trend")
}

#' Porosity-depth trends for low / mid / high scenarios from per-well statistics
#'
#' @param wells data frame with per-well mean depth (\code{depth}) and porosity
#'   quantiles.  Column names are set by \code{cols}.
#' @param cols named character vector mapping \code{depth, low, mid, high} to column names.
#' @param model trend model, see \code{\link{fit_depth_trend}}.
#' @return a list of three \code{gx_trend}s named \code{low, mid, high}.
#' @export
porosity_depth_trends <- function(wells, cols = c(depth = "depth", low = "phi_low",
                                                  mid = "phi_mid", high = "phi_high"),
                                  model = "linear") {
  levels_s <- c(low = "low", mid = "mid", high = "high")
  out <- vector("list", length(levels_s))
  names(out) <- names(levels_s)
  for (i in seq_along(levels_s)) {
    s <- levels_s[[i]]
    out[i] <- list(fit_depth_trend(wells[[cols[["depth"]]]], wells[[cols[[s]]]], model))
  }
  out
}

#' Porosity-permeability relation from core or log-derived pairs
#'
#' Fits \eqn{\log_{10} k = a + b\,\phi} (the exponential relation of the thesis).
#' The residual standard deviation (in decades) is kept: it is the honest width
#' of the permeability prediction.
#' @param phi porosity (fraction).
#' @param k_md permeability (mD).
#' @return \code{gx_poroperm}.
#' @export
fit_poroperm <- function(phi, k_md) {
  ok <- is.finite(phi) & is.finite(k_md) & k_md > 0
  m <- stats::lm(log10(k_md[ok]) ~ phi[ok])
  structure(list(a = stats::coef(m)[[1]], b = stats::coef(m)[[2]], n = sum(ok),
                 sd_decades = stats::sd(stats::resid(m)), r2 = summary(m)$r.squared),
            class = "gx_poroperm")
}

#' Permeability from porosity with a fitted relation
#' @param phi porosity.
#' @param fit a \code{gx_poroperm}.
#' @param shift_sd number of residual standard deviations to add (e.g. -1 / +1 for a spread).
#' @return mD.
#' @export
perm_from_porosity <- function(phi, fit, shift_sd = 0) {
  10^(fit$a + fit$b * phi + shift_sd * fit$sd_decades)
}

#' Replace regional permeability by a well-calibrated low / mid / high case
#'
#' For each prospect the porosity at mid-aquifer depth comes from the scenario
#' trend, then permeability from the porosity-permeability relation.  The
#' original value is kept in \code{permeability_regional_md}.  The result can
#' be run per scenario with \code{screen_prospects} to get a low/mid/high power
#' range that reflects the well data rather than a map.
#' @param prospects a \code{gx_prospects}.
#' @param trends output of \code{\link{porosity_depth_trends}}.
#' @param poroperm output of \code{\link{fit_poroperm}}.
#' @param scenario \code{"low"}, \code{"mid"} or \code{"high"}.
#' @details Porosity is read from the trend at the layer's MAXIMUM burial depth: present
#'   mid-depth plus a column \code{uplift_m} in \code{prospects} when it exists.  Compaction is
#'   irreversible, so an uplifted layer is more compacted than its present depth suggests.
#'   The trends themselves should be fitted against maximum burial depth too (pass that
#'   column as \code{cols["depth"]} in \code{\link{porosity_depth_trends}}).
#' @param add_spread if \code{TRUE}, fill \code{perm_p90_md}/\code{perm_p10_md}
#'   from the residual spread of the poro-perm fit (P90/P10 = -/+ 1.28 sd) so Monte Carlo uses it.
#' @return a \code{gx_prospects}.
#' @export
calibrate_prospects <- function(prospects, trends, poroperm, scenario = c("mid", "low", "high"),
                                add_spread = TRUE) {
  scenario <- match.arg(scenario)
  zmid <- prospects$top_depth + prospects$thickness / 2
  if ("uplift_m" %in% names(prospects)) {
    zmid <- zmid + prospects$uplift_m
  }   # maximum burial
  phi <- pmin(pmax(trends[[scenario]]$f(zmid), 0.01), 0.45)
  prospects$permeability_regional_md <- prospects$permeability_md
  prospects$porosity_calibrated <- phi
  prospects$permeability_md <- perm_from_porosity(phi, poroperm)
  if (add_spread) {
    prospects$perm_p90_md <- perm_from_porosity(phi, poroperm, -stats::qnorm(0.9))
    prospects$perm_p10_md <- perm_from_porosity(phi, poroperm, +stats::qnorm(0.9))
  }
  prospects$calibration <- scenario
  prospects
}

#' Per-well porosity statistics of the Berlikum study (Arts 2018, table 3)
#'
#' Six wells in the Upper Slochteren Member.  In the source the "P90" column is
#' the HIGH-porosity case; here it is \code{phi_high}.  Note MNG_01's recorded
#' average (0.119) lies outside its own quantiles (0.17-0.27): check the log
#' before relying on that well.
#' @return data frame.
#' @export
berlikum_wells <- function() {
  data.frame(
    well = c("DJM_01_S1", "BDK_01", "HAL_01", "LEW_05", "SAN_01", "MNG_01"),
    x_rd = c(165022, 173905, 179098, 181538, 174357, 165410),
    y_rd = c(580598, 592222, 590952, 576160, 587645, 586332),
    depth = c(2962.59, 2908.145, 2854.62, 2589.7, 2856.5, 2793.3),
    phi_mean = c(0.179809, 0.202747, 0.204284, 0.222095, 0.205128, 0.118624),
    phi_high = c(0.236427, 0.24246, 0.257632, 0.263649, 0.244406, 0.267338),
    phi_mid  = c(0.179756, 0.204685, 0.208620, 0.218713, 0.206210, 0.226838),
    phi_low  = c(0.13608, 0.1675, 0.15448, 0.18903, 0.1735, 0.17171))
}

#' Producing flow rates at Bleiswijk against ThermoGIS (Arts 2018, table 5)
#'
#' The regional map predicted 0.8-6.75 m3/h where the wells produce or inject
#' 140-200 m3/h (monthly maxima).  Use it as a reality check on any
#' map-based screen; the two wells in the Lier and Holland Greensand targets had
#' no map value at all.
#' @return data frame.
#' @export
bleiswijk_flows <- function() {
  data.frame(
    well = c("PNA-GT-02", "PNA-GT-01", "PNA-GT-03", "PNA-GT-04", "VDB-GT-03", "VDB-GT-04"),
    role = c("injector", "producer", "producer", "injector", "producer", "injector"),
    actual_m3h = c(168.1, 168.1, 194.6, 194.6, 142.7, 142.7),
    thermogis_m3h = c(1.1, 1.7, 6.75, 5.5, 0.9, 0.8),
    depth_km = c(2.2, 2.1, 2.2, 2.2, 1.85, 1.85))
}

#' Compaction parameters from a fitted exponential porosity-depth trend
#'
#' For a trend fitted with \code{model = "exponential"} against (maximum) burial depth,
#' returns \eqn{\phi_0} and \eqn{c} (1/km), i.e. the inputs of \code{\link{run_basin_model}}.
#' @param trend a \code{gx_trend} from \code{\link{fit_depth_trend}}.
#' @return named numeric \code{c(phi0, c_km)}.
#' @export
compaction_params <- function(trend) {
  if (trend$model != "exponential") {
    stop("Fit the trend with model = \"exponential\".")
  }
  c(phi0 = unname(exp(trend$coef[[1]])), c_km = unname(-trend$coef[[2]] * 1000))
}
