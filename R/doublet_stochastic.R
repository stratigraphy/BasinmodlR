# 06-stochastic.R -- uncertainty description and Monte Carlo simulation
#
# Ports the tno.geoenergy.doubletcalc.stochastic package
# (TnoDistributionVarTriangular, TnoStochasticVariable) and the Monte Carlo
# driver in TnoGeoThermalProject.calculate().
#
# NOTE ON THE DISTRIBUTION.  DoubletCalc does not use the textbook triangular
# distribution.  It uses a SPLIT (two-sided) triangular distribution built
# from a minimum a, a MEDIAN b and a maximum c, in which each side carries
# exactly probability 0.5.  The median is therefore always b, whatever the
# asymmetry -- which is what makes "median" a meaningful input in the GUI.
# Its density is
# f(x) = (x-a)/(b-a)^2      for a <= x < b
# f(x) = (c-x)/(c-b)^2      for b < x <= c
# Both branches integrate to 0.5.

#' Split (two-sided) triangular distribution
#'
#' Density, distribution function, quantile function and random generation for
#' the distribution used throughout DoubletCalc, parameterised by minimum
#' \code{a}, median \code{b} and maximum \code{c}.
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of observations.
#' @param a minimum.
#' @param b median (not the mode of a standard triangular distribution).
#' @param c maximum.
#' @return \code{dtri_split} gives the density, \code{ptri_split} the
#'   distribution function, \code{qtri_split} the quantile function and
#'   \code{rtri_split} random deviates.
#' @examples
#' qtri_split(c(0.1, 0.5, 0.9), a = 50, b = 100, c = 300)
#' @name tri_split
NULL

#' @rdname tri_split
#' @export
dtri_split <- function(x, a, b, c) {
  ifelse(x < a | x > c, 0,
    ifelse(x < b, (x - a) / (b - a)^2,
      ifelse(x > b, (c - x) / (c - b)^2,
             0.5 * ((x - a) / (b - a)^2 + (c - x) / (c - b)^2))))
}

#' @rdname tri_split
#' @export
ptri_split <- function(q, a, b, c) {
  ifelse(q < a, 0,
    ifelse(q < b, 0.5 * (q - a)^2 / (b - a)^2,
      ifelse(q > c, 1,
        ifelse(q > b, 1 - 0.5 * (c - q)^2 / (c - b)^2, 0.5))))
}

#' @rdname tri_split
#' @export
qtri_split <- function(p, a, b, c) {
  # Written with explicit indexing rather than nested ifelse(): the inner
  # conditions (b - a) and (c - b) are scalars, and ifelse() returns a result
  # shaped like its TEST, so a nested form would silently collapse the
  # vectorised branch to its first element.
  out <- rep(b, length(p))
  lo <- which(p < 0.5)
  hi <- which(p > 0.5)
  if (length(lo)) {
    out[lo] <- if ((b - a) < 1e-20) {
      a
    } else { a + (b - a) * sqrt(2 * p[lo]) }
  }
  if (length(hi)) {
    out[hi] <- if ((c - b) < 1e-20) {
      b
    } else { c - (c - b) * sqrt(2 * (1 - p[hi])) }
  }
  out
}

#' @rdname tri_split
#' @export
rtri_split <- function(n, a, b, c) qtri_split(stats::runif(n), a, b, c)

#' @rdname tri_split
#' @export
mean_tri_split <- function(a, b, c) {
  left  <- if (isTRUE(all.equal(a, b))) { 0.5 * b } else
    { (2 * b^3 - 3 * a * b^2 + a^3) / (6 * (b - a)^2) }
  right <- if (isTRUE(all.equal(b, c))) { 0.5 * b } else
    { (2 * b^3 - 3 * c * b^2 + c^3) / (6 * (c - b)^2) }
  left + right
}

#' @rdname tri_split
#' @export
sd_tri_split <- function(a, b, c) {
  sqrt((a^2 + b^2 + c^2 - a * b - a * c - b * c) / 18)
}

#' Define an uncertain input variable
#'
#' Three ways of describing the uncertainty, matching the DoubletCalc GUI:
#' by explicit minimum / median / maximum, by a low-high percentile pair, or by
#' a plus/minus one-standard-deviation pair.
#'
#' Percentile convention follows subsurface practice: \strong{P90 is the LOW
#' value} (90 percent chance of exceeding it) and \strong{P10 the HIGH value}.
#'
#' @param median the median (also called base case) value.
#' @param min,max explicit bounds.
#' @param p90,p10 low and high percentile values.
#' @param minus_sd,plus_sd values one standard deviation below and above,
#'   mapped through the 15.87 percent / 84.13 percent quantiles.
#' @param min_zero logical; clip the lower bound at zero (sensible for
#'   permeability, thickness and net-to-gross).
#' @return an object of class \code{gd_uncertain}.
#' @examples
#' uncertain(median = 200, p90 = 80, p10 = 450)          # permeability, mD
#' uncertain(median = 100, minus_sd = 80, plus_sd = 125) # thickness, m
#' uncertain(median = 0.9, min = 0.7, max = 1.0)         # net-to-gross
#' @export
uncertain <- function(median, min = NULL, max = NULL,
                      p90 = NULL, p10 = NULL,
                      minus_sd = NULL, plus_sd = NULL,
                      min_zero = TRUE) {
  b <- median
  if (!is.null(min) && !is.null(max)) {
    a <- min
    cc <- max
  } else if (!is.null(p90) && !is.null(p10)) {
    k <- sqrt(0.2)
    a  <- (p90 - b * k) / (1 - k)
    cc <- (p10 - b * k) / (1 - k)
  } else if (!is.null(minus_sd) && !is.null(plus_sd)) {
    k <- sqrt(2 * 0.1587)
    a  <- (minus_sd - b * k) / (1 - k)
    cc <- (plus_sd  - b * k) / (1 - k)
  } else {
    stop("Supply min+max, or p90+p10, or minus_sd+plus_sd.")
  }
  if (min_zero && a < 0) {
    warning("Lower bound clipped from ", signif(a, 4), " to 0; the resulting ",
            "distribution no longer honours the requested low percentile ",
            "exactly. Raise the low value or set min_zero = FALSE.",
            call. = FALSE)
    a <- 0
  }
  if (!(a <= b && b <= cc)) {
    stop("Inconsistent bounds: need min <= median <= max (got ",
       signif(a, 4), ", ", signif(b, 4), ", ", signif(cc, 4), ").")
  }
  structure(list(a = a, b = b, c = cc), class = "gd_uncertain")
}

#' @export
print.gd_uncertain <- function(x, ...) {
  cat(sprintf("<gd_uncertain> min %.4g | median %.4g | max %.4g  (mean %.4g, sd %.4g)\n",
              x$a, x$b, x$c, mean_tri_split(x$a, x$b, x$c),
              sd_tri_split(x$a, x$b, x$c)))
  invisible(x)
}

#' Draw stratified samples from an uncertain variable
#'
#' Reproduces \code{TnoDistributionVarTriangular.generateSamples()}: the
#' cumulative probability axis is divided into \code{n} equal strata, one
#' uniform draw is taken inside each, and the resulting values are randomly
#' permuted so that variables are not correlated by construction. This is Latin
#' hypercube sampling on one dimension and converges much faster than naive
#' Monte Carlo.
#'
#' @param x a \code{gd_uncertain}, or a plain numeric treated as a constant.
#' @param n number of samples.
#' @return numeric vector of length \code{n}.
#' @export
sample_uncertain <- function(x, n) {
  if (!inherits(x, "gd_uncertain")) {
    return(rep_len(x, n))
  }
  strata <- (seq_len(n) - 1 + stats::runif(n)) / n
  qtri_split(strata, x$a, x$b, x$c)[sample.int(n)]
}

#' Monte Carlo simulation of doublet performance
#'
#' Repeats the deterministic calculation over samples of the uncertain aquifer
#' properties, as DoubletCalc does.  When the aquifer top depth is sampled, the
#' well trajectories are stretched or shortened accordingly (the thickest
#' completion section absorbs the change), so that well length stays consistent
#' with reservoir depth.
#'
#' @param d a \code{gd_doublet} defining the base case.
#' @param n number of realisations.
#' @param permeability,thickness,ntg,salinity,well_distance optional
#'   \code{gd_uncertain} objects (or scalars) overriding the base case. Units
#'   are those of \code{\link{aquifer_spec}}: permeability in m2, salinity as a
#'   mass fraction.
#' @param top_depth_prod,top_depth_inj optional \code{gd_uncertain} objects for
#'   the aquifer top depth at each well (m TVD).
#' @param econ optional \code{gd_economics}; when supplied, NPV and UTC are
#'   computed for every realisation.
#' @param seed optional random seed for reproducibility.
#' @param progress logical; print a progress counter.
#' @return an object of class \code{gd_mc}: a data frame of realisations with
#'   the sampled inputs and the resulting outputs, plus the base case.
#' @examples
#' \dontrun{
#'   mc <- doublet_monte_carlo(my_doublet, n = 200,
#'          permeability = uncertain(mdarcy_to_m2(200),
#'                                   p90 = mdarcy_to_m2(80),
#'                                   p10 = mdarcy_to_m2(450)),
#'          thickness    = uncertain(100, minus_sd = 80, plus_sd = 125))
#'   summary(mc)
#' }
#' @export
doublet_monte_carlo <- function(d, n,
                                permeability = NULL, thickness = NULL,
                                ntg = NULL, salinity = NULL,
                                top_depth_prod = NULL, top_depth_inj = NULL,
                                well_distance = NULL,
                                econ = NULL, seed = NULL, progress = FALSE) {
  stopifnot(inherits(d, "gd_doublet"), n >= 1)
  if (!is.null(seed)) {
    set.seed(seed)
  }
  aq0 <- d$aquifer

  draw <- function(u, default) sample_uncertain(if (is.null(u)) { default } else { u }, n)
  s_k    <- draw(permeability,   aq0$permeability)
  s_h    <- draw(thickness,      aq0$thickness)
  s_ntg  <- draw(ntg,            aq0$ntg)
  s_sal  <- draw(salinity,       aq0$salinity)
  s_dp   <- draw(top_depth_prod, aq0$top_depth_prod)
  s_di   <- draw(top_depth_inj,  aq0$top_depth_inj)
  s_L    <- draw(well_distance,  aq0$well_distance)

  base_dp <- aq0$top_depth_prod
  base_di <- aq0$top_depth_inj

  shift_well <- function(w, shift) {
    if (isTRUE(all.equal(shift, 0))) {
      return(w)
    }
    well_spec(w$name, w$section_md, w$section_tvd, w$d_inner, w$roughness,
              w$d_outer, w$segment_length, w$skin, w$pump_present,
              w$pump_depth, w$pump_efficiency, depth_shift = shift)
  }

  out <- vector("list", n)
  for (i in seq_len(n)) {
    if (progress && i %% 25 == 0) {
      message("  realisation ", i, " / ", n)
    }
    aq <- aquifer_spec(s_dp[i], s_di[i], s_h[i], s_k[i], s_ntg[i], s_sal[i],
                       s_L[i], aq0$p_top_prod, aq0$p_top_inj)
    di <- d
    di$aquifer  <- aq
    di$producer <- shift_well(d$producer, s_dp[i] - base_dp)
    di$injector <- shift_well(d$injector, s_di[i] - base_di)

    r <- try(doublet_simulate(di), silent = TRUE)
    if (inherits(r, "try-error")) {
      out[[i]] <- data.frame(ok = FALSE)
    } else {
      row <- data.frame(
        ok = isTRUE(r$converged),
        permeability_mD = m2_to_mdarcy(s_k[i]),
        thickness_m = s_h[i], ntg = s_ntg[i],
        salinity_ppm = massfraction_to_ppm(s_sal[i]),
        top_depth_prod_m = s_dp[i], top_depth_inj_m = s_di[i],
        well_distance_m = s_L[i],
        transmissivity_Dm = r$transmissivity_dm,
        aquifer_temp_C = r$aquifer_temp,
        production_temp_C = r$production_temp,
        q_mass_kgs = r$q_mass, flow_m3h = r$q_vol_pump_m3h,
        power_MW = r$thermal_power_mw,
        pump_power_kW = r$pump_power_gross_kw,
        cop = r$cop
      )
      if (!is.null(econ)) {
        cf <- doublet_cashflow(r, econ)
        row$npv <- doublet_npv(cf)
        row$utc_per_GJ <- unname(doublet_utc(r, econ)["per_GJ"])
      }
      out[[i]] <- row
    }
  }

  ok <- logical(length(out))
  for (i in seq_along(out)) {
    ok[i] <- isTRUE(out[[i]]$ok)
  }
  df <- do.call(rbind, out[ok])
  structure(list(realisations = df, n_requested = n, n_ok = sum(ok),
                 base_case = doublet_simulate(d),
                 econ = econ),
            class = "gd_mc")
}

#' @export
print.gd_mc <- function(x, ...) {
  cat(sprintf("<gd_mc> %d of %d realisations converged\n", x$n_ok, x$n_requested))
  print(summary(x))
  invisible(x)
}

#' Percentile summary of a Monte Carlo run
#'
#' Reports P90 / P50 / P10 in subsurface convention (P90 low, P10 high)
#' alongside the base case, for every numeric output.
#'
#' @param object a \code{gd_mc}.
#' @param probs exceedance probabilities to report.
#' @param ... unused.
#' @return a data frame of quantiles, one row per output variable.
#' @export
summary.gd_mc <- function(object, probs = c(0.9, 0.5, 0.1), ...) {
  df <- object$realisations
  num <- logical(ncol(df))
  names(num) <- names(df)
  for (j in seq_along(df)) {
    num[j] <- is.numeric(df[[j]])
  }
  vars <- names(df)[num]
  q <- matrix(NA_real_, length(vars), length(probs), dimnames = list(vars, NULL))
  mu <- numeric(length(vars))
  sdv <- numeric(length(vars))
  names(mu) <- vars
  names(sdv) <- vars
  for (j in seq_along(vars)) {
    v <- df[[vars[j]]]
    q[j, ] <- stats::quantile(v, probs = 1 - probs, na.rm = TRUE)
    mu[j] <- mean(v, na.rm = TRUE)
    sdv[j] <- stats::sd(v, na.rm = TRUE)
  }
  colnames(q) <- paste0("P", probs * 100)
  cbind(as.data.frame(q), mean = mu, sd = sdv)
}

#' Probability that an output exceeds a threshold
#'
#' The "probability of success" curve that motivates the whole probabilistic
#' approach: for example, the chance that a doublet delivers more than a
#' contractually agreed thermal power, or that NPV is positive.
#'
#' @param mc a \code{gd_mc}.
#' @param variable column name in \code{mc$realisations}, e.g. \code{"power_MW"}.
#' @param threshold numeric threshold.
#' @return probability of exceedance.
#' @examples
#' \dontrun{ prob_exceeds(mc, "power_MW", 8) }
#' @export
prob_exceeds <- function(mc, variable, threshold) {
  v <- mc$realisations[[variable]]
  if (is.null(v)) {
    stop("No such output: ", variable)
  }
  mean(v > threshold, na.rm = TRUE)
}

#' Empirical exceedance curve for a Monte Carlo output
#'
#' @inheritParams prob_exceeds
#' @return a data frame with sorted values and their exceedance probability,
#'   ready to plot.
#' @export
exceedance_curve <- function(mc, variable) {
  v <- sort(mc$realisations[[variable]], decreasing = TRUE)
  data.frame(value = v, exceedance = seq_along(v) / length(v))
}
