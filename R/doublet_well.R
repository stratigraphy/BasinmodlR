# 03-well.R -- wellbore geometry, hydraulics and the coupled
# pressure / energy traverse
#
# Ports tno.geoenergy.doubletcalc.TnoPipe and TnoGeoThermalWell, and
# equations A5-A13 of Van Wees et al. (2012).
#
# Sign conventions (identical to the Java original):
# * z is NEGATIVE downwards; node 0 is the wellhead (z = 0).
# * Along-hole length l increases downwards from node 0.
# * A POSITIVE mass rate flows from node 0 towards the last node
# (i.e. downwards -- injection); a NEGATIVE mass rate flows upwards
# (production).

# Section lookup helpers (port of TnoPipe.getSectionIndex/getSectionValue).
# The well is specified as a small number of completion SECTIONS (each with
# its own inner diameter and roughness); the solver works on many equal-length
# SEGMENTS.  Where a segment straddles a section boundary the property is
# linearly blended, exactly as in DoubletCalc.

.section_index <- function(length_ah, section_md, segment_length) {
  n <- length(section_md)
  for (i in seq_len(n)) {
    if (section_md[i] >= length_ah) {
      return(c(i, 1))
    }
    if (section_md[i] >= length_ah - segment_length) {
      return(c(i, 1 - ((length_ah - section_md[i]) / segment_length)))
    }
  }
  c(n, 1)   # clamp to the deepest section (unreachable for l <= total MD)
}

.section_value <- function(arr, idx) {
  section <- idx[1]
  scale   <- min(idx[2], 1)
  if (scale < 1 && section < length(arr)) {
    scale * arr[section] + (1 - scale) * arr[section + 1]
  } else {
    arr[section]
  }
}

#' Define a well (tubing string) for the doublet model
#'
#' Builds the segmented representation of one well: node depths, per-segment
#' inclination, inner diameter and roughness, and the location of the pump.
#'
#' @param name character label, e.g. "producer".
#' @param section_md numeric vector of along-hole (measured) depths (m) at the
#'   BASE of each completion section, increasing. The last value is total MD.
#' @param section_tvd numeric vector, same length, of true vertical depths (m,
#'   positive downwards) at the base of each section. Set equal to
#'   \code{section_md} for a vertical well.
#' @param d_inner numeric vector, same length, inner diameter of each section (m).
#' @param roughness numeric vector, same length, absolute inner-wall roughness
#'   of each section (m).
#' @param d_outer scalar outer radius reference used for the aquifer inflow term:
#'   the OUTER diameter of the well at reservoir level (m).
#' @param segment_length_target target discretisation length (m); the actual
#'   segment length is total MD divided by the rounded segment count. 100 m is
#'   the value used in the published method; 25-50 m is a good convergence check.
#' @param skin dimensionless skin factor for this well (positive = damage,
#'   negative = stimulated / inclined / fractured).
#' @param pump_present logical; \code{TRUE} for the producer in a standard
#'   doublet, \code{FALSE} for the injector.
#' @param pump_depth depth of the electrical submersible pump (m TVD, positive
#'   downwards). Ignored when \code{pump_present} is \code{FALSE}.
#' @param pump_efficiency overall pump (and, if combined, injection pump)
#'   efficiency, 0 < eta <= 1.
#' @param depth_shift optional vertical shift (m) applied to the well when the
#'   aquifer top depth is perturbed relative to the trajectory as specified,
#'   e.g. inside a Monte Carlo loop. The thickest completion section is
#'   stretched or shrunk and everything below it is translated, as in
#'   DoubletCalc. POSITIVE values mean the target is DEEPER, so the well is
#'   lengthened; negative values shorten it.
#'
#'   Sign note: DoubletCalc computes this quantity as
#'   \code{base_case_depth - realised_depth}, which lengthens the well when the
#'   realised reservoir is shallower. That appears to be a sign error in the
#'   original; this port uses the physically consistent
#'   \code{realised_depth - base_case_depth}, which is what
#'   \code{\link{doublet_monte_carlo}} passes.
#' @return an object of class \code{gd_well}.
#' @examples
#' w <- well_spec("producer",
#'                section_md  = c(500, 2500),
#'                section_tvd = c(500, 2400),
#'                d_inner     = inch_to_m(c(9.625, 7.0)),
#'                roughness   = milliinch_to_m(c(1.38, 1.38)),
#'                d_outer     = inch_to_m(8.5),
#'                segment_length_target = 100,
#'                skin = 0, pump_present = TRUE, pump_depth = 500,
#'                pump_efficiency = 0.6)
#' w$n_segments
#' @export
well_spec <- function(name,
                      section_md, section_tvd,
                      d_inner, roughness, d_outer,
                      segment_length_target,
                      skin,
                      pump_present = FALSE,
                      pump_depth = 0,
                      pump_efficiency = 1,
                      depth_shift = 0) {

  n_sec <- length(section_md)
  stopifnot(length(section_tvd) == n_sec,
            length(d_inner)     == n_sec,
            length(roughness)   == n_sec,
            all(diff(section_md) > 0),
            segment_length_target > 0)
  if (any(section_tvd > section_md + 1e-9)) {
    stop("TVD cannot exceed measured depth in any section.")
  }

  # Section inclination (angle from vertical), Java: acos(dTVD/dMD)
  md_prev <- 0
  tvd_prev <- 0
  section_angle <- numeric(n_sec)
  for (s in seq_len(n_sec)) {
    ratio <- (section_tvd[s] - tvd_prev) / (section_md[s] - md_prev)
    section_angle[s] <- acos(min(max(ratio, -1), 1))
    tvd_prev <- section_tvd[s]
    md_prev <- section_md[s]
  }

  # Optional stretch/shift of the trajectory (Monte Carlo depth cases)
  if (depth_shift != 0) {
    seg_to_update <- which.max(d_inner)          # thickest section
    span <- if (seg_to_update == 1) {
      section_tvd[1]
    } else { section_tvd[seg_to_update] - section_tvd[seg_to_update - 1] }
    d_tvd <- if (span < depth_shift) { span } else { depth_shift }
    d_tvd <- max(d_tvd, -0.99 * span)   # never collapse or invert the section
    d_ah  <- d_tvd / cos(section_angle[seg_to_update])
    idx <- seg_to_update:n_sec
    section_md[idx]  <- section_md[idx]  + d_ah
    section_tvd[idx] <- section_tvd[idx] + d_tvd
  }

  total_md     <- section_md[n_sec]
  n_segments   <- max(1L, as.integer(round(total_md / segment_length_target)))
  segment_len  <- total_md / n_segments
  n_nodes      <- n_segments + 1L

  l_node <- (seq_len(n_nodes) - 1) * segment_len
  z_node <- numeric(n_nodes)
  seg_angle <- seg_d <- seg_rough <- numeric(n_segments)

  for (i in 2:n_nodes) {
    idx <- .section_index(l_node[i], section_md, segment_len)
    a   <- .section_value(section_angle, idx)
    z_node[i]        <- z_node[i - 1] - segment_len * cos(a)  # z negative down
    seg_angle[i - 1] <- a
    seg_d[i - 1]     <- .section_value(d_inner,   idx)
    seg_rough[i - 1] <- .section_value(roughness, idx)
  }

  # Locate the pump segment (port of TnoPipe.SetPump)
  pump_segment <- 1L
  if (pump_present) {
    pz <- -abs(pump_depth)                       # pump z, negative downwards
    z_end <- -section_tvd[n_sec]
    if (pz >= 0)            {
      pump_segment <- 1L
    } else if (pz <= z_end)   {
      pump_segment <- n_segments
    } else {
      hit <- which(pz > z_node[-1])
      pump_segment <- if (length(hit)) { as.integer(hit[1]) } else { n_segments }
    }
  }

  structure(list(
    name = name,
    section_md = section_md, section_tvd = section_tvd,
    section_angle = section_angle,
    d_inner = d_inner, roughness = roughness,
    d_outer = d_outer, r_outer = d_outer / 2,
    skin = skin,
    total_md = total_md, total_tvd = section_tvd[n_sec],
    n_segments = n_segments, n_nodes = n_nodes,
    segment_length = segment_len,
    l_node = l_node, z_node = z_node,
    seg_angle = seg_angle, seg_d_inner = seg_d, seg_roughness = seg_rough,
    pump_present = pump_present, pump_depth = pump_depth,
    pump_segment = pump_segment, pump_efficiency = pump_efficiency
  ), class = "gd_well")
}

#' @export
print.gd_well <- function(x, ...) {
  cat(sprintf("<gd_well> %s: MD %.0f m / TVD %.0f m, %d segments of %.1f m, skin %.2f%s\n",
              x$name, x$total_md, x$total_tvd, x$n_segments, x$segment_length,
              x$skin,
              if (x$pump_present) {
                sprintf(", pump in segment %d (%.0f m)",
                                          x$pump_segment, x$pump_depth)
              } else { "" }))
  invisible(x)
}

# Elementary pressure-drop terms (Eq. A5-A8)

#' Hydrostatic pressure change over a segment
#'
#' Second term of Eq. A5. \code{dz} is the change in z (negative downwards),
#' so going down (\code{dz < 0}) yields a positive pressure gain.
#' @param dz change in z along the segment (m).
#' @param density average brine density over the segment (kg/m3).
#' @return pressure change (Pa).
#' @export
dp_gravity <- function(dz, density) -GD_CONST[["g"]] * dz * density

#' Darcy friction factor for pipe flow
#'
#' Equation A8 (explicit Colebrook-type approximation used by DoubletCalc):
#' \deqn{f = [1.14 - 2 \log_{10}(\epsilon/D + 21.25 Re^{-0.9})]^{-2}}
#' Applied at all Reynolds numbers by the original code; it is intended for the
#' turbulent regime (Re > 5000), which is where geothermal doublets operate.
#'
#' @param re Reynolds number (-).
#' @param rel_roughness relative roughness eps/D (-).
#' @return Darcy friction factor (-).
#' @examples
#' friction_factor(re = 3e5, rel_roughness = 1.38e-3 * 25.4 / 177.8)
#' @export
friction_factor <- function(re, rel_roughness) {
  1 / (1.14 - 2 * log10(rel_roughness + 21.25 / re^0.9))^2
}

#' Reynolds number for pipe flow
#' @param density brine density (kg/m3)
#' @param velocity mean axial velocity (m/s)
#' @param d_inner inner diameter (m)
#' @param viscosity dynamic viscosity (Pa s)
#' @export
reynolds <- function(density, velocity, d_inner, viscosity) {
  density * velocity * d_inner / viscosity
}

#' Viscous (friction) pressure change over a segment
#'
#' First term of Eq. A5 combined with Eq. A6-A8.
#' @param q_mass mass rate (kg/s); sign gives flow direction.
#' @param dl segment length along hole (m); sign gives calculation direction.
#' @param density average density (kg/m3).
#' @param viscosity average dynamic viscosity (Pa s).
#' @param d_inner segment inner diameter (m).
#' @param roughness segment absolute roughness (m).
#' @return pressure change (Pa); always a loss in the flow direction.
#' @export
dp_friction <- function(q_mass, dl, density, viscosity, d_inner, roughness) {
  if (q_mass == 0) {
    return(0)
  }
  q_vol <- abs(q_mass / density)
  v     <- q_vol / (pi * 0.25 * d_inner^2)
  re    <- reynolds(density, v, d_inner, viscosity)
  f     <- friction_factor(re, roughness / d_inner)
  sgn   <- if (q_mass > 0) { -1 } else { 1 }
  sgn * f * density * dl * v^2 / (2 * d_inner)
}

#' Wellbore heat exchange with the surrounding rock
#'
#' Equation A10 (Garcia-Gutierrez et al., 2001, line-source approximation):
#' \deqn{q_h = \frac{4 \pi k_t (T_c - T_r)}{\ln(4 \alpha_t t / (\sigma r_c^2))}}
#' with sigma = exp(gamma).  DoubletCalc evaluates this with the CASING OUTER
#' DIAMETER, giving the algebraically equivalent form used here.
#'
#' Positive result = heat LOST from the brine to the rock (producer);
#' negative = heat gained (injector).
#'
#' @param temp_brine mean brine temperature over the segment (degC).
#' @param temp_rock undisturbed rock temperature at that depth (degC).
#' @param d_outer casing outer diameter (m).
#' @param k_rock thermal conductivity of the surrounding rock (W/(m K)).
#'   DoubletCalc fixes this at 3; typical sedimentary values are 1.8-3.5.
#' @param alpha_rock thermal diffusivity of the surrounding rock (m2/s).
#'   DoubletCalc fixes this at 1.2e-6.
#' @param time heat-exchange duration (s). DoubletCalc uses one year, the point
#'   at which the near-well rock is assumed to be near thermal equilibrium.
#' @return heat exchange per unit well length (W/m).
#' @export
wellbore_heat_loss <- function(temp_brine, temp_rock, d_outer,
                               k_rock = 3, alpha_rock = 1.2e-6,
                               time = GD_SECONDS_PER_YEAR) {
  4 * pi * k_rock * (temp_brine - temp_rock) /
    log(16 * alpha_rock * time / (GD_CONST[["exp_euler"]] * d_outer^2))
}

# Coupled pressure / temperature traverse along a well

#' Solve pressure and temperature along a well
#'
#' Marches segment by segment, solving the pressure balance (Eq. A1-A8) and,
#' when \code{temp_method = "implicit"}, the energy balance (Eq. A10-A13)
#' simultaneously by the secant method -- the scheme used by DoubletCalc.
#'
#' @param well a \code{gd_well} from \code{\link{well_spec}}.
#' @param q_mass mass rate (kg/s). Positive = flow from node 1 downwards
#'   (injection); negative = flow upwards (production).
#' @param p_start pressure at the first node of the CALCULATION direction (Pa).
#' @param t_start temperature at that node (degC). Used only when
#'   \code{temp_method = "implicit"}.
#' @param pump_pressure pump pressure difference (Pa); applied in the pump
#'   segment only, and only if the well has a pump.
#' @param direction \code{"begin_to_end"} marches from the wellhead down,
#'   \code{"end_to_begin"} from the reservoir up.
#' @param temp_method \code{"implicit"} solves the energy balance;
#'   \code{"explicit"} keeps the temperature profile in \code{temperature} fixed
#'   (used to build the static hydrostatic column).
#' @param salinity per-node salinity mass fraction; recycled if length 1.
#' @param temp_env per-node undisturbed rock temperature (degC); recycled.
#' @param temperature optional per-node starting temperature profile; required
#'   for \code{temp_method = "explicit"}.
#' @param k_rock,alpha_rock,heat_time passed to \code{\link{wellbore_heat_loss}}.
#' @param tol_p pressure-balance tolerance (Pa).
#' @param tol_e energy-balance tolerance (W/m).
#' @param max_iter maximum secant iterations per segment.
#' @return a list with per-node vectors (\code{pressure}, \code{temperature},
#'   \code{density}, \code{viscosity}, \code{cp}, \code{q_vol}) and the totals
#'   \code{dp_total}, \code{dt_total}, \code{dp_gravity}, \code{dp_friction},
#'   \code{dp_pump}, plus a \code{converged} flag.
#' @export
well_traverse <- function(well, q_mass, p_start, t_start, pump_pressure = 0,
                          direction = c("begin_to_end", "end_to_begin"),
                          temp_method = c("implicit", "explicit"),
                          salinity, temp_env, temperature = NULL,
                          k_rock = 3, alpha_rock = 1.2e-6,
                          heat_time = GD_SECONDS_PER_YEAR,
                          tol_p = 10, tol_e = 10, max_iter = 100) {

  direction   <- match.arg(direction)
  temp_method <- match.arg(temp_method)
  n  <- well$n_nodes
  ns <- well$n_segments

  salinity <- rep_len(salinity, n)
  temp_env <- rep_len(temp_env, n)

  p  <- numeric(n)
  tt <- if (is.null(temperature)) { numeric(n) } else { rep_len(temperature, n) }
  if (temp_method == "explicit" && is.null(temperature)) {
    stop("`temperature` must be supplied when temp_method = 'explicit'.")
  }

  rho <- mu <- cp <- qv <- numeric(n)

  sign_flow <- sign(q_mass)
  sign_calc <- if (direction == "begin_to_end") { 1 } else { -1 }
  pump_p    <- if (isTRUE(well$pump_present)) { pump_pressure } else { 0 }

  i_start <- if (direction == "begin_to_end") { 1L } else { n }
  p[i_start]  <- p_start
  if (temp_method == "implicit") {
    tt[i_start] <- t_start
  }

  rho[i_start] <- brine_density(p[i_start], tt[i_start], salinity[i_start])
  mu[i_start]  <- brine_viscosity(p[i_start], tt[i_start], salinity[i_start])
  cp[i_start]  <- brine_heat_capacity(p[i_start], tt[i_start], salinity[i_start])
  qv[i_start]  <- q_mass / rho[i_start]

  converged_all <- TRUE

  pressure_balance <- function(p_node, p_prev, dz, dl, rho_a, mu_a, iseg) {
    dpg <- dp_gravity(dz, rho_a)
    dpf <- dp_friction(q_mass, dl, rho_a, mu_a,
                       well$seg_d_inner[iseg], well$seg_roughness[iseg])
    dpp <- (sign_flow * sign_calc) * (if (iseg == well$pump_segment) { pump_p } else { 0 })
    p_node - p_prev - dpg - dpf - dpp
  }

  energy_balance <- function(t_node, t_prev, t_rock, dl, cp_node, cp_prev, d_out) {
    qh <- wellbore_heat_loss(0.5 * (t_node + t_prev), t_rock, d_out,
                             k_rock, alpha_rock, heat_time)
    q_mass * (t_node * cp_node - t_prev * cp_prev) / dl + qh
  }

  for (step in 2:n) {
    if (direction == "begin_to_end") {
      i <- step
      i_prev <- i - 1L
      iseg <- i - 1L
    } else {
      i <- n - step + 1L
      i_prev <- i + 1L
      iseg <- i
    }

    dl <- well$l_node[i] - well$l_node[i_prev]
    dz <- well$z_node[i] - well$z_node[i_prev]
    d_out_seg <- well$seg_d_inner[iseg] + inch_to_m(1)   # casing OD approximation

    p_prev  <- p[i_prev]
    t_prev  <- tt[i_prev]
    rho_prev <- rho[i_prev]
    mu_prev <- mu[i_prev]
    cp_prev <- cp[i_prev]

    p_km1 <- p_prev
    pb_km1 <- pressure_balance(p_km1, p_prev, dz, dl, rho_prev, mu_prev, iseg)
    p_k <- p_km1 - pb_km1                       # informed first guess

    if (temp_method == "implicit") {
      t_rock <- 0.5 * (temp_env[i_prev] + temp_env[i])
      t_km1  <- t_prev
      eb_km1 <- energy_balance(t_km1, t_prev, t_rock, dl, cp_prev, cp_prev, d_out_seg)
      t_k    <- t_prev + 0.1
    } else {
      t_k <- tt[i]
      t_km1 <- t_k
      t_rock <- 0
      eb_km1 <- 0
    }

    k <- 0L
    ok <- FALSE
    repeat {
      k <- k + 1L
      if (k > max_iter) {
        converged_all <- FALSE
        break
      }

      p_km2 <- p_km1
      p_km1 <- p_k
      t_km2 <- t_km1
      t_km1 <- t_k

      if (temp_method == "implicit") {
        rho_a <- 0.5 * (rho_prev + brine_density(p_km2, t_km1, salinity[i]))
        mu_a  <- 0.5 * (mu_prev  + brine_viscosity(p_km2, t_km1, salinity[i]))
        pb_km2 <- pressure_balance(p_km2, p_prev, dz, dl, rho_a, mu_a, iseg)
      } else {
        pb_km2 <- pb_km1
      }

      rho_a <- 0.5 * (rho_prev + brine_density(p_km1, t_km1, salinity[i]))
      mu_a  <- 0.5 * (mu_prev  + brine_viscosity(p_km1, t_km1, salinity[i]))
      pb_km1 <- pressure_balance(p_km1, p_prev, dz, dl, rho_a, mu_a, iseg)

      dpb <- (pb_km2 - pb_km1) / (p_km2 - p_km1)
      if (is.finite(dpb) && dpb != 0) {
        p_k <- p_km1 - pb_km1 / dpb
      }
      p_ok <- abs(pb_km1) < tol_p

      if (temp_method == "implicit") {
        eb_km2 <- eb_km1
        cp_node <- brine_heat_capacity(p_km1, t_km1, salinity[i])
        eb_km1  <- energy_balance(t_km1, t_prev, t_rock, dl, cp_node, cp_prev, d_out_seg)
        deb <- (eb_km2 - eb_km1) / (t_km2 - t_km1)
        if (is.finite(deb) && deb != 0) {
          t_k <- t_km1 - eb_km1 / deb
        }
        e_ok <- abs(eb_km1) < tol_e
      } else {
        e_ok <- TRUE
      }

      if (p_ok && e_ok) {
        ok <- TRUE
        break
      }
    }

    p[i]   <- p_k
    tt[i]  <- t_k
    rho[i] <- brine_density(p[i], tt[i], salinity[i])
    mu[i]  <- brine_viscosity(p[i], tt[i], salinity[i])
    cp[i]  <- brine_heat_capacity(p[i], tt[i], salinity[i])
    qv[i]  <- q_mass / rho[i]
  }

  # Totals, recomputed on the converged profile
  dpg_tot <- dpf_tot <- dpp_tot <- 0
  for (i in 2:n) {
    iseg  <- i - 1L
    dl    <- well$l_node[i] - well$l_node[i - 1]
    dz    <- well$z_node[i] - well$z_node[i - 1]
    rho_a <- 0.5 * (rho[i] + rho[i - 1])
    mu_a  <- 0.5 * (mu[i]  + mu[i - 1])
    dpg_tot <- dpg_tot + dp_gravity(dz, rho_a)
    dpf_tot <- dpf_tot + dp_friction(q_mass, dl, rho_a, mu_a,
                                     well$seg_d_inner[iseg], well$seg_roughness[iseg])
    dpp_tot <- dpp_tot + (sign_flow * sign_calc) *
      (if (iseg == well$pump_segment) { pump_p } else { 0 })
  }

  list(pressure = p, temperature = tt, density = rho, viscosity = mu,
       cp = cp, q_vol = qv,
       dp_total = p[n] - p[1], dt_total = tt[n] - tt[1],
       dp_gravity = dpg_tot, dp_friction = dpf_tot, dp_pump = dpp_tot,
       converged = converged_all)
}

#' Pressure drop between the well and the far-field aquifer
#'
#' Equations 2 and 3 of Van Wees et al. (2012) (Verruijt 1970; Dake 1978):
#' \deqn{\Delta p = Q_v \frac{\mu}{2 \pi k H N/G} \left[\ln(L / r_{out,w}) + S\right]}
#'
#' Steady radial flow with the well distance \code{L} as the outer radius, plus
#' a skin term.  Applies to both producer (drawdown) and injector (build-up).
#'
#' @param q_vol volumetric rate at reservoir conditions (m3/s).
#' @param kh_net net transmissivity k*H*N/G (m3), see \code{\link{transmissivity}}.
#' @param well_distance lateral distance between the wells at aquifer level (m).
#' @param r_outer outer radius of the well at reservoir level (m).
#' @param viscosity brine dynamic viscosity (Pa s).
#' @param skin dimensionless skin factor.
#' @return pressure difference (Pa), positive for flow into the well.
#' @examples
#' dp_well_aquifer(q_vol = 0.05, kh_net = transmissivity(mdarcy_to_m2(200), 100, 0.9),
#'                 well_distance = 1500, r_outer = inch_to_m(8.5) / 2,
#'                 viscosity = 4e-4, skin = 0)
#' @export
dp_well_aquifer <- function(q_vol, kh_net, well_distance, r_outer,
                            viscosity, skin) {
  q_vol * viscosity * (log(well_distance / r_outer) + skin) / (2 * pi * kh_net)
}
