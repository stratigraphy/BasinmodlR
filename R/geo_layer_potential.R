# layer_potential.R -- from "a layer at depth" to geothermal potential
#
# Start with a depth, a thickness and a lithology (nothing else is needed):
# Porosity from the compaction law at the MAXIMUM burial depth
# (compaction is irreversible, so an uplifted layer keeps the porosity
# it had at its deepest burial; if the burial history is unknown the
# current depth is used and the result is flagged),
# Permeability from a well-calibrated porosity-permeability fit when one
# exists, otherwise from a lithology-based relation (Kozeny-Carman),
# Temperature from a gradient or from a basin model,
# Power, flow and cost from the closed-form screen or the full engine.
# Layers can come by hand, from well tops, or straight from a
# run_basin_model() result.

#' Lithology parameters for compaction and permeability
#'
#' \describe{
#'   \item{\code{phi0}, \code{c_km}}{depositional porosity and porosity-depth
#'     coefficient (1/km) of \eqn{\phi = \phi_0 e^{-c z}}: Sclater & Christie (1980) as
#'     tabulated by Allen & Allen (2013).}
#'   \item{\code{grain_mm}, \code{knockdown}}{Kozeny-Carman grain diameter (mm) and
#'     a multiplier below one for tortuosity, cement and clay in the pores.
#'     These two are ASSUMPTIONS, chosen so that clean sandstone at 20 \% porosity gives
#'     a few hundred mD; replace them from local core data.}
#'   \item{\code{sd_decades}}{one standard deviation of log10 permeability around the relation (assumed).}
#'   \item{\code{ntg}}{default net-to-gross for the layer (assumed).}
#' }
#' Carbonates are deliberately left out: their matrix porosity-permeability
#' relation is unreliable and flow is often fracture- or karst-controlled.
#' Add a row for your own lithology with \code{custom}.
#' @param custom optional data frame with the same columns, rows added or replacing.
#' @return data frame with one row per lithology.
#' @export
lithology_table <- function(custom = NULL) {
  t <- data.frame(
    lithology = c("sandstone", "shaly_sandstone", "shale", "chalk"),
    phi0 = c(0.49, 0.56, 0.63, 0.70), c_km = c(0.27, 0.39, 0.51, 0.71),
    grain_mm = c(0.20, 0.08, 0.002, 0.003), knockdown = c(0.10, 0.05, 1, 0.10),
    sd_decades = c(0.7, 0.8, 1.0, 0.8), ntg = c(1, 0.5, 0, 1),
    stringsAsFactors = FALSE)
  if (!is.null(custom)) {
    stopifnot(all(names(t) %in% names(custom)))
    t <- rbind(t[!t$lithology %in% custom$lithology, ], custom[, names(t)])
  }
  rownames(t) <- t$lithology
  t
}

.lith <- function(name, table) {
  i <- match(name, table$lithology)
  if (anyNA(i)) {
    stop("Unknown lithology: ", paste(unique(name[is.na(i)]), collapse = ", "),
                     ". See lithology_table().", call. = FALSE)
  }
  table[i, , drop = FALSE]
}

#' Mean porosity of a layer from the compaction law at maximum burial
#'
#' \eqn{\bar\phi = \phi_0/(c h)\,(e^{-c z_1} - e^{-c z_2})} between the burial depths of
#' the top and base of the layer.  An uplifted layer is evaluated at its maximum burial depth
#' (present depth plus \code{uplift_m}) because compaction does not reverse.
#' @param top_m,base_m present depth of top and base (m below the sediment surface).
#' @param phi0,c_km compaction parameters (see \code{\link{lithology_table}}).
#' @param uplift_m exhumation since maximum burial (m, default 0).  If \code{max_burial_m}
#'   (maximum burial depth of the layer mid-point) is given instead, it is used to derive
#'   the uplift.
#' @param max_burial_m maximum burial depth of the layer mid-point (m).
#' @return data frame: \code{porosity}, \code{burial_mid_m} (depth used), \code{uplift_m}.
#' @export
porosity_at_burial <- function(top_m, base_m, phi0, c_km, uplift_m = 0, max_burial_m = NULL) {
  mid <- (top_m + base_m) / 2
  if (!is.null(max_burial_m)) {
    uplift_m <- pmax(0, max_burial_m - mid)
  }
  uplift_m <- rep_len(uplift_m, length(top_m))
  c1 <- c_km / 1000
  z1 <- top_m + uplift_m
  z2 <- base_m + uplift_m
  phi <- phi0 / (c1 * (z2 - z1)) * (exp(-c1 * z1) - exp(-c1 * z2))
  data.frame(porosity = phi, burial_mid_m = (z1 + z2) / 2, uplift_m = uplift_m)
}

#' Permeability from porosity and lithology
#'
#' Priority: a locally calibrated fit (\code{fit}, from \code{\link{fit_poroperm}}) when given,
#' otherwise Kozeny-Carman,
#' \eqn{k = K_d \, d^2/180 \cdot \phi^3/(1-\phi)^2}, with grain diameter \eqn{d} and a
#' knockdown \eqn{K_d} by lithology.
#' @param phi porosity (fraction).
#' @param lithology character, a row of \code{\link{lithology_table}}.
#' @param fit optional \code{gx_poroperm} that overrides the lithology relation.
#' @param shift_sd standard deviations to shift (\code{-1} low case, \code{+1} high case).
#' @param table a lithology table.
#' @return permeability in mD.
#' @export
perm_from_lithology <- function(phi, lithology, fit = NULL, shift_sd = 0, table = lithology_table()) {
  if (!is.null(fit)) {
    return(perm_from_porosity(phi, fit, shift_sd))
  }
  L <- .lith(rep_len(lithology, length(phi)), table)
  d <- L$grain_mm * 1e-3
  k_m2 <- L$knockdown * d^2 / 180 * phi^3 / (1 - phi)^2
  k_md <- k_m2 / 9.869233e-16
  k_md * 10^(shift_sd * L$sd_decades)
}

#' Prospect table from layers: minimum input depth and thickness
#'
#' Everything above depth and thickness is optional and is filled in, in this order, when
#' missing (the table records which route each value took):
#' \enumerate{
#'   \item \strong{lithology}: given, otherwise \code{default_lithology} (flagged \code{"assumed"});
#'   \item \strong{net-to-gross}: given, otherwise the lithology default;
#'   \item \strong{porosity}: given (\code{phi}), otherwise the compaction law of the lithology (or the
#'     layer's own \code{phi0}/\code{c_km}) at the maximum burial depth (\code{uplift_m} or
#'     \code{max_burial_m}), otherwise at the current depth;
#'   \item \strong{permeability}: given (\code{perm_md}), otherwise a well-calibrated \code{fit}, otherwise the
#'     lithology relation at that porosity;
#'   \item \strong{temperature}: given (\code{temp_c}), otherwise surface temperature plus gradient times depth.
#' }
#' Rows with missing depth or thickness are dropped.
#'
#' @param layers data frame with \code{top_depth} (m) and \code{thickness} (m) (or \code{base_depth}, then thickness = base - top), plus any of:
#'   \code{id, x, y, lithology, ntg, phi, perm_md, temp_c, uplift_m, max_burial_m} (maximum burial
#'   of the layer mid-point), \code{phi0, c_km} (layer's own compaction law, e.g. from a basin model),
#'   \code{salinity_ppm, gradient_c_km, surface_temp}.
#' @param gradient_c_km,surface_temp,salinity_ppm used where a layer has no own value.
#' @param fit optional \code{gx_poroperm} (well-calibrated), used before the lithology relation.
#' @param table lithology table, see \code{\link{lithology_table}}.
#' @param default_lithology lithology assumed where none is given.
#' @return a \code{gx_prospects} with extra columns \code{lithology}, \code{porosity}, and the
#'   provenance columns \code{lithology_basis} (\code{"given"}/\code{"assumed"}), \code{ntg_basis},
#'   \code{porosity_basis} (\code{"given"}, \code{"max burial"}, \code{"current depth"}),
#'   \code{perm_basis} (\code{"given"}, \code{"well fit"}, \code{"lithology + porosity"}) and
#'   \code{temp_basis} (\code{"given"}/\code{"gradient"}); permeability low/high cases in
#'   \code{perm_p90_md}/\code{perm_p10_md} (P90/P10 of the lithology or fit scatter).
#' @export
layers_to_prospects <- function(layers, gradient_c_km = 31, surface_temp = 10,
                                salinity_ppm = 100000, fit = NULL, table = lithology_table(),
                                default_lithology = "sandstone") {
  L <- as.data.frame(layers)
  if ("base_depth" %in% names(L) && "top_depth" %in% names(L)) {     # thickness from top and base
    tb <- L$base_depth - L$top_depth
    L$thickness <- if ("thickness" %in% names(L)) { ifelse(is.finite(L$thickness), L$thickness, tb) } else { tb }
  }
  if (!all(c("top_depth", "thickness") %in% names(L))) {
    stop("Layers need `top_depth` and `thickness` (or `base_depth`).")
  }
  L <- L[is.finite(L$top_depth) & is.finite(L$thickness) & L$thickness > 0 & L$top_depth >= 0, , drop = FALSE]
  n <- nrow(L)
  if (!n) {
    stop("No layer with finite depth and positive thickness.")
  }
  col <- function(nm, default = NA) if (nm %in% names(L)) { L[[nm]] } else { rep(default, n) }
  # lithology and net-to-gross
  lith <- as.character(col("lithology", NA_character_))
  lith_basis <- ifelse(is.na(lith), "assumed", "given")
  lith[is.na(lith)] <- default_lithology
  tb <- .lith(lith, table)
  ntg <- col("ntg")
  ntg_basis <- ifelse(is.na(ntg), "lithology", "given")
  ntg[is.na(ntg)] <- tb$ntg[is.na(ntg)]
  # porosity
  phi0 <- col("phi0")
  phi0 <- ifelse(is.na(phi0), tb$phi0, phi0)
  c_km <- col("c_km")
  c_km <- ifelse(is.na(c_km), tb$c_km, c_km)
  base <- L$top_depth + L$thickness
  up <- col("uplift_m")
  mb <- col("max_burial_m")
  mid <- L$top_depth + L$thickness / 2
  upl <- ifelse(!is.na(mb), pmax(0, mb - mid), ifelse(!is.na(up), pmax(up, 0), 0))
  known_burial <- !is.na(mb) | !is.na(up)
  pb <- porosity_at_burial(L$top_depth, base, phi0, c_km, upl)
  phi <- pb$porosity
  phi_basis <- ifelse(known_burial, "max burial", "current depth")
  phi_given <- col("phi")
  sel <- !is.na(phi_given)
  phi[sel] <- phi_given[sel]
  phi_basis[sel] <- "given"
  # permeability
  z90 <- stats::qnorm(0.9)    # P90 / P10 of a log-normal scatter around the relation
  if (is.null(fit)) {
    sdd <- tb$sd_decades
    perm <- perm_from_lithology(phi, lith, NULL, 0, table)
    pbasis <- rep("lithology + porosity", n)
  } else {
    sdd <- rep(fit$sd_decades, n)
    perm <- perm_from_porosity(phi, fit, 0)
    pbasis <- rep("well fit", n)
  }
  pg <- col("perm_md")
  sel <- !is.na(pg)
  perm[sel] <- pg[sel]
  pbasis[sel] <- "given"
  lo <- perm * 10^(-z90 * sdd)
  hi <- perm * 10^(z90 * sdd)
  # temperature
  temp <- col("temp_c")
  st <- col("surface_temp", surface_temp)
  st[is.na(st)] <- surface_temp
  grad_in <- col("gradient_c_km", gradient_c_km)
  grad_in[is.na(grad_in)] <- gradient_c_km
  grad <- ifelse(is.na(temp), grad_in, (temp - st) / mid * 1000)
  temp_basis <- ifelse(is.na(temp), "gradient", "given")
  sal <- col("salinity_ppm", salinity_ppm)
  sal[is.na(sal)] <- salinity_ppm
  ids <- if ("id" %in% names(L)) { as.character(L$id) } else { sprintf("L%02d", seq_len(n)) }
  p <- data.frame(id = ids, x = col("x", 0), y = col("y", 0), top_depth = L$top_depth,
                  thickness = L$thickness, permeability_md = pmax(perm, 1e-9),
                  ntg = pmin(pmax(ntg, 1e-3), 1), salinity_ppm = sal, surface_temp = st,
                  gradient_c_km = pmax(grad, 1e-3), stringsAsFactors = FALSE)
  p$perm_p90_md <- pmax(lo, 1e-9)
  p$perm_p10_md <- pmax(hi, 1e-9)
  p$lithology <- lith
  p$porosity <- phi
  p$uplift_m <- pb$uplift_m
  p$lithology_basis <- lith_basis
  p$ntg_basis <- ntg_basis
  p$porosity_basis <- phi_basis
  p$perm_basis <- pbasis
  p$temp_basis <- temp_basis
  if ("cell" %in% names(L)) {
    p$cell <- L$cell
  }
  prospect_table(p)
}

#' Geothermal potential of every layer in a column
#'
#' The one-call answer to "what could this stack give me?": porosity, permeability,
#' temperature, flow and power for each layer, so the best interval and the depth below
#' which temperature is no longer the limit are visible at once.  Layers whose
#' net-to-gross is zero (shale) get zero power.
#'
#' @param layers see \code{\link{layers_to_prospects}}.
#' @param t_inj injection temperature (degC).
#' @param engine \code{"full"} runs the doublet engine for each layer (wellbore, pump,
#'   breakthrough check; a few tenths of a second per layer), \code{"fast"} the closed-form
#'   screen (use \code{dp_bar} or calibrate it).
#' @param design a \code{\link{well_design}} (full engine).
#' @param dp_bar effective overpressure for the fast screen (bar).
#' @param spacing_m well spacing for the fast screen (m).
#' @param min_ntg layers below this net-to-gross are not evaluated.
#' @param ... passed to \code{\link{layers_to_prospects}} (gradient, surface temperature,
#'   salinity, \code{fit}, \code{table}).
#' @return a data frame, one row per layer, ordered by depth, of class \code{gx_column}.
#'   \code{power_low_mw}/\code{power_high_mw} belong to the P90/P10 permeability cases.
#' @export
column_potential <- function(layers, t_inj = 40, engine = c("full", "fast"),
                             design = well_design(), dp_bar = NULL, spacing_m = 1500,
                             min_ntg = 0.05, ...) {
  engine <- match.arg(engine)
  p <- layers_to_prospects(layers, ...)
  p <- p[order(p$top_depth), ]
  use <- p$ntg >= min_ntg
  out <- data.frame(id = p$id, lithology = p$lithology, top_depth = p$top_depth,
                    thickness = p$thickness, porosity = round(p$porosity, 3),
                    lithology_basis = p$lithology_basis, porosity_basis = p$porosity_basis, perm_md = p$permeability_md,
                    perm_low_md = p$perm_p90_md, perm_high_md = p$perm_p10_md,
                    perm_basis = p$perm_basis, ntg = p$ntg, stringsAsFactors = FALSE)
  out$kh_dm <- p$permeability_md * p$thickness * p$ntg / 1000
  out$temp_c <- p$surface_temp + p$gradient_c_km * (p$top_depth + p$thickness / 2) / 1000
  out$power_mw <- NA_real_
  out$flow_m3h <- NA_real_
  out$power_low_mw <- NA_real_
  out$power_high_mw <- NA_real_
  out$status <- ifelse(use, "ok", "not evaluated (net-to-gross)")
  out$power_mw[!use] <- 0
  if (any(use)) {
    pu <- p[use, ]
    if (engine == "fast") {
      f <- function(k) screen_mwth(pu$top_depth, pu$thickness, k, ntg = pu$ntg,
                                   salinity = pu$salinity_ppm / 1e6, t_inj = t_inj, spacing_m = spacing_m,
                                   skin = 0, dp_bar = dp_bar, gradient_c_km = pu$gradient_c_km,
                                   surface_temp = pu$surface_temp)
      mid <- f(pu$permeability_md)
      out$power_mw[use] <- mid$mwth
      out$flow_m3h[use] <- mid$q_m3h
      out$power_low_mw[use] <- f(pu$perm_p90_md)$mwth
      out$power_high_mw[use] <- f(pu$perm_p10_md)$mwth
    } else {
      cl <- client_report("Layer screening", "Layer potential", "BasinmodlR", heat_price = 10,
                          injection_temp = t_inj, full_load_hours = 6000)
      run <- function(pr) {
        s <- screen_prospects(pr, cl, design, example_assumptions(), mc_n = 0, cores = 1)
        r <- s$results
        r[match(pr$id, r$id), ]
      }
      r0 <- run(pu)
      out$power_mw[use] <- r0$power_mw
      out$flow_m3h[use] <- r0$flow_m3h
      out$status[use] <- r0$status
      lo <- pu
      lo$permeability_md <- lo$perm_p90_md
      hi <- pu
      hi$permeability_md <- hi$perm_p10_md
      out$power_low_mw[use] <- run(lo)$power_mw
      out$power_high_mw[use] <- run(hi)$power_mw
    }
    for (v in c("power_mw", "power_low_mw", "power_high_mw")) {
      out[[v]] <- ifelse(is.na(out[[v]]), NA_real_, pmax(out[[v]], 0))
    }
    out$status[use & !is.na(out$power_mw) & out$power_mw <= 0 & out$temp_c <= t_inj + 1] <- "no heat above injection temperature"
  }
  structure(out, class = c("gx_column", "data.frame"), engine = engine, t_inj = t_inj)
}

#' Plot a column's potential against depth
#' @param x a \code{gx_column}.
#' @param ... unused.
#' @export
plot.gx_column <- function(x, ...) {
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar))
  graphics::par(mfrow = c(1, 3), mar = c(4.2, 4.2, 3, 1))
  zm <- x$top_depth + x$thickness / 2
  ylim <- rev(range(c(x$top_depth, x$top_depth + x$thickness)))
  graphics::plot(x$temp_c, zm, ylim = ylim, pch = 19, xlab = "temperature (degC)", ylab = "depth (m)",
                 main = "Temperature")
  graphics::plot(x$perm_md, zm, ylim = ylim, log = "x", xlim = range(c(x$perm_low_md, x$perm_high_md), na.rm = TRUE), pch = 19, xlab = "permeability (mD)", ylab = "",
                 main = "Permeability (bars: low-high)")
  graphics::segments(x$perm_low_md, zm, x$perm_high_md, zm)
  graphics::plot(x$power_mw, zm, ylim = ylim, pch = 19, xlab = "thermal power (MW)", ylab = "",
                 main = "Doublet power", xlim = range(c(0, x$power_high_mw, x$power_mw), na.rm = TRUE))
  graphics::segments(x$power_low_mw, zm, x$power_high_mw, zm)
  invisible(x)
}

#' Layers from a BasinmodlR run
#'
#' Turns a \code{\link{run_basin_model}()} result into a layer table at one age
#' (default today): present depth and thickness, the porosity-depth law of each unit, the
#' maximum burial depth reached over the whole history, and the modelled mid-layer
#' temperature.  Names of the units are carried as \code{id}.  Lithology is not guessed:
#' the units' own \code{phi0} and \code{ck} are used, and \code{lithology} (a named vector
#' unit name -> lithology) can be added for the permeability relation.
#' @param res a \code{basin_model}.
#' @param age age (Ma) of the snapshot.
#' @param lithology optional named character vector, names are unit names.
#' @param use_model_porosity if \code{TRUE} the model's porosity is passed on as \code{phi}
#'   (it already includes irreversible compaction); if \code{FALSE}, porosity is recomputed
#'   from the law at the maximum burial depth.
#' @return a layer table for \code{\link{layers_to_prospects}}.
#' @export
layers_from_basin_model <- function(res, age = 0, lithology = NULL, use_model_porosity = FALSE) {
  stopifnot(inherits(res, "basin_model"))
  p <- res$profile
  now <- p[p$age == age, ]
  unit_f <- factor(p$unit)
  unit_z <- split(p$z_mid, unit_f)
  mx <- rep(NA, nlevels(unit_f))
  names(mx) <- levels(unit_f)
  for (i in seq_along(unit_z)) {
    if (length(unit_z[[i]])) {
      mx[i] <- max(unit_z[[i]])
    }
  }
  u <- res$units[now$unit, ]
  out <- data.frame(id = now$name, top_depth = now$z_top, thickness = now$h,
                    phi0 = u$phi0, c_km = u$ck, max_burial_m = as.numeric(mx[as.character(now$unit)]),
                    temp_c = now$T_mid, stringsAsFactors = FALSE)
  out$max_burial_m <- pmax(out$max_burial_m, now$z_mid)
  if (!is.null(lithology)) {
    out$lithology <- unname(lithology[now$name])
  }
  if (use_model_porosity) {
    out$phi <- now$porosity
  }
  out[order(out$top_depth), ]
}
