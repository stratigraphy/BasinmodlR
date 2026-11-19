# subsurface_potential.R -- PART 1: what the subsurface can deliver
#
# Everything about the rock, nothing about clients.  All available
# subsurface data (every ThermoGIS aquifer, and any grids of your own) are
# sampled on one regular grid; for every grid cell and every aquifer the
# model stores what a doublet there could produce:
# depth, thickness, permeability, temperature, flow (m3/h, from the
# calibrated closed-form screen), well and pump cost, pump power.
# The heat a doublet delivers depends on the client's return temperature,
# so power is NOT fixed here: it is computed in part 2 (couple_potential)
# as  P = flow * rho_c * (T_reservoir - T_return_of_the_clients).
# A reference power at a reference return temperature is stored for maps.

#' One aquifer (or any reservoir layer) as a data source
#'
#' Use this for subsurface grids that are not in a ThermoGIS download: your own interpretation, a
#' foreign geological survey, a single well-tied value.  Every property is a raster (path or
#' \code{terra::SpatRaster}, any CRS) or one number for the whole layer.
#' @param name layer name used in the results.
#' @param depth top depth (m TVD), \code{thickness} (m), \code{perm_md} (mD), \code{temp_c} (degC).
#' @param thickness,perm_md,temp_c see \code{depth}.
#' @param ntg net-to-gross (raster or number, default 1).
#' @param salinity_ppm brine salinity (default: the value of \code{\link{subsurface_potential}}).
#' @return object of class \code{gx_aquifer_source}.
#' @export
aquifer_source <- function(name, depth, thickness, perm_md, temp_c, ntg = 1, salinity_ppm = NULL) {
  structure(list(name = as.character(name), depth = depth, thickness = thickness, perm_md = perm_md,
                 temp_c = temp_c, ntg = ntg, salinity_ppm = salinity_ppm), class = "gx_aquifer_source")
}

#' All aquifers of a ThermoGIS download as data sources
#' @param folder the download folder (see \code{\link{resolve_thermogis_folder}}).
#' @param aquifers optional subset.
#' @return list of \code{\link{aquifer_source}}s.
#' @export
thermogis_sources <- function(folder, aquifers = NULL) {
  rs <- resolve_thermogis_folder(folder, aquifers)
  aq <- if (is.null(rs$aquifers)) { list_aquifers(rs$folder) } else { rs$aquifers }
  out <- vector("list", length(aq))
  for (i in seq_along(aq)) {
    a <- aq[[i]]
    out[i] <- list(aquifer_source(a, .tg_find(rs$folder, a, "depth"), .tg_find(rs$folder, a, "thickness"),
                                  .tg_find(rs$folder, a, "perm_md"), .tg_find(rs$folder, a, "temp_c")))
  }
  names(out) <- names(aq)
  out
}

#' Read aquifer sources from a table (one row per layer)
#'
#' The table (CSV or data frame) has columns \code{name, depth, thickness, perm_md, temp_c} and optionally
#' \code{ntg, salinity_ppm}; each cell is a raster path or a number.  Lets QGIS users add their own layers.
#' @param x path to a CSV or a data frame.
#' @return list of \code{\link{aquifer_source}}s.
#' @export
aquifer_sources_table <- function(x) {
  d <- if (is.character(x)) { utils::read.csv(x, stringsAsFactors = FALSE, strip.white = TRUE) } else { as.data.frame(x) }
  need <- c("name", "depth", "thickness", "perm_md", "temp_c")
  if (!all(need %in% names(d))) {
    stop("Aquifer table needs columns: ", paste(need, collapse = ", "))
  }
  val <- function(v) {
    n <- suppressWarnings(as.numeric(v))
    if (!is.na(n)) {
      n
    } else {
      as.character(v)
    }
  }
  out <- vector("list", nrow(d))
  for (i in seq_len(nrow(d))) {
    ntg_i <- if ("ntg" %in% names(d) && !is.na(d$ntg[i]) && nzchar(d$ntg[i])) { val(d$ntg[i]) } else { 1 }
    sal_i <- if ("salinity_ppm" %in% names(d) && !is.na(d$salinity_ppm[i])) { as.numeric(d$salinity_ppm[i]) } else { NULL }
    out[i] <- list(aquifer_source(d$name[i], val(d$depth[i]), val(d$thickness[i]),
                                  val(d$perm_md[i]), val(d$temp_c[i]), ntg_i, sal_i))
  }
  out
}

.src_list <- function(sources) {
  if (inherits(sources, "gx_aquifer_source")) {
    return(list(sources))
  }
  if (is.character(sources)) {
    sources <- as.list(sources)
  }
  out <- list()
  for (s in sources) {
    if (inherits(s, "gx_aquifer_source")) {
      out <- c(out, list(s))
    } else if (is.character(s) && length(s) == 1 && grepl("\\.csv$", s, ignore.case = TRUE)) {
      out <- c(out, aquifer_sources_table(s))
    } else if (is.character(s) && length(s) == 1) {
      out <- c(out, thermogis_sources(s))
    } else if (is.list(s)) {
      out <- c(out, .src_list(s))
    } else {
      stop("Unknown subsurface source.")
    }
  }
  nm <- character(length(out))
  for (k in seq_along(out)) {
    nm[k] <- out[[k]][["name"]]
  }
  if (anyDuplicated(nm)) {
    for (k in which(duplicated(nm))) {
      out[[k]]$name <- paste0(nm[k], "_", k)
    }
  }
  out
}

.src_extract <- function(v, pts_sf) {
  if (is.numeric(v)) {
    return(rep(v, nrow(pts_sf)))
  }
  r <- if (inherits(v, "SpatRaster")) { v } else { terra::rast(v) }
  xy <- sf::st_coordinates(sf::st_transform(pts_sf, terra::crs(r)))
  terra::extract(r[[1]], xy)[, 1]
}

.src_extent <- function(s, crs) {
  for (w in c("depth", "temp_c", "thickness", "perm_md")) {
    v <- s[[w]]
    if (is.numeric(v)) {
      next
    }
    r <- if (inherits(v, "SpatRaster")) { v } else { terra::rast(v) }
    e <- terra::ext(terra::project(terra::as.polygons(terra::ext(r), crs = terra::crs(r)), crs))
    return(c(e$xmin, e$xmax, e$ymin, e$ymax))
  }
  NULL
}

#' Economic assumptions of a doublet project (used by both parts)
#'
#' Pre-tax, real-terms project economics.  Defaults are Dutch, roughly 2024 price level, and meant to be
#' replaced: well cost from the thesis polynomial \eqn{1.2 (0.2 z^2 + 700 z + 250000)} EUR per well,
#' surface plant 150 kEUR/MWth, pump 0.5 MEUR, transport pipeline 1 MEUR/km,
#' distribution 0.5 MEUR/km plus 100 kEUR per MW connected, fixed O&M 117 EUR/kW/yr (PBL SDE++ 2026 reference,
#' replacements included), pumping electricity at 80 EUR/MWh, 7 \% real discount rate (pretax measure), 30 years.
#' For comparison, the PBL 2026 reference for deep geothermal < 12 MWth is 8.7 MW at 2463 EUR/kW investment.
#' @param well_cost_coef,well_cost_scaling,n_wells well cost polynomial in depth (EUR per well), scaling, number of wells.
#' @param pump_capex,pump_years pump cost (EUR) and replacement interval (years).
#' @param plant_per_mw surface plant (EUR per MWth).
#' @param pipe_eur_m transport pipeline doublet -> demand cluster (EUR/m).
#' @param distribution_eur_m distribution network inside a cluster (EUR per m of client-to-centre distance).
#' @param connection_per_mw connection cost (EUR per MW of connected peak).
#' @param fixed_om fixed O&M as share of capex per year (0 when \code{fixed_om_per_kw} is used).
#' @param fixed_om_per_kw fixed O&M in EUR per kW of doublet capacity per year; default 117, the PBL SDE++ 2026
#'   reference for deep geothermal < 12 MWth (it includes pump replacements, hence \code{pump_years = 0}).
#' @param elec_price electricity (EUR/MWh); \code{pump_dp_bar}, \code{pump_eff} pump head and efficiency.
#' @param pump_dp_bar,pump_eff see \code{elec_price}.
#' @param hx_approach_k temperature loss over the heat exchanger (K); \code{pipe_loss_k_per_km} along the pipeline.
#' @param pipe_loss_k_per_km see \code{hx_approach_k}.
#' @param availability share of the year the doublet runs.
#' @param discount_rate real discount rate; \code{lifetime} years.
#' @param lifetime see \code{discount_rate}.
#' @param subsidy_eur_gj,subsidy_years production subsidy (e.g. SDE++ as EUR/GJ above the market price) and its duration.
#' @param rho_c volumetric heat capacity of the brine (MWh per m3 per K; 1.2e-3 as in the screen).
#' @return a list of class \code{gx_project_economics}.
#' @export
project_economics <- function(well_cost_coef = c(0.2, 700, 250000), well_cost_scaling = 1.2, n_wells = 2,
                              pump_capex = 5e5, pump_years = 0, plant_per_mw = 1.5e5,
                              pipe_eur_m = 1000, distribution_eur_m = 500, connection_per_mw = 1e5,
                              fixed_om = 0, fixed_om_per_kw = 117, elec_price = 80, pump_dp_bar = 30, pump_eff = 0.55,
                              hx_approach_k = 3, pipe_loss_k_per_km = 0.3, availability = 0.95,
                              discount_rate = 0.07, lifetime = 30, subsidy_eur_gj = 0, subsidy_years = 15,
                              rho_c = 1.2e-3) {
  structure(as.list(environment()), class = "gx_project_economics")
}

.well_capex <- function(depth_m, e) e$n_wells * e$well_cost_scaling *
  (e$well_cost_coef[1] * depth_m^2 + e$well_cost_coef[2] * depth_m + e$well_cost_coef[3])
.pump_kw <- function(q_m3h, e, pump_bar = NULL) {
  if (is.null(pump_bar)) {
    pump_bar <- e$pump_dp_bar
  }
  q_m3h / 3600 * pump_bar * 1e5 / e$pump_eff / 1000
}

#' Pump pressure a doublet may use
#'
#' ThermoGIS optimises the total pump pressure up to 30 \% of the hydrostatic pressure at reservoir depth
#' (pythermogis documentation, doublet model).  The hydrostatic pressure is taken with a brine density of
#' 1080 kg/m3 at mid-aquifer.
#' @param depth_mid mid-aquifer depth (m).
#' @param rule \code{"thermogis"} (30 \% of hydrostatic), a number (fixed bar), or \code{"design"}
#'   (\code{design$pump_pressure_bar}).
#' @param design a \code{\link{well_design}}, for \code{rule = "design"}.
#' @param fraction share of the hydrostatic pressure for \code{"thermogis"}.
#' @param cap_bar upper limit (bar).
#' @return bar, one value per depth.
#' @export
pump_pressure_bar <- function(depth_mid, rule = "thermogis", design = NULL, fraction = 0.3, cap_bar = Inf) {
  if (is.numeric(rule)) {
    return(pmin(rep_len(rule, length(depth_mid)), cap_bar))
  }
  if (identical(rule, "design")) {
    return(pmin(rep(design$pump_pressure_bar, length(depth_mid)), cap_bar))
  }
  if (!identical(rule, "thermogis")) {
    stop("`rule` must be \"thermogis\", \"design\" or a number.")
  }
  pmin(fraction * 1080 * 9.81 * depth_mid / 1e5, cap_bar)
}

# calibrate the closed-form screen on full-engine runs, each run at its own cell's pump pressure:
# effective overpressure = alpha x pump pressure (one alpha for the whole set)
.calibrate_alpha <- function(d, fa, design, n, salinity_ppm, pump_bar) {
  adm <- admissible_overpressure_bar(d$depth + d$thickness / 2)
  f0 <- screen_mwth(d$depth, d$thickness, d$perm_md, temp_c = d$temp_c, ntg = d$ntg, salinity = fa$salinity,
                    t_inj = fa$t_inj, spacing_m = fa$spacing_m, skin = fa$skin, dp_bar = adm)$mwth
  cand <- which(f0 > 1)
  if (length(cand) < 12) {
    cand <- which(f0 > 0.3)
  }
  if (length(cand) < 8) {
    stop("Too few productive cells to calibrate.")
  }
  ord <- cand[order(f0[cand])]
  pick <- ord[unique(round(seq(1, length(ord), length.out = min(n, length(ord)))))]
  cl <- client_report("National sample", "Calibration", "BasinmodlR", heat_price = 10,
                      injection_temp = fa$t_inj, full_load_hours = 6000)
  full <- rep(NA_real_, length(pick))
  q_full <- rep(NA_real_, length(pick))
  for (k in seq_along(pick)) {
    i <- pick[k]
    L <- data.frame(id = "k", x = 0, y = 0, top_depth = d$depth[i], thickness = d$thickness[i], perm_md = d$perm_md[i],
                    temp_c = d$temp_c[i])
    pr <- layers_to_prospects(L, salinity_ppm = salinity_ppm)
    des <- design
    des$pump_pressure_bar <- pump_bar[i]
    sr <- tryCatch(screen_prospects(pr, cl, des, example_assumptions(), mc_n = 0, cores = 1), error = function(e) NULL)
    if (!is.null(sr) && sr$results$status[1] == "ok") {
      full[k] <- sr$results$power_mw[1]
      if ("flow_m3h" %in% names(sr$results)) {
        q_full[k] <- sr$results$flow_m3h[1]
      }
    }
  }
  ok <- is.finite(full) & full >= 0.1
  if (sum(ok) < 5) {
    stop("Too few full-engine results to calibrate.")
  }
  g <- seq(0.02, 1.5, by = 0.01)
  sse <- numeric(length(g))
  for (j in seq_along(g)) {
    f <- screen_mwth(d$depth[pick], d$thickness[pick], d$perm_md[pick], temp_c = d$temp_c[pick], ntg = d$ntg[pick],
                     salinity = fa$salinity, t_inj = fa$t_inj, spacing_m = fa$spacing_m, skin = fa$skin,
                     dp_bar = g[j] * pump_bar[pick])$mwth
    use <- ok & f > 0
    if (sum(use) < 5) {
      sse[j] <- Inf
    } else {
      sse[j] <- mean((log(f[use]) - log(full[use]))^2)
    }
  }
  alpha <- g[which.min(sse)]
  fast <- screen_mwth(d$depth[pick], d$thickness[pick], d$perm_md[pick], temp_c = d$temp_c[pick], ntg = d$ntg[pick],
                      salinity = fa$salinity, t_inj = fa$t_inj, spacing_m = fa$spacing_m, skin = fa$skin,
                      dp_bar = alpha * pump_bar[pick])
  pts <- data.frame(aquifer = d$aquifer[pick], depth = d$depth[pick], thickness = d$thickness[pick], perm_md = d$perm_md[pick],
                    kh_dm = d$perm_md[pick] / 1000 * d$thickness[pick], temp_c = d$temp_c[pick], pump_bar = pump_bar[pick],
                    engine_mw = full, screen_mw = fast$mwth, screen_q_m3h = fast$q_m3h, engine_q_m3h = q_full,
                    stringsAsFactors = FALSE)
  list(alpha = alpha, dp_bar = stats::median(alpha * pump_bar[pick]),
       spearman = suppressWarnings(stats::cor(fast$mwth[ok], full[ok], method = "spearman")),
       median_ratio = stats::median(fast$mwth[ok] / full[ok]), n = sum(ok), points = pts)
}

#' Part 1: the subsurface potential of every aquifer on one grid
#'
#' Samples ALL subsurface sources on a regular grid and stores, per grid cell and aquifer, what a doublet
#' could produce there.  Nothing about clients enters, so the result can be computed once (nationally, at
#' 1 km, or for a region at 250 m), saved with \code{\link{write_potential}}, and coupled to any set of
#' clients later with \code{\link{couple_potential}}.
#'
#' Flow comes from the closed-form screen (\code{\link{screen_mwth}}) with one effective overpressure
#' calibrated on about 25 full-engine runs of the sampled cells (\code{calibrate = TRUE}); the full engine is
#' the doublet engine (\code{\link{doublet_evaluate}}).
#' @param sources ThermoGIS folder(s), \code{\link{aquifer_source}}s, a CSV for \code{\link{aquifer_sources_table}},
#'   or a list mixing them.  All are used together.
#' @param area optional \code{sf} polygon(s) or path: only cells inside.
#' @param extent optional \code{c(xmin, xmax, ymin, ymax)} in \code{crs}; default the area's or the sources' extent.
#' @param spacing_m grid spacing (m).
#' @param crs working CRS (metres).
#' @param design a \code{\link{well_design}} (well distance, skin); default skin -1 at both wells, the ThermoGIS
#'   value for deviated (45 degree) wells.
#' @param pump_pressure total pump pressure per cell: \code{"thermogis"} (default, 30 \% of the hydrostatic pressure at
#'   mid-aquifer, see \code{\link{pump_pressure_bar}}), a number (bar), or \code{"design"} (the single
#'   \code{design$pump_pressure_bar}, the behaviour before version 0.9).
#' @param pump_cap_bar upper limit of the pump pressure (bar).
#' @param dp_bar effective overpressure (bar) for every cell; \code{NULL} = calibrate on the full engine.
#' @param calibrate,n_calib see \code{dp_bar}.
#' @param salinity_ppm default brine salinity.
#' @param t_ref_return reference return temperature for the stored reference power and maps (degC).
#' @param economics \code{\link{project_economics}} used for well cost and the reference cost.
#' @param ref_hours full-load hours for the reference levelised cost.
#' @param progress print progress.
#' @return a data frame of class \code{gx_potential}: one row per cell and aquifer with \code{cell_id, x, y,
#'   aquifer, depth, thickness, perm_md, ntg, temp_c, kh_dm, q_m3h, capped, well_capex, pump_kw, ref_mwth, ref_lcoh}.
#' @export
subsurface_potential <- function(sources, area = NULL, extent = NULL, spacing_m = 1000, crs = "EPSG:28992",
                                 design = well_design(skin_prod = -1, skin_inj = -1), pump_pressure = "thermogis",
                                 pump_cap_bar = Inf, dp_bar = NULL, calibrate = TRUE, n_calib = 25,
                                 salinity_ppm = 100000, t_ref_return = 30, economics = project_economics(),
                                 ref_hours = 6000, progress = interactive()) {
  .need("terra")
  .need("sf")
  src <- .src_list(sources)
  if (!length(src)) {
    stop("No subsurface source given.")
  }
  if (!is.null(area)) {
    if (is.character(area)) {
      area <- sf::st_read(area, quiet = TRUE)
    }
    area <- sf::st_union(sf::st_make_valid(sf::st_geometry(sf::st_transform(area, crs))))
    if (is.null(extent)) {
      b <- sf::st_bbox(area)
      extent <- c(b$xmin, b$xmax, b$ymin, b$ymax)
    }
  }
  if (is.null(extent)) {
    ex <- vector("list", length(src))
    for (i in seq_along(src)) {
      ex[i] <- list(.src_extent(src[[i]], crs = crs))
    }
    names(ex) <- names(src)
    es <- do.call(rbind, ex)
    if (is.null(es)) {
      stop("Give `extent` or `area` (all sources are constants).")
    }
    extent <- c(min(es[, 1]), max(es[, 2]), min(es[, 3]), max(es[, 4]))
  }
  extent <- unname(as.numeric(extent))
  gx <- seq(ceiling(extent[1] / spacing_m) * spacing_m, extent[2], by = spacing_m)
  gy <- seq(ceiling(extent[3] / spacing_m) * spacing_m, extent[4], by = spacing_m)
  g <- expand.grid(x = gx, y = gy)
  pts <- sf::st_as_sf(g, coords = c("x", "y"), crs = crs, remove = FALSE)
  if (!is.null(area)) {
    keep <- lengths(sf::st_intersects(pts, area)) > 0
    g <- g[keep, ]
    pts <- pts[keep, ]
  }
  g$cell_id <- sprintf("c%d_%d", as.integer(round(g$x)), as.integer(round(g$y)))
  if (progress) {
    message(sprintf("%d grid cells, %d sources", nrow(g), length(src)))
  }
  one_src <- function(s) {
    ws <- c(depth = "depth", thickness = "thickness", perm_md = "perm_md", temp_c = "temp_c", ntg = "ntg")
    v <- vector("list", length(ws))
    for (k in seq_along(ws)) {
      v[k] <- list(.src_extract(s[[ws[k]]], pts))
    }
    names(v) <- names(ws)
    d <- as.data.frame(v)
    ok <- is.finite(d$depth) & is.finite(d$thickness) & d$thickness > 0 & is.finite(d$perm_md) & d$perm_md > 0 &
      is.finite(d$temp_c)
    d$ntg[!is.finite(d$ntg)] <- 1
    if (progress) {
      message(sprintf("  %-12s %d cells", s$name, sum(ok)))
    }
    if (!any(ok)) {
      return(NULL)
    }
    data.frame(cell_id = g$cell_id[ok], x = g$x[ok], y = g$y[ok], aquifer = s$name, d[ok, ],
               salinity_ppm = if (is.null(s$salinity_ppm)) { salinity_ppm } else { s$salinity_ppm }, stringsAsFactors = FALSE)
  }
  out <- vector("list", length(src))
  for (i in seq_along(src)) {
    out[i] <- list(one_src(src[[i]]))
  }
  names(out) <- names(src)
  p <- do.call(rbind, out)
  if (is.null(p)) {
    stop("No grid cell lies inside any aquifer.")
  }
  skin <- mean(c(design$skin_prod, design$skin_inj))
  fa <- list(t_inj = t_ref_return, spacing_m = design$well_distance_m, skin = skin, salinity = salinity_ppm / 1e6)
  zmid <- p$depth + p$thickness / 2
  if (identical(pump_pressure, "design")) {
    pbar <- pump_pressure_bar(zmid, "design", design, cap_bar = pump_cap_bar)
  } else {
    pbar <- pump_pressure_bar(zmid, pump_pressure, cap_bar = pump_cap_bar)
  }
  cal <- NULL
  dp_cell <- NULL
  if (!is.null(dp_bar)) {
    dp_cell <- rep_len(dp_bar, nrow(p))
  } else if (calibrate) {
    cal <- tryCatch(.calibrate_alpha(p, fa, design, n_calib, salinity_ppm, pbar), error = function(e) NULL)
    if (is.null(cal)) {
      warning("Too few productive cells to calibrate on the full engine; using 25 % of the pump pressure as the effective overpressure.",
              call. = FALSE)
      cal <- list(alpha = 0.25, dp_bar = stats::median(0.25 * pbar), spearman = NA_real_, median_ratio = NA_real_, n = 0L,
                  points = NULL)
    }
    dp_cell <- cal$alpha * pbar
  } else {
    dp_cell <- admissible_overpressure_bar(zmid)
  }
  dp_bar <- stats::median(dp_cell)
  sc <- screen_mwth(p$depth, p$thickness, p$perm_md, temp_c = p$temp_c, ntg = p$ntg, salinity = p$salinity_ppm / 1e6,
                    t_inj = t_ref_return, spacing_m = design$well_distance_m, skin = skin, dp_bar = dp_cell)
  p$pump_bar <- pbar
  p$dp_eff_bar <- dp_cell
  p$kh_dm <- p$perm_md / 1000 * p$thickness * p$ntg
  p$q_m3h <- sc$q_m3h
  p$capped <- sc$capped
  p$well_capex <- .well_capex(p$depth + p$thickness / 2, economics)
  p$pump_kw <- .pump_kw(p$q_m3h, economics, pbar)
  p$ref_mwth <- pmax(economics$rho_c * p$q_m3h * (p$temp_c - t_ref_return), 0)
  p$ref_lcoh <- .lcoh_simple(p$ref_mwth, p$well_capex, p$pump_kw, ref_hours, economics)
  rownames(p) <- NULL
  src_names <- character(length(src))
  for (i in seq_along(src)) {
    src_names[i] <- src[[i]][["name"]]
  }
  names(src_names) <- names(src)
  structure(p, class = c("gx_potential", "data.frame"), crs = crs, spacing_m = spacing_m, dp_bar = dp_bar,
            calibration = cal, t_ref_return = t_ref_return, sources = src_names,
            design = design, economics = economics, pump_rule = if (is.numeric(pump_pressure)) { "fixed" } else { pump_pressure })
}

# doublet-only levelised cost (EUR/GJ) at given full-load hours: used for maps, not for decisions
.lcoh_simple <- function(mw, well_capex, pump_kw, hours, e) {
  capex <- well_capex + e$pump_capex + e$plant_per_mw * mw
  a <- .annuity(e$discount_rate, e$lifetime)
  opex <- e$fixed_om * capex + e$fixed_om_per_kw * 1000 * mw + pump_kw / 1000 * hours * e$elec_price +
    if (e$pump_years > 0) { e$pump_capex / e$pump_years } else { 0 }
  gj <- mw * hours * 3.6
  u <- (capex * a + opex) / gj
  u[!is.finite(u) | mw <= 0] <- NA_real_
  u
}
.annuity <- function(r, n) if (r == 0) { 1 / n } else { r / (1 - (1 + r)^(-n)) }

#' @export
print.gx_potential <- function(x, ...) {
  cal <- attr(x, "calibration")
  rule <- attr(x, "pump_rule")
  ptxt <- if (identical(rule, "thermogis") && !is.null(cal$alpha)) {
    sprintf("pump pressure 30%% hydrostatic (median %.0f bar), effective overpressure %.2f x pump pressure (median %.1f bar)",
            stats::median(x$pump_bar), cal$alpha, attr(x, "dp_bar"))
  } else {
    sprintf("effective overpressure %.1f bar", attr(x, "dp_bar"))
  }
  cat(sprintf("BasinmodlR subsurface potential: %d cells x %d aquifers (%d rows), grid %g m\n  %s%s\n",
              length(unique(x$cell_id)), length(unique(x$aquifer)), nrow(x), attr(x, "spacing_m"), ptxt,
              if (!is.null(cal) && is.finite(cal$spearman)) { sprintf(" (calibrated, rank corr. %.2f, n = %d)", cal$spearman, cal$n) } else { "" }))
  parts <- split(as.data.frame(x), x$aquifer)
  rows <- vector("list", length(parts))
  for (k in seq_along(parts)) {
    d <- parts[[k]]
    rows[k] <- list(data.frame(
      aquifer = d$aquifer[1], cells = nrow(d), depth_m = stats::median(d$depth), temp_c = stats::median(d$temp_c),
      flow_m3h = stats::median(d$q_m3h), ref_mwth_p50 = stats::median(d$ref_mwth),
      ref_mwth_p90 = stats::quantile(d$ref_mwth, 0.9), cells_over_5mw = sum(d$ref_mwth >= 5)))
  }
  names(rows) <- names(parts)
  s <- do.call(rbind, rows)
  s <- s[order(-s$ref_mwth_p90), ]
  print(s, row.names = FALSE, digits = 3)
  invisible(x)
}

#' Best aquifer per cell (for maps)
#' @param x a \code{gx_potential}.
#' @return data frame per cell: \code{cell_id, x, y, n_aquifers, best_aquifer, best_ref_mwth, best_temp_c, max_temp_c, min_ref_lcoh}.
#' @export
potential_summary <- function(x) {
  d <- as.data.frame(x)
  o <- d[order(d$cell_id, -d$ref_mwth), ]
  b <- o[!duplicated(o$cell_id), ]
  r <- data.frame(cell_id = b$cell_id, x = b$x, y = b$y, best_aquifer = b$aquifer, best_ref_mwth = b$ref_mwth,
                  best_temp_c = b$temp_c, stringsAsFactors = FALSE)
  f <- factor(d$cell_id, r$cell_id)
  r$n_aquifers <- as.vector(table(f))
  t_by <- split(d$temp_c, f)
  l_by <- split(d$ref_lcoh, f)
  max_t <- numeric(length(t_by))
  min_l <- numeric(length(l_by))
  for (k in seq_along(t_by)) {
    max_t[k] <- max(t_by[[k]])
    z <- l_by[[k]]
    min_l[k] <- if (all(is.na(z))) { NA_real_ } else { min(z, na.rm = TRUE) }
  }
  r$max_temp_c <- max_t
  r$min_ref_lcoh <- min_l
  r
}

#' Save / load a subsurface potential (GeoPackage, readable in QGIS)
#'
#' Layers: \code{potential} (one point per cell and aquifer), \code{cells} (best aquifer per cell) and
#' \code{meta} (overpressure, grid, CRS, economics).  With \code{tif} a GeoTIFF of the best reference power is
#' written next to it.
#' @param x a \code{gx_potential}.
#' @param file \code{.gpkg} path.
#' @param tif also write \code{<file>_best_ref_mwth.tif}.
#' @return the file name, invisibly.
#' @export
write_potential <- function(x, file, tif = TRUE) {
  .need("sf")
  crs <- attr(x, "crs")
  if (file.exists(file)) {
    unlink(file)
  }
  d <- as.data.frame(x)
  sf::st_write(sf::st_as_sf(d, coords = c("x", "y"), crs = crs, remove = FALSE), file, layer = "potential", quiet = TRUE)
  s <- potential_summary(x)
  sf::st_write(sf::st_as_sf(s, coords = c("x", "y"), crs = crs, remove = FALSE), file, layer = "cells", quiet = TRUE, append = TRUE)
  e <- attr(x, "economics")
  cal <- attr(x, "calibration")
  des <- attr(x, "design")
  meta <- data.frame(key = c("crs", "spacing_m", "dp_bar", "t_ref_return", "sources", "calibration_spearman",
                             "calibration_n", "calibration_alpha", "pump_rule", "skin_prod", "skin_inj",
                             "well_distance_m", "economics"),
                     value = c(sf::st_crs(crs)$wkt, attr(x, "spacing_m"), attr(x, "dp_bar"), attr(x, "t_ref_return"),
                               paste(attr(x, "sources"), collapse = ","), if (is.null(cal)) { NA } else { cal$spearman },
                               if (is.null(cal)) { NA } else { cal$n }, if (is.null(cal$alpha)) { NA } else { cal$alpha },
                               if (is.null(attr(x, "pump_rule"))) { NA } else { attr(x, "pump_rule") },
                               if (is.null(des$skin_prod)) { NA } else { des$skin_prod },
                               if (is.null(des$skin_inj)) { NA } else { des$skin_inj }, des$well_distance_m,
                               .kv_string(e)), stringsAsFactors = FALSE)
  sf::st_write(meta, file, layer = "meta", quiet = TRUE, append = TRUE)
  if (!is.null(cal$points) && nrow(cal$points)) {
    sf::st_write(cal$points, file, layer = "calibration", quiet = TRUE, append = TRUE)
  }
  if (tif && requireNamespace("terra", quietly = TRUE)) {
    r <- terra::rast(s[, c("x", "y", "best_ref_mwth")], type = "xyz", crs = crs)
    terra::writeRaster(r, sub("\\.gpkg$", "_best_ref_mwth.tif", file), overwrite = TRUE)
  }
  invisible(file)
}

.kv_string <- function(e) {
  vals <- character(length(e))
  for (k in seq_along(e)) {
    vals[k] <- paste(e[[k]], collapse = ";")
  }
  paste(sprintf("%s=%s", names(e), vals), collapse = "|")
}
.parse_kv <- function(s) {
  kv <- strsplit(strsplit(s, "|", fixed = TRUE)[[1]], "=", fixed = TRUE)
  res <- vector("list", length(kv))
  nm <- character(length(kv))
  for (k in seq_along(kv)) {
    z <- kv[[k]]
    res[k] <- list(as.numeric(strsplit(z[2], ";", fixed = TRUE)[[1]]))
    nm[k] <- z[1]
  }
  names(res) <- nm
  res
}

#' @rdname write_potential
#' @export
read_potential <- function(file) {
  .need("sf")
  d <- sf::st_drop_geometry(sf::st_read(file, layer = "potential", quiet = TRUE))
  m <- sf::st_read(file, layer = "meta", quiet = TRUE)
  mv <- stats::setNames(m$value, m$key)
  kv <- .parse_kv(mv[["economics"]])
  # a file from BasinmodlR < 0.7.1 keeps its own O&M rule
  if (is.null(kv$fixed_om_per_kw)) {
    kv$fixed_om_per_kw <- 0
  }
  e <- do.call(project_economics, kv)
  getm <- function(k) {
    if (k %in% names(mv)) {
      suppressWarnings(as.numeric(mv[[k]]))
    } else {
      NA_real_
    }
  }
  pts <- NULL
  if ("calibration" %in% sf::st_layers(file)$name) {
    pts <- sf::st_read(file, layer = "calibration", quiet = TRUE)
  }
  structure(d, class = c("gx_potential", "data.frame"), crs = sf::st_crs(mv[["crs"]]),
            spacing_m = as.numeric(mv[["spacing_m"]]), dp_bar = as.numeric(mv[["dp_bar"]]),
            calibration = list(spearman = getm("calibration_spearman"), n = getm("calibration_n"),
                               alpha = getm("calibration_alpha"), points = pts),
            t_ref_return = as.numeric(mv[["t_ref_return"]]), sources = strsplit(mv[["sources"]], ",")[[1]],
            design = list(well_distance_m = getm("well_distance_m"), skin_prod = getm("skin_prod"), skin_inj = getm("skin_inj")),
            pump_rule = if ("pump_rule" %in% names(mv)) { mv[["pump_rule"]] } else { NA_character_ }, economics = e)
}
