# layer_maps.R -- layers as maps: raster in, raster out
#
# The same fill-in logic as layers_to_prospects(), but the inputs are raster
# layers (GeoTIFF etc., as used in QGIS) or constants.  Minimum input is a
# depth raster and a thickness (raster or constant); everything else is
# taken from rasters where supplied and calculated otherwise.

.as_layer_raster <- function(x) {
  .need("terra")
  if (inherits(x, "SpatRaster")) {
    return(x[[1]])
  }
  # objects handed over by the QGIS Processing R provider (raster::brick) and friends
  if (inherits(x, c("RasterLayer", "RasterBrick", "RasterStack"))) {
    return(terra::rast(x)[[1]])
  }
  if (is.character(x) && length(x) == 1 && file.exists(x)) {
    return(terra::rast(x)[[1]])
  }
  NULL
}

#' Stack raster (or constant) layers into one table of cells
#'
#' @param depth raster (file path, \code{terra::SpatRaster} or a \pkg{raster} object, as handed over by QGIS): depth to the top of the layer (m).
#'   It defines the grid; cells with no depth are dropped.
#' @param thickness raster or number: thickness of the layer (m). May be left \code{NULL} when \code{base_depth} is given;
#'   where both are given and a cell has a thickness, the thickness wins.
#' @param base_depth raster or number: depth to the BASE of the layer (m). Thickness is then calculated as base minus top.
#' @param lithology raster of lithology codes or a single lithology name (e.g. \code{"sandstone"}).
#'   For code rasters give \code{lith_codes}; a factor raster uses its labels.
#' @param porosity,perm_md,temp_c,ntg,uplift_m,max_burial_m,salinity_ppm raster or number.
#'   Porosity in fractions (values above 1.5 are taken as percent); permeability in mD;
#'   temperature in degC at the layer mid-point; \code{max_burial_m} is the maximum burial depth of the
#'   layer mid-point.
#' @param lith_codes named character vector mapping raster codes to lithology names, e.g.
#'   \code{c("1" = "sandstone", "2" = "shale")}, or an unnamed vector indexed by code.
#' @param aggregate integer factor to coarsen the grid (mean of cells) before calculating.
#' @return a data frame of class \code{gx_layerstack}, one row per valid cell, with \code{cell},
#'   \code{x}, \code{y}, \code{top_depth}, \code{thickness} and the supplied layers; the grid and CRS
#'   are kept as attributes so results can be written back as rasters.
#' @export
layer_stack <- function(depth, thickness = NULL, lithology = NULL, porosity = NULL, perm_md = NULL,
                        temp_c = NULL, ntg = NULL, uplift_m = NULL, max_burial_m = NULL,
                        salinity_ppm = NULL, lith_codes = NULL, aggregate = 1, base_depth = NULL) {
  if (is.null(thickness) && is.null(base_depth)) {
    stop("Give `thickness` or `base_depth`.")
  }
  .need("terra")
  tmpl <- .as_layer_raster(depth)
  if (is.null(tmpl)) {
    stop("`depth` must be a raster (file or SpatRaster).")
  }
  if (aggregate > 1) {
    tmpl <- terra::aggregate(tmpl, aggregate, "mean", na.rm = TRUE)
  }
  names(tmpl) <- "top_depth"
  bring <- function(x, categorical = FALSE) {
    r <- .as_layer_raster(x)
    if (is.null(r)) {
      return(NULL)
    }
    meth <- if (categorical) { "near" } else { "bilinear" }
    if (!terra::same.crs(r, tmpl)) {
      r <- terra::project(r, tmpl, method = meth)
    } else if (!isTRUE(all.equal(as.vector(terra::ext(r)), as.vector(terra::ext(tmpl)))) ||
             any(terra::res(r) != terra::res(tmpl))) {
      r <- terra::resample(r, tmpl, method = meth)
    }
    r
  }
  vals <- function(x, name, categorical = FALSE) {
    if (is.null(x)) {
      return(NULL)
    }
    r <- bring(x, categorical)
    if (!is.null(r)) {
      if (categorical && isTRUE(terra::is.factor(r)[1])) {
        ct <- terra::cats(r)[[1]]
        v <- as.character(ct[[2]][match(terra::values(r, mat = FALSE), ct[[1]])])
        return(v)
      }
      return(terra::values(r, mat = FALSE))
    }
    if (length(x) != 1) {
      stop("`", name, "` must be a raster or a single value.")
    }
    rep(x, terra::ncell(tmpl))
  }
  out <- data.frame(cell = seq_len(terra::ncell(tmpl)))
  xy <- terra::xyFromCell(tmpl, out$cell)
  out$x <- xy[, 1]
  out$y <- xy[, 2]
  out$top_depth <- terra::values(tmpl, mat = FALSE)
  thk <- if (!is.null(thickness)) { vals(thickness, "thickness") } else { rep(NA_real_, nrow(out)) }
  if (!is.null(base_depth)) {
    thk_b <- vals(base_depth, "base_depth") - out$top_depth
    thk_b[is.finite(thk_b) & thk_b <= 0] <- NA            # base above top: no layer
    thk <- ifelse(is.finite(thk), thk, thk_b)
  }
  out$thickness <- thk
  if (!is.null(lithology)) {
    isr <- !is.null(.as_layer_raster(lithology))
    v <- vals(lithology, "lithology", categorical = TRUE)
    if (isr && !is.character(v)) {
      if (is.null(lith_codes)) {
        stop("A lithology raster needs `lith_codes`.")
      }
      v <- if (is.null(names(lith_codes))) { lith_codes[round(v)] } else { unname(lith_codes[as.character(round(v))]) }
    }
    out$lithology <- as.character(v)
  }
  add <- function(nm, x, fun = identity) {
    v <- vals(x, nm)
    if (!is.null(v)) {
      out[[nm]] <<- fun(v)
    }
  }
  pct <- function(v) if (any(v > 1.5, na.rm = TRUE)) {
    warning("Porosity values above 1.5 taken as percent.")
    v / 100
  } else { v }
  add("phi", porosity, pct)
  add("perm_md", perm_md)
  add("temp_c", temp_c)
  add("ntg", ntg)
  add("uplift_m", uplift_m)
  add("max_burial_m", max_burial_m)
  add("salinity_ppm", salinity_ppm)
  out <- out[is.finite(out$top_depth) & is.finite(out$thickness) & out$thickness > 0, , drop = FALSE]
  rownames(out) <- NULL
  structure(out, class = c("gx_layerstack", "data.frame"), template = tmpl,
            crs = terra::crs(tmpl))
}

#' Geothermal potential of layers over a map
#'
#' Takes the output of \code{\link{layer_stack}} (or any layer table) and returns power,
#' flow and the P90/P10 range for every cell.  Missing inputs are filled in as described in
#' \code{\link{layers_to_prospects}}.
#'
#' \code{engine = "calibrated"} (default) runs the full doublet engine on a sample of
#' \code{n_calib} cells spread over the range of closed-form power, fits the effective overpressure of
#' the closed-form screen to them (\code{\link{calibrate_fast_screen}}), and applies the calibrated screen to
#' every cell: map-wide coverage with the full model's level.  \code{"fast"} uses \code{dp_bar} as given (or
#' the admissible overpressure, which overstates power), \code{"full"} runs the full engine in every cell
#' (slow: a few tenths of a second per cell).
#'
#' @param layers a \code{gx_layerstack} or a layer table.
#' @param t_inj injection temperature (degC).
#' @param engine \code{"calibrated"}, \code{"fast"} or \code{"full"}.
#' @param design a \code{\link{well_design}}; spacing and skin are taken from it.
#' @param dp_bar effective overpressure for \code{engine = "fast"}.
#' @param n_calib number of full-engine runs for calibration.
#' @param min_ntg cells below this net-to-gross get zero power.
#' @param cores cores for the full engine.
#' @param ... passed to \code{\link{layers_to_prospects}} (gradient, surface temperature, salinity,
#'   \code{fit}, \code{table}, \code{default_lithology}).
#' @return a \code{gx_layer_potential} data frame, one row per cell.
#' @export
potential_map <- function(layers, t_inj = 40, engine = c("calibrated", "fast", "full"),
                          design = well_design(), dp_bar = NULL, n_calib = 25, min_ntg = 0.05,
                          cores = 1, ...) {
  engine <- match.arg(engine)
  p <- layers_to_prospects(layers, ...)
  if ("cell" %in% names(p)) {
    p$id <- sprintf("c%d", p$cell)
  }
  tmpl <- attr(layers, "template")
  spacing <- design$well_distance_m
  skin <- mean(c(design$skin_prod, design$skin_inj))
  rw <- 0.108
  fastargs <- list(t_inj = t_inj, spacing_m = spacing, rw_m = rw, skin = skin)
  fast <- function(pr, perm, dp) {
    pr$permeability_md <- perm
    do.call(fast_screen_prospects, c(list(pr, dp_bar = dp), fastargs))
  }
  usable <- p$ntg >= min_ntg
  note <- ""
  full_run <- function(pr) {
    cl <- client_report("Layer map", "Layer potential", "BasinmodlR", heat_price = 10,
                        injection_temp = t_inj, full_load_hours = 6000)
    s <- screen_prospects(pr, cl, design, example_assumptions(), mc_n = 0, cores = cores)
    s$results
  }
  cal <- NULL
  if (engine == "full") {
    r <- full_run(p[usable, ])
    i <- match(p$id, r$id)
    power <- ifelse(usable, r$power_mw[i], 0)
    flow <- ifelse(usable, r$flow_m3h[i], 0)
    lo <- hi <- rep(NA_real_, nrow(p))
    for (nm in c("lo", "hi")) {
      q <- p[usable, ]
      q$permeability_md <- if (nm == "lo") { q$perm_p90_md } else { q$perm_p10_md }
      rr <- full_run(q)
      v <- ifelse(usable, rr$power_mw[match(p$id, rr$id)], 0)
      if (nm == "lo") {
        lo <- v
      } else {
        hi <- v
      }
    }
  } else {
    dp <- dp_bar
    if (engine == "calibrated") {
      f0 <- fast(p, p$permeability_md, NULL)
      cand <- which(usable & f0$fast_mwth > 0.1)
      if (length(cand) < 8) {
        stop("Too few productive cells to calibrate; use engine = \"fast\" with dp_bar.")
      }
      ord <- cand[order(f0$fast_mwth[cand])]
      pick <- ord[unique(round(seq(1, length(ord), length.out = min(n_calib, length(ord)))))]
      rr <- full_run(p[pick, ])
      cal <- calibrate_fast_screen(list(results = rr), p[pick, ], min_mw = 0.1, t_inj = t_inj,
                                   spacing_m = spacing, rw_m = rw, skin = skin)
      dp <- cal$dp_bar
      note <- sprintf("closed-form screen calibrated on %d full-engine cells: effective overpressure %.1f bar, rank correlation %.2f, median ratio %.2f",
                      cal$n, cal$dp_bar, cal$spearman, cal$median_ratio)
    }
    mid <- fast(p, p$permeability_md, dp)
    lowr <- fast(p, p$perm_p90_md, dp)
    hir <- fast(p, p$perm_p10_md, dp)
    power <- ifelse(usable, mid$fast_mwth, 0)
    flow <- ifelse(usable, mid$fast_q_m3h, 0)
    lo <- ifelse(usable, lowr$fast_mwth, 0)
    hi <- ifelse(usable, hir$fast_mwth, 0)
  }
  out <- data.frame(cell = if ("cell" %in% names(p)) { p$cell } else { seq_len(nrow(p)) }, x = p$x, y = p$y,
                    top_depth = p$top_depth, thickness = p$thickness, lithology = p$lithology,
                    porosity = p$porosity, perm_md = p$permeability_md, ntg = p$ntg,
                    temp_c = p$surface_temp + p$gradient_c_km * (p$top_depth + p$thickness / 2) / 1000,
                    kh_dm = p$permeability_md * p$thickness * p$ntg / 1000,
                    power_mw = pmax(power, 0), power_low_mw = pmax(lo, 0), power_high_mw = pmax(hi, 0),
                    flow_m3h = pmax(flow, 0), stringsAsFactors = FALSE)
  out <- cbind(out, p[, c("lithology_basis", "ntg_basis", "porosity_basis", "perm_basis", "temp_basis")])
  structure(out, class = c("gx_layer_potential", "data.frame"), engine = engine, t_inj = t_inj,
            calibration = cal, note = note, template = tmpl, crs = attr(layers, "crs"))
}

#' @export
print.gx_layer_potential <- function(x, ...) {
  cat(sprintf("BasinmodlR layer potential: %d cells, engine = %s, injection %g degC\n",
              nrow(x), attr(x, "engine"), attr(x, "t_inj")))
  if (nzchar(attr(x, "note"))) {
    cat("  ", attr(x, "note"), "\n", sep = "")
  }
  tab <- function(v) paste(sprintf("%s %.0f%%", names(table(v)), 100 * prop.table(table(v))), collapse = ", ")
  cat("  lithology : ", tab(x$lithology_basis), "\n  porosity  : ", tab(x$porosity_basis),
      "\n  perm      : ", tab(x$perm_basis), "\n  temperature: ", tab(x$temp_basis), "\n", sep = "")
  cat(sprintf("  power P50: %.2f-%.2f MW (median %.2f); cells above 3 MW: %.0f%%\n",
              min(x$power_mw), max(x$power_mw), stats::median(x$power_mw), 100 * mean(x$power_mw > 3)))
  invisible(x)
}

#' Result field as a raster
#' @param x a \code{gx_layer_potential} from \code{\link{potential_map}}.
#' @param field column name, e.g. \code{"power_mw"}, \code{"power_low_mw"}, \code{"temp_c"}, \code{"porosity"}.
#' @return a \code{terra::SpatRaster}.
#' @export
potential_raster <- function(x, field = "power_mw") {
  .need("terra")
  tm <- attr(x, "template")
  if (is.null(tm)) {
    stop("This result did not come from a raster stack.")
  }
  r <- terra::rast(tm)
  terra::values(r) <- NA_real_
  r[x$cell] <- x[[field]]
  names(r) <- field
  r
}

#' Write potential maps as GeoTIFFs
#' @param x a \code{gx_layer_potential} from \code{\link{potential_map}}.
#' @param dir output folder.
#' @param fields result columns to write.
#' @param prefix file name prefix.
#' @return the written file paths.
#' @export
write_potential_rasters <- function(x, dir, fields = c("power_mw", "power_low_mw", "power_high_mw",
                                                         "temp_c", "porosity", "perm_md", "flow_m3h"),
                                    prefix = "BasinmodlR_") {
  .need("terra")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  out <- character(length(fields))
  if (is.null(names(fields))) {
    names(out) <- fields
  } else {
    names(out) <- names(fields)
  }
  for (i in seq_along(fields)) {
    fn <- file.path(dir, paste0(prefix, fields[[i]], ".tif"))
    terra::writeRaster(potential_raster(x, fields[[i]]), fn, overwrite = TRUE)
    out[i] <- fn
  }
  out
}
