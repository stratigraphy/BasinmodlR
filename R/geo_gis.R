# gis.R -- exchange with QGIS and other GIS software
# Reads any OGR vector / GDAL raster QGIS can write (GeoPackage, shapefile,
# GeoJSON, GeoTIFF ...) and writes results QGIS opens directly.

.need <- function(p) if (!requireNamespace(p, quietly = TRUE))
  { stop("Package '", p, "' is needed for GIS input/output (install.packages(\"", p, "\")).", call. = FALSE) }

.st_read2 <- function(x, layer) {
  if (is.null(layer)) {
    sf::st_read(x, quiet = TRUE)
  } else {
    sf::st_read(x, layer = layer, quiet = TRUE)
  }
}

.is_geographic <- function(crs_wkt) {
  .need("sf")
  isTRUE(sf::st_is_longlat(sf::st_crs(crs_wkt)))
}

#' Read prospects from GIS data
#'
#' @param x one of: a path to a vector file (points or polygons; polygons use
#'   their centroid), an \code{sf} object, a path to a (multi-band) raster, a
#'   \code{terra::SpatRaster}, or a NAMED character vector of single-band raster
#'   files, e.g. \code{c(top_depth = "top.tif", thickness = "thk.tif")}
#'   (resampled to the first file's grid).
#' @param layer layer name for multi-layer vector files such as GeoPackages.
#' @param map,constants,min_depth,max_depth as in \code{\link{prospects_from_grid}}:
#'   \code{map} renames attribute fields / bands to the standard prospect columns,
#'   \code{constants} supplies a fixed value for any missing property.
#' @param crs optional target CRS (anything \code{sf::st_crs} accepts, e.g.
#'   \code{"EPSG:28992"}); data are reprojected before use. Use a projected CRS
#'   (metres) for well-spacing and distance work, or leave geographic and
#'   distances use great-circle formulae.
#' @return a \code{gx_prospects} table with a \code{crs} attribute (WKT).
#' @export
read_prospects_gis <- function(x, layer = NULL, map = character(), constants = list(),
                               crs = NULL, min_depth = 0, max_depth = Inf) {
  .need("sf")
  is_vec <- inherits(x, "sf") ||
    (is.character(x) && length(x) == 1 && grepl("\\.(gpkg|shp|geojson|json|fgb|gml|kml|csv)$", x, ignore.case = TRUE))
  if (is_vec) {
    v <- if (inherits(x, "sf")) { x } else { .st_read2(x, layer) }
    if (!is.null(crs)) {
      v <- sf::st_transform(v, sf::st_crs(crs))
    }
    if (is.na(sf::st_crs(v))) {
      stop("The vector layer has no CRS; assign one in QGIS first.")
    }
    gt <- unique(as.character(sf::st_geometry_type(v)))
    if (!all(gt %in% c("POINT", "MULTIPOINT"))) {
      v <- suppressWarnings(sf::st_point_on_surface(v))
    }
    xy <- sf::st_coordinates(sf::st_geometry(v))
    df <- sf::st_drop_geometry(v)
    df$x <- xy[, 1]
    df$y <- xy[, 2]
    wkt <- sf::st_crs(v)$wkt
  } else {
    .need("terra")
    r <- if (inherits(x, "SpatRaster")) {
      x
    } else if (length(x) > 1 || !is.null(names(x))) {
      if (is.null(names(x))) {
        stop("Multiple raster files must be a NAMED vector.")
      }
      rs <- vector("list", length(x))
      for (k in seq_along(x)) {
        rs[k] <- list(terra::rast(x[[k]]))
      }
      names(rs) <- names(x)
      rs1 <- rs[[1]]
      for (k in seq_along(rs)) {
        z <- rs[[k]]
        if (terra::compareGeom(z, rs1, stopOnError = FALSE)) {
          rs[k] <- list(z)
        } else {
          rs[k] <- list(terra::resample(z, rs1))
        }
      }
      r <- terra::rast(unname(rs))
      names(r) <- names(x)
      r
    } else { terra::rast(x) }
    if (!is.null(crs)) {
      r <- terra::project(r, crs)
    }
    if (terra::crs(r) == "") {
      stop("The raster has no CRS; assign one in QGIS first.")
    }
    df <- as.data.frame(r, xy = TRUE, na.rm = FALSE)
    wkt <- terra::crs(r)
  }
  p <- prospects_from_grid(df, map = map, constants = constants,
                           min_depth = min_depth, max_depth = max_depth)
  attr(p, "crs") <- wkt
  p
}

#' Client location from GIS data
#'
#' @param x path to a vector file holding the client as a point (first feature
#'   used), an \code{sf} point, or \code{c(x, y)} numeric in \code{crs}.
#' @param prospects the prospects (their CRS is used for reprojection).
#' @param crs CRS of \code{x} when numeric.
#' @param layer layer name for GeoPackages.
#' @return list(x, y, coords) ready for \code{\link{client_heat_demand}}.
#' @export
client_location_gis <- function(x, prospects, crs = NULL, layer = NULL) {
  .need("sf")
  tgt <- attr(prospects, "crs")
  if (is.null(tgt)) {
    stop("`prospects` carry no CRS; read them with read_prospects_gis().")
  }
  pt <- if (is.numeric(x)) {
    sf::st_sfc(sf::st_point(x[1:2]), crs = sf::st_crs(crs))
  } else {
    v <- if (inherits(x, "sf")) { x } else { .st_read2(x, layer) }
    sf::st_geometry(v)[1]
  }
  pt <- sf::st_transform(pt, sf::st_crs(tgt))
  xy <- sf::st_coordinates(pt)[1, 1:2]
  list(x = unname(xy[1]), y = unname(xy[2]),
       coords = if (.is_geographic(tgt)) { "lonlat" } else { "projected" })
}

#' Write screening results for QGIS
#'
#' Writes a GeoPackage with a point layer of all result columns (rank, score,
#' power, NPV, ...) in the prospects' CRS, plus a \code{client} layer for a heat
#' client. Open it in QGIS and style by \code{score}, \code{rank} or
#' \code{meets_criteria}.
#'
#' @param screen a ranked \code{gx_screen}.
#' @param file output \code{.gpkg} path.
#' @param layer layer name for the results.
#' @return the file path, invisibly.
#' @export
write_results_gis <- function(screen, file, layer = "BasinmodlR_results") {
  .need("sf")
  if (!"rank" %in% names(screen$results)) {
    screen <- rank_prospects(screen)
  }
  crs <- attr(screen$prospects, "crs")
  if (is.null(crs)) {
    stop("Prospects carry no CRS; read them with read_prospects_gis().")
  }
  v <- sf::st_as_sf(screen$results, coords = c("x", "y"), crs = sf::st_crs(crs), remove = FALSE)
  if (file.exists(file)) {
    unlink(file)
  }
  sf::st_write(v, file, layer = layer, quiet = TRUE)
  cl <- screen$client
  if (cl$type == "heat") {
    cv <- sf::st_as_sf(data.frame(name = cl$name, peak_mw = cl$peak_mw,
                                  annual_gwh = cl$annual_gwh, x = cl$x, y = cl$y),
                       coords = c("x", "y"), crs = sf::st_crs(crs))
    sf::st_write(cv, file, layer = "client", quiet = TRUE, append = TRUE)
  }
  invisible(file)
}

#' Write one result field as a GeoTIFF
#'
#' For regular grids of prospects: rasterises a result column (e.g.
#' \code{"score"}, \code{"power_mw"}, \code{"utc_per_gj"}) so it can be used as a
#' raster layer in QGIS.
#' @param screen a \code{gx_screen}.
#' @param field result column name.
#' @param file output \code{.tif}.
#' @return the file path, invisibly.
#' @export
results_to_raster <- function(screen, field, file) {
  .need("terra")
  r <- screen$results
  r <- r[!is.na(r[[field]]), ]
  if (nrow(r) < 2) {
    stop("Not enough evaluated prospects to rasterise.")
  }
  ux <- sort(unique(round(r$x, 6)))
  uy <- sort(unique(round(r$y, 6)))
  rx <- if (length(ux) > 1) { min(diff(ux)) } else { NA }
  ry <- if (length(uy) > 1) { min(diff(uy)) } else { NA }
  res <- min(c(rx, ry), na.rm = TRUE)
  crs <- attr(screen$prospects, "crs")
  if (is.null(crs)) {
    crs <- ""
  }
  tmpl <- terra::rast(xmin = min(ux) - res / 2, xmax = max(ux) + res / 2,
                      ymin = min(uy) - res / 2, ymax = max(uy) + res / 2,
                      resolution = res, crs = crs)
  v <- terra::vect(as.matrix(r[, c("x", "y")]), type = "points", crs = crs)
  v$val <- r[[field]]
  out <- terra::rasterize(v, tmpl, field = "val")
  names(out) <- field
  terra::writeRaster(out, file, overwrite = TRUE)
  invisible(file)
}

#' Run a complete screening from a JSON configuration
#'
#' The entry point for QGIS (Processing scripts) and the command line: reads
#' GIS data, builds client, design and economics from the configuration,
#' screens, ranks, and writes a GeoPackage (and optionally a report / rasters).
#' See \code{inst/scripts/example_config.json}.  With a \code{layers} block instead of
#' \code{input}/\code{client} the run is a layer-potential map (raster in, raster out), see
#' \code{inst/scripts/example_config_layers.json} and \code{\link{potential_map}}.
#'
#' @param config path to a JSON file, or an equivalent R list.
#' @return the ranked \code{gx_screen}, invisibly.
#' @export
run_config <- function(config) {
  if (is.character(config)) {
    .need("jsonlite")
    base <- dirname(normalizePath(config))
    config <- jsonlite::fromJSON(config, simplifyVector = TRUE)
  } else {
    base <- getwd()
  }
  path <- function(p) if (is.null(p)) { NULL } else if (grepl("^([A-Za-z]:|/|~)", p)) { p } else { file.path(base, p) }
  if (!is.null(config$layers)) {
    return(.run_layers_config(config, path))
  }
  inp <- config$input
  if (!is.null(inp$rasters)) {
    src <- character(length(inp$rasters))
    for (k in seq_along(inp$rasters)) {
      src[k] <- path(inp$rasters[[k]])
    }
  } else {
    src <- path(inp$file)
  }
  names(src) <- names(inp$rasters)
  if (is.null(inp$rasters)) {
    src <- unname(src)
  }
  pr <- read_prospects_gis(src, layer = inp$layer,
                           map = unlist(inp$map), constants = as.list(inp$constants),
                           crs = inp$crs, min_depth = if (is.null(inp$min_depth)) { 0 } else { inp$min_depth },
                           max_depth = if (is.null(inp$max_depth)) { Inf } else { inp$max_depth })
  cc <- config$client
  type <- cc$type
  cc$type <- NULL
  if (type == "heat") {
    loc <- if (!is.null(cc$location_file)) {
      client_location_gis(path(cc$location_file), pr, layer = cc$location_layer)
           } else { client_location_gis(c(cc$x, cc$y), pr, crs = cc$crs) }
    cc[c("location_file", "location_layer", "x", "y", "crs")] <- NULL
    client <- do.call(client_heat_demand, c(cc, loc))
  } else if (type == "investor") {
    client <- do.call(client_investor, cc)
  } else {
    client <- do.call(client_report, cc)
  }
  design <- do.call(well_design, as.list(config$design))
  asm <- if (is.null(config$assumptions)) {
    example_assumptions()
         } else { do.call(econ_assumptions, as.list(config$assumptions)) }
  s <- screen_prospects(pr, client, design, asm,
                        mc_n = if (is.null(config$mc_n)) { 0 } else { config$mc_n },
                        mc_top = if (is.null(config$mc_top)) { 10 } else { config$mc_top },
                        cores = if (is.null(config$cores)) { 1 } else { config$cores })
  s <- rank_prospects(s)
  out <- config$output
  if (!is.null(out$gpkg)) {
    write_results_gis(s, path(out$gpkg))
  }
  for (f in names(out$rasters)) {
    results_to_raster(s, f, path(out$rasters[[f]]))
  }
  if (!is.null(out$report)) {
    render_client_report(s, path(out$report))
  }
  invisible(s)
}

# layer-map mode of run_config(): {"layers": {"depth": "d.tif", "thickness": "t.tif"|80, ...}, ...}
.run_layers_config <- function(config, path) {
  ly <- config$layers
  arg <- function(nm) {
    v <- ly[[nm]]
    if (is.null(v)) {
      return(NULL)
    }
    if (is.character(v) && grepl("[.](tif|tiff|asc|nc|img|vrt)$", v, ignore.case = TRUE)) {
      path(v)
    } else {
      v
    }
  }
  nm <- c("lithology", "porosity", "perm_md", "temp_c", "ntg", "uplift_m", "max_burial_m", "salinity_ppm")
  args <- vector("list", length(nm))
  for (k in seq_along(nm)) {
    args[k] <- list(arg(nm[k]))
  }
  names(args) <- nm
  is_null <- logical(length(args))
  for (k in seq_along(args)) {
    is_null[k] <- is.null(args[[k]])
  }
  args <- args[!is_null]
  st <- do.call(layer_stack, c(list(depth = arg("depth"), thickness = arg("thickness"), base_depth = arg("base_depth")), args,
                               list(lith_codes = unlist(ly$lith_codes),
                                    aggregate = if (is.null(ly$aggregate)) { 1 } else { ly$aggregate })))
  o <- config$options
  x <- do.call(potential_map, c(list(st, t_inj = if (is.null(o$t_inj)) { 40 } else { o$t_inj },
                                     engine = if (is.null(o$engine)) { "calibrated" } else { o$engine },
                                     design = do.call(well_design, as.list(config$design)),
                                     cores = if (is.null(config$cores)) { 1 } else { config$cores }),
                                o[setdiff(names(o), c("t_inj", "engine"))]))
  out <- config$output
  if (!is.null(out$folder)) {
    write_potential_rasters(x, path(out$folder),
                              fields = if (is.null(out$fields)) {
                                c("power_mw", "power_low_mw", "power_high_mw",
                                                                 "temp_c", "porosity", "perm_md", "flow_m3h")
                              } else { out$fields })
  }
  if (!is.null(out$csv)) {
    utils::write.csv(x, path(out$csv), row.names = FALSE)
  }
  invisible(x)
}
