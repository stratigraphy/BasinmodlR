# thermogis_rasters.R -- the ThermoGIS GeoTIFF download (any CRS) as layers
#
# ThermoGIS web-map downloads come as one folder per aquifer with value
# GeoTIFFs: <AQ>/<AQ>_depth/<AQ>_depth.0.tif, _thick/_thick.0.tif, _perm/_perm.0.tif,
# <AQ>_temp.tif, <AQ>_MWTH.tif (power), ... The 2018 release is in ED50 / UTM
# zone 31N (EPSG:23031), later releases in RD New (EPSG:28992).  terra reads both and
# projects with the datum shift stored in the file's CRS, so no separate reader is
# needed; these helpers find the files, put everything on one grid and feed
# layer_stack().

.tg_find <- function(folder, aquifer, what) {
  d <- file.path(folder, aquifer)
  pats <- switch(what,
    depth = c("%s_depth/%s_depth.0.tif", "%s_depth.0.tif", "%s_depth.tif"),
    thickness = c("%s_thick/%s_thick.0.tif", "%s_thick.0.tif", "%s_thick.tif"),
    perm_md = c("%s_perm/%s_perm.0.tif", "%s_perm.0.tif", "%s_perm.tif"),
    temp_c = c("%s_temp.tif"), power_mw = c("%s_MWTH.tif"),
    flow_m3h = c("%s_M_3_hr.tif"), flow_kg_s = c("%s_kg_s.tif"),
    eur_gj = c("%s_EUR.tif"))
  for (p in pats) {
    f <- file.path(d, gsub("%s", aquifer, p, fixed = TRUE))
    if (file.exists(f)) {
      return(f)
    }
  }
  # tolerate other layouts and prefixes (e.g. a folder NMFRV holding NMRFV_* files)
  if (!dir.exists(d)) {
    return(NA_character_)
  }
  tail_pat <- switch(what, depth = "_depth(\\.0)?\\.tif$", thickness = "_thick(\\.0)?\\.tif$", perm_md = "_perm(\\.0)?\\.tif$",
                     temp_c = "_temp\\.tif$", power_mw = "_MWTH\\.tif$", flow_m3h = "_M_3_hr\\.tif$", flow_kg_s = "_kg_s\\.tif$",
                     eur_gj = "_EUR\\.tif$")
  sub <- c(depth = "_depth$", thickness = "_thick$", perm_md = "_perm$")
  dirs <- d
  if (what %in% names(sub)) {
    dirs <- c(d, list.dirs(d, recursive = FALSE)[grepl(sub[[what]], list.dirs(d, recursive = FALSE))])
  }
  fl <- vector("list", length(dirs))
  for (k in seq_along(dirs)) {
    fl[k] <- list(list.files(dirs[[k]], pattern = tail_pat, full.names = TRUE))
  }
  f <- unlist(fl, use.names = FALSE)
  f <- f[!grepl("\\.(1|2|3)\\.tif$", f)]
  if (!length(f)) {
    return(NA_character_)
  }
  f[order(nchar(f))][1]
}

#' Read a ThermoGIS aquifer from the GeoTIFF download
#'
#' Finds depth, thickness, permeability, temperature (and ThermoGIS' own power, flow) for
#' one aquifer folder, reads them in whatever CRS they carry (the 2018 release uses
#' ED50 / UTM 31N, EPSG:23031), and resamples them onto one common grid in \code{crs}.
#' Values stay values: nothing is converted from colours.
#'
#' @param folder the \code{thermogis_webmaps...} folder.
#' @param aquifer sub-folder / file prefix, e.g. \code{"SLDND"} (Delft Sandstone).
#' @param crs target CRS, default RD New.
#' @param extent optional \code{c(xmin, xmax, ymin, ymax)} in \code{crs}; strongly recommended
#'   (the national grids are large).
#' @param res target cell size (m); default 250 (native).
#' @param common_footprint if \code{TRUE} (default) every layer is masked to the cells where depth,
#'   thickness, permeability and temperature are all present. The 2018 permeability map is offset by
#'   half a cell and ends earlier than the others; without the mask the missing permeability would be
#'   replaced by the lithology fallback and give spurious high power along the map edge.
#' @return a named list of single-layer \code{SpatRaster}s (\code{depth, thickness, perm_md, temp_c}
#'   and, when present, \code{power_mw, flow_m3h}) plus attribute \code{files}.
#' @details The \code{.0} layer is read; the ThermoGIS download labels it without saying
#'   whether it is the P50 or the mean.  Temperature is a single map: whether it is taken at
#'   the top or the middle of the aquifer is not stated in the files (see
#'   \code{\link{layer_maps_from_thermogis}}).
#' @export
thermogis_rasters <- function(folder, aquifer, crs = "EPSG:28992", extent = NULL, res = 250,
                              common_footprint = TRUE) {
  .need("terra")
  what <- c("depth", "thickness", "perm_md", "temp_c", "power_mw", "flow_m3h")
  files <- character(length(what))
  for (k in seq_along(what)) {
    files[k] <- .tg_find(folder, aquifer, what[k])
  }
  names(files) <- what
  if (any(is.na(files[1:4]))) {
    stop("Missing in ", file.path(folder, aquifer), ": ",
                                   paste(what[1:4][is.na(files[1:4])], collapse = ", "))
  }
  files <- files[!is.na(files)]
  rs <- vector("list", length(files))
  for (k in seq_along(files)) {
    rs[k] <- list(terra::rast(files[[k]]))
  }
  names(rs) <- names(files)
  if (is.null(extent)) {
    tmpl <- terra::project(rs[[1]], crs)
    if (!is.na(res)) {
      tmpl <- terra::rast(terra::ext(tmpl), resolution = res, crs = crs)
    }
  } else {
    tmpl <- terra::rast(xmin = extent[1], xmax = extent[2], ymin = extent[3], ymax = extent[4],
                        resolution = res, crs = crs)
  }
  out <- vector("list", length(rs))
  for (k in seq_along(rs)) {
    out[k] <- list(terra::project(rs[[k]], tmpl, method = "bilinear"))
  }
  names(out) <- names(rs)
  if (common_footprint) {
    present <- vector("list", 4)
    for (k in 1:4) {
      present[k] <- list(!is.na(out[[k]]))
    }
    ok <- present[[1]]
    for (k in 2:4) {
      ok <- ok & present[[k]]
    }
    for (k in seq_along(out)) {
      out[k] <- list(terra::mask(out[[k]], ok, maskvalues = FALSE))
    }
  }
  for (k in seq_along(out)) {
    names(out[[k]]) <- names(files)[k]
  }
  structure(out, files = files, source_crs = terra::crs(rs[[1]], describe = TRUE)$code)
}

#' Layer stack from a ThermoGIS download
#'
#' @param tg result of \code{\link{thermogis_rasters}}.
#' @param temp_at where the ThermoGIS temperature is taken: \code{"mid"} (default; converted to a
#'   gradient at mid-aquifer) or \code{"top"}.  A top temperature is moved to mid-aquifer with the
#'   gradient \code{gradient_c_km}.
#' @param gradient_c_km gradient used for the \code{"top"} correction.
#' @param aggregate integer aggregation factor (4 turns 250 m cells into 1 km).
#' @param perm_scale multiplier on ThermoGIS permeability.
#' @param temp_offset added to the ThermoGIS temperature (degC).
#' @param ntg net-to-gross; thickness in ThermoGIS is already net, so 1.
#' @return a \code{gx_layerstack} (depth, thickness, permeability, temperature given; porosity and the
#'   rest filled in by the cascade).
#' @export
layer_maps_from_thermogis <- function(tg, temp_at = c("mid", "top"), gradient_c_km = 31,
                                      aggregate = 1, perm_scale = 1, temp_offset = 0,
                                      ntg = 1) {
  temp_at <- match.arg(temp_at)
  temp <- tg$temp_c + temp_offset
  if (temp_at == "top") {
    temp <- temp + gradient_c_km * tg$thickness / 2000
  }
  layer_stack(tg$depth, tg$thickness, perm_md = tg$perm_md * perm_scale, temp_c = temp,
              ntg = ntg, aggregate = aggregate)
}

#' Prospects in a client's local coordinates from a layer stack on a map
#'
#' The bridge for a network client: layer-map cells (RD New metres) become prospects in the
#' local metres of the client's projection, with porosity, permeability and the P90/P10
#' spread from the layer cascade.
#' @param layers a \code{gx_layerstack} in RD New.
#' @param ref projection reference of the client (\code{attr(demo_denhaag_client(), "ref")}).
#' @param centre_lonlat,half_width_m keep cells within a square around this point (\code{NULL} keeps all).
#' @param ... passed to \code{\link{layers_to_prospects}}.
#' @return a \code{gx_prospects} with \code{rd_x}, \code{rd_y}.
#' @export
prospects_from_layer_maps <- function(layers, ref, centre_lonlat = c(4.2766821, 52.0482961),
                                      half_width_m = NULL, ...) {
  L <- as.data.frame(layers)
  rx <- L$x
  ry <- L$y
  if (!is.null(half_width_m)) {
    c_rd <- wgs84_to_rd(centre_lonlat[2], centre_lonlat[1])
    keep <- abs(rx - c_rd$x) <= half_width_m & abs(ry - c_rd$y) <= half_width_m
    L <- L[keep, , drop = FALSE]
    rx <- rx[keep]
    ry <- ry[keep]
  }
  ll <- rd_to_wgs84(rx, ry)
  loc <- project_lonlat(ll$lon, ll$lat, ref$lon0, ref$lat0)
  L$x <- loc$x
  L$y <- loc$y
  p <- layers_to_prospects(L, ...)
  p$rd_x <- rx[match(p$cell, L$cell)]
  p$rd_y <- ry[match(p$cell, L$cell)]
  p
}
