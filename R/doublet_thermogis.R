# 12-thermogis.R -- ThermoGIS grids, RD New coordinates and QGIS exchange
#
# The bridge from the Dutch national geothermal dataset into this model,
# and from this model back out to QGIS.
#
# * read ThermoGIS v3.0 grids (NetCDF-3 classic, RD New, 1 km) in BASE R --
# no ncdf4, no terra, no GDAL, so it installs anywhere, including Windows
# * point-query the live ThermoGIS ArcGIS REST services (the "webmaps")
# * convert between RD New (EPSG:28992) and WGS84
# * turn ThermoGIS cell values into an aquifer_spec() + geotherm()
# * write results as ESRI ASCII grids with a .prj, and as WKT CSV, both of
# which QGIS opens directly
#
# A NOTE ON "WEBMAP" EXPORTS. The ThermoGIS ArcGIS services render each
# raster layer as a coloured map. If layers are saved from QGIS by exporting
# that rendered view, the file holds colours, not values -- a depth of
# 1723 m becomes "class 7, a shade of blue". Such files cannot drive a
# physical model. Use the NetCDF grids from thermogis.nl/en/download-data
# (values), or the REST point query below (it returns the underlying pixel
# value). `read_raster_any()` checks for this and refuses RGB rasters.
#
# ThermoGIS data: TNO-GDN (2025) ThermoGIS v3.0, CC-BY 4.0.

# RD New <-> WGS84

#' Convert RD New (EPSG:28992) to WGS84 latitude/longitude
#'
#' Uses the polynomial approximation of Schreutelaar (1989), the standard
#' closed-form transformation for the Dutch national grid. Accuracy is better
#' than about 1 m over the Netherlands, which is three orders of magnitude
#' finer than the 1 km ThermoGIS grid. For survey-grade work use RDNAPTRANS
#' via PROJ instead.
#'
#' @param x,y RD New easting and northing (m).
#' @return a list with \code{lat} and \code{lon} (decimal degrees, WGS84).
#' @examples
#' rd_to_wgs84(155000, 463000)   # the Amersfoort origin
#' @export
rd_to_wgs84 <- function(x, y) {
  dX <- (x - 155000) * 1e-5
  dY <- (y - 463000) * 1e-5
  som_n <- 3235.65389 * dY - 32.58297 * dX^2 - 0.2475 * dY^2 -
    0.84978 * dX^2 * dY - 0.0655 * dY^3 - 0.01709 * dX^2 * dY^2 -
    0.00738 * dX + 0.0053 * dX^4 - 0.00039 * dX^2 * dY^3 +
    0.00033 * dX^4 * dY - 0.00012 * dX * dY
  som_e <- 5260.52916 * dX + 105.94684 * dX * dY + 2.45656 * dX * dY^2 -
    0.81885 * dX^3 + 0.05594 * dX * dY^3 - 0.05607 * dX^3 * dY +
    0.01199 * dY - 0.00256 * dX^3 * dY^2 + 0.00128 * dX * dY^4 +
    0.00022 * dY^2 - 0.00022 * dX^2 + 0.00026 * dX^5
  list(lat = 52.15517440 + som_n / 3600,
       lon = 5.38720621 + som_e / 3600)
}

#' @rdname rd_to_wgs84
#' @param lat,lon WGS84 latitude and longitude (decimal degrees).
#' @return \code{wgs84_to_rd} returns a list with \code{x} and \code{y} (m).
#' @export
wgs84_to_rd <- function(lat, lon) {
  dP <- 0.36 * (lat - 52.15517440)
  dL <- 0.36 * (lon - 5.38720621)
  som_x <- 190094.945 * dL - 11832.228 * dP * dL - 114.221 * dP^2 * dL -
    32.391 * dL^3 - 0.705 * dP - 2.340 * dP^3 * dL - 0.608 * dP * dL^3 -
    0.008 * dL^2 + 0.148 * dP^2 * dL^3
  som_y <- 309056.544 * dP + 3638.893 * dL^2 + 73.077 * dP^2 -
    157.984 * dP * dL^2 + 59.788 * dP^3 + 0.433 * dL -
    6.439 * dP^2 * dL^2 - 0.032 * dP * dL + 0.092 * dL^4 -
    0.054 * dP * dL^4
  list(x = 155000 + som_x, y = 463000 + som_y)
}

#' WKT for RD New, used when writing .prj files for QGIS
#' @export
RD_NEW_WKT <- paste0(
  'PROJCS["Amersfoort / RD New",GEOGCS["Amersfoort",DATUM["Amersfoort",',
  'SPHEROID["Bessel 1841",6377397.155,299.1528128]],PRIMEM["Greenwich",0],',
  'UNIT["degree",0.0174532925199433]],PROJECTION["Oblique_Stereographic"],',
  'PARAMETER["latitude_of_origin",52.1561605555556],',
  'PARAMETER["central_meridian",5.38763888888889],',
  'PARAMETER["scale_factor",0.9999079],PARAMETER["false_easting",155000],',
  'PARAMETER["false_northing",463000],UNIT["metre",1],',
  'AUTHORITY["EPSG","28992"]]')

# NetCDF-3 classic reader, base R

#' Read a NetCDF-3 classic file without any package
#'
#' Implements the NetCDF classic (CDF-1) and 64-bit-offset (CDF-2) formats,
#' which are simple, fully documented and big-endian. This is what ThermoGIS
#' v3.0 publishes. NetCDF-4/HDF5 files (magic bytes \code{\\x89HDF}) are NOT
#' supported; for those install \code{ncdf4} or \code{terra}.
#'
#' Record (unlimited-dimension) variables are not supported; ThermoGIS does
#' not use them.
#'
#' @param path file path.
#' @return a list with \code{dims} (named integer), \code{attributes} (global)
#'   and \code{vars}, each with \code{dims}, \code{type}, \code{attributes} and
#'   \code{data} (an R array with dimensions in file order, i.e. the slowest
#'   varying first, as in the C convention).
#' @export
read_netcdf3 <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  magic <- readBin(con, "raw", 4)
  if (identical(magic[1:4], as.raw(c(0x89, 0x48, 0x44, 0x46)))) {
    stop(path, " is NetCDF-4/HDF5; use ncdf4 or terra to read it.")
  }
  if (!identical(magic[1:3], charToRaw("CDF"))) {
    stop(path, " is not a NetCDF file.")
  }
  version <- as.integer(magic[4])
  if (!version %in% c(1L, 2L)) {
    stop("Unsupported NetCDF version ", version)
  }

  i4 <- function() readBin(con, "integer", 1, size = 4, endian = "big")
  pad4 <- function(n) (4 - n %% 4) %% 4
  rname <- function() {
    n <- i4()
    s <- rawToChar(readBin(con, "raw", n))
    if (pad4(n)) {
      readBin(con, "raw", pad4(n))
    }
    s
  }
  type_size <- c(1, 1, 2, 4, 4, 8)
  rvals <- function(type, n) {
    out <- switch(type,
      readBin(con, "integer", n, size = 1, signed = TRUE),          # BYTE
      rawToChar(readBin(con, "raw", n)),                             # CHAR
      readBin(con, "integer", n, size = 2, endian = "big"),          # SHORT
      readBin(con, "integer", n, size = 4, endian = "big"),          # INT
      readBin(con, "double",  n, size = 4, endian = "big"),          # FLOAT
      readBin(con, "double",  n, size = 8, endian = "big"))          # DOUBLE
    nb <- n * type_size[type]
    if (pad4(nb)) {
      readBin(con, "raw", pad4(nb))
    }
    out
  }
  ratts <- function() {
    tag <- i4()
    n <- i4()
    out <- list()
    if (tag == 0L || n == 0L) {
      return(out)
    }
    for (k in seq_len(n)) {
      nm <- rname()
      ty <- i4()
      nv <- i4()
      out[[nm]] <- rvals(ty, nv)
    }
    out
  }

  numrecs <- i4()
  # dimensions
  tag <- i4()
  nd <- i4()
  dims <- integer(0)
  if (tag != 0L && nd > 0) {
    for (k in seq_len(nd)) {
      nm <- rname()
      dims[nm] <- i4()
    }
  }
  gatts <- ratts()
  # variables
  tag <- i4()
  nv <- i4()
  vars <- list()
  if (tag != 0L && nv > 0) {
    for (k in seq_len(nv)) {
      nm <- rname()
      ndi <- i4()
      dimids <- integer(ndi)
      for (kd in seq_len(ndi)) {
        dimids[kd] <- i4()
      }
      atts <- ratts()
      ty <- i4()
      vsize <- i4()
      if (version == 1L) {
        begin <- i4()
      } else {                       # CDF-2: big-endian unsigned 64-bit offset
        hi <- i4()
        lo <- i4()
        begin <- hi * 2^32 + (if (lo < 0) { lo + 2^32 } else { lo })
      }
      vars[[nm]] <- list(dimids = dimids + 1L, type = ty, attributes = atts,
                         begin = begin)
    }
  }
  # data
  for (nm in names(vars)) {
    v <- vars[[nm]]
    shp <- unname(dims[v$dimids])
    if (any(shp == 0)) {
      stop("Record variables are not supported (", nm, ").")
    }
    n <- if (length(shp)) { prod(shp) } else { 1 }
    seek(con, v$begin)
    d <- if (v$type == 2L) {
      rawToChar(readBin(con, "raw", n))
    } else {
      switch(v$type,
      readBin(con, "integer", n, size = 1, signed = TRUE),
      NULL,
      readBin(con, "integer", n, size = 2, endian = "big"),
      readBin(con, "integer", n, size = 4, endian = "big"),
      readBin(con, "double",  n, size = 4, endian = "big"),
      readBin(con, "double",  n, size = 8, endian = "big"))
    }
    # file order is C (last dim fastest); R arrays are column-major
    if (length(shp) > 1 && v$type != 2L) {
      d <- aperm(array(d, dim = rev(shp)), rev(seq_along(shp)))
    }
    vars[[nm]]$dims <- names(dims)[v$dimids]
    vars[[nm]]$data <- d
  }
  list(dims = dims, attributes = gatts, vars = vars, version = version)
}

# Grids

#' Read one ThermoGIS grid
#'
#' @param path a ThermoGIS \code{.nc} file, e.g.
#'   \code{SLDN_STACKED_temperature.nc}; or an ESRI ASCII grid (\code{.asc});
#'   or a GeoTIFF if the \code{terra} package is installed.
#' @return an object of class \code{gd_grid}: \code{x} (cell-centre eastings,
#'   increasing), \code{y} (northings, increasing), \code{z} (matrix indexed
#'   \code{[x, y]}, as \code{graphics::image} expects; \code{NA} where there is
#'   no data), plus \code{name}, \code{crs} and \code{cell}.
#' @export
read_raster_any <- function(path) {
  ext <- tolower(tools::file_ext(path))
  g <- switch(ext,
    nc  = .grid_from_nc(path),
    asc = read_ascii_grid(path),
    tif = , tiff = .grid_from_terra(path),
    stop("Unsupported raster format: .", ext))
  g$name <- sub("\\.[^.]+$", "", basename(path))
  g
}

.grid_from_nc <- function(path) {
  nc <- read_netcdf3(path)
  dv <- setdiff(names(nc$vars), c("x", "y", "oblique_stereographic", "crs",
                                  "spatial_ref", "lat", "lon"))
  is_2d <- logical(length(dv))
  names(is_2d) <- dv
  for (kv in seq_along(dv)) {
    is_2d[kv] <- length(nc$vars[[dv[kv]]]$dims) == 2
  }
  dv <- dv[is_2d][1]
  if (is.na(dv)) {
    stop("No 2-D data variable in ", path)
  }
  v <- nc$vars[[dv]]
  z <- v$data                                       # [y, x] in file order
  fill <- v$attributes[["_FillValue"]]
  if (!is.null(fill)) {
    z[z == fill] <- NA
  }
  sf <- v$attributes[["scale_factor"]]
  of <- v$attributes[["add_offset"]]
  if (!is.null(sf)) {
    z <- z * sf
  }
  if (!is.null(of)) {
    z <- z + of
  }
  x <- as.numeric(nc$vars$x$data)
  y <- as.numeric(nc$vars$y$data)
  z <- t(z)                                         # -> [x, y]
  if (is.unsorted(x)) {
    o <- order(x)
    x <- x[o]
    z <- z[o, , drop = FALSE]
  }
  if (is.unsorted(y)) {
    o <- order(y)
    y <- y[o]
    z <- z[, o, drop = FALSE]
  }
  structure(list(x = x, y = y, z = z, crs = "EPSG:28992",
                 cell = if (length(x) > 1) { diff(x[1:2]) } else { NA_real_ }),
            class = "gd_grid")
}

.grid_from_terra <- function(path) {
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("Reading GeoTIFF needs the 'terra' package (install.packages('terra')),",
       " or convert to .asc in QGIS: Raster > Conversion > Translate.")
  }
  r <- terra::rast(path)
  if (terra::nlyr(r) >= 3) {
    stop(path, " has ", terra::nlyr(r), " bands -- it looks like a rendered ",
       "RGB map (a 'webmap' screenshot), which holds colours, not values. ",
       "Use the ThermoGIS NetCDF grids or thermogis_identify() instead.")
  }
  e <- terra::ext(r)
  res <- terra::res(r)
  x <- seq(e[1] + res[1] / 2, by = res[1], length.out = terra::ncol(r))
  y <- seq(e[3] + res[2] / 2, by = res[2], length.out = terra::nrow(r))
  m <- terra::as.matrix(r, wide = TRUE)             # rows top-down
  z <- t(m[nrow(m):1, , drop = FALSE])
  structure(list(x = x, y = y, z = z, crs = terra::crs(r, describe = TRUE)$code,
                 cell = res[1]), class = "gd_grid")
}

#' Read and write ESRI ASCII grids (QGIS reads and writes these natively)
#'
#' @param path file path (\code{.asc}).
#' @return \code{read_ascii_grid} returns a \code{gd_grid}.
#' @export
read_ascii_grid <- function(path) {
  hdr <- readLines(path, n = 6)
  kv <- do.call(rbind, strsplit(trimws(hdr), "\\s+"))
  h <- stats::setNames(as.numeric(kv[, 2]), tolower(kv[, 1]))
  nc <- h[["ncols"]]
  nr <- h[["nrows"]]
  cs <- h[["cellsize"]]
  x0 <- if (!is.na(h["xllcenter"])) { h[["xllcenter"]] } else { h[["xllcorner"]] + cs / 2 }
  y0 <- if (!is.na(h["yllcenter"])) { h[["yllcenter"]] } else { h[["yllcorner"]] + cs / 2 }
  v <- scan(path, skip = 6, quiet = TRUE)
  m <- matrix(v, nrow = nr, ncol = nc, byrow = TRUE)     # top row first
  nd <- h["nodata_value"]
  if (!is.na(nd)) {
    m[m == nd] <- NA
  }
  structure(list(x = x0 + (seq_len(nc) - 1) * cs,
                 y = y0 + (seq_len(nr) - 1) * cs,
                 z = t(m[nr:1, , drop = FALSE]),
                 crs = if (file.exists(sub("\\.asc$", ".prj", path)))
                         { "see .prj" } else { NA_character_ },
                 cell = cs), class = "gd_grid")
}

#' @rdname read_ascii_grid
#' @param grid a \code{gd_grid}.
#' @param prj WKT written alongside as a \code{.prj}; defaults to RD New.
#' @param nodata value written for \code{NA}.
#' @export
write_ascii_grid <- function(grid, path, prj = RD_NEW_WKT, nodata = -9999) {
  stopifnot(inherits(grid, "gd_grid"))
  nc <- length(grid$x)
  nr <- length(grid$y)
  cs <- grid$cell
  m <- t(grid$z)[nr:1, , drop = FALSE]
  m[is.na(m)] <- nodata
  con <- file(path, "w")
  on.exit(close(con))
  writeLines(c(sprintf("ncols %d", nc), sprintf("nrows %d", nr),
               sprintf("xllcenter %.3f", grid$x[1]),
               sprintf("yllcenter %.3f", grid$y[1]),
               sprintf("cellsize %.3f", cs),
               sprintf("NODATA_value %g", nodata)), con)
  utils::write.table(format(m, digits = 7, trim = TRUE), con,
                     row.names = FALSE, col.names = FALSE, quote = FALSE)
  if (!is.null(prj)) {
    writeLines(prj, sub("\\.asc$", ".prj", path))
  }
  invisible(path)
}

#' @export
print.gd_grid <- function(x, ...) {
  v <- x$z[is.finite(x$z)]
  cat(sprintf("<gd_grid> %s: %d x %d cells of %g m, %s\n", x$name %||% "",
              length(x$x), length(x$y), x$cell, x$crs))
  if (length(v)) {
    cat(sprintf("  %d valid cells, range %.4g to %.4g\n", length(v),
              min(v), max(v)))
  }
  invisible(x)
}

`%||%` <- function(a, b) if (is.null(a)) { b } else { a }

#' Sample a grid at points
#'
#' @param grid a \code{gd_grid}.
#' @param x,y coordinates in the grid's CRS.
#' @param method \code{"nearest"} (default, the honest choice for a 1 km
#'   model grid) or \code{"bilinear"}.
#' @return numeric vector, \code{NA} outside the grid or in no-data cells.
#' @export
grid_value <- function(grid, x, y, method = c("nearest", "bilinear")) {
  method <- match.arg(method)
  gx <- grid$x
  gy <- grid$y
  cs <- grid$cell
  if (method == "nearest") {
    i <- round((x - gx[1]) / cs) + 1
    j <- round((y - gy[1]) / cs) + 1
    ok <- i >= 1 & i <= length(gx) & j >= 1 & j <= length(gy)
    out <- rep(NA_real_, length(x))
    out[ok] <- grid$z[cbind(i[ok], j[ok])]
    return(out)
  }
  fi <- (x - gx[1]) / cs + 1
  fj <- (y - gy[1]) / cs + 1
  i0 <- floor(fi)
  j0 <- floor(fj)
  tx <- fi - i0
  ty <- fj - j0
  ok <- i0 >= 1 & i0 < length(gx) & j0 >= 1 & j0 < length(gy)
  out <- rep(NA_real_, length(x))
  z <- grid$z
  out[ok] <- (1 - tx[ok]) * (1 - ty[ok]) * z[cbind(i0[ok], j0[ok])] +
    tx[ok] * (1 - ty[ok]) * z[cbind(i0[ok] + 1, j0[ok])] +
    (1 - tx[ok]) * ty[ok] * z[cbind(i0[ok], j0[ok] + 1)] +
    tx[ok] * ty[ok] * z[cbind(i0[ok] + 1, j0[ok] + 1)]
  out
}

# ThermoGIS folders

#' Locate and read the ThermoGIS grids for one aquifer
#'
#' Works on the unzipped ThermoGIS v3.0 download
#' (\code{for_external_use.zip}) and on any folder of layers named the
#' ThermoGIS way, \code{<AQUIFER>_<property>[_<case>].<ext>} -- for example a
#' folder such as \code{thermogis_webmaps_TNO_RD_new}, provided it holds
#' values (\code{.nc}, \code{.asc}, single-band \code{.tif}) rather than
#' rendered images.
#'
#' @param folder root folder to search (recursively).
#' @param aquifer ThermoGIS aquifer code, e.g. \code{"SLDN_STACKED"},
#'   \code{"ROSL_ROSLU"}, \code{"KNNSB"}. See \code{\link{thermogis_aquifers}}.
#' @param case \code{"BaseCase"}, \code{"HP"} (heat pump), \code{"STIM"}
#'   (stimulation) or \code{"STIM_HP"}.
#' @param properties optional subset of properties to read.
#' @return a named list of \code{gd_grid}, one per property, with class
#'   \code{gd_thermogis}.
#' @export
read_thermogis_aquifer <- function(folder, aquifer, case = "BaseCase",
                                   properties = NULL) {
  files <- list.files(folder, pattern = "\\.(nc|asc|tif|tiff)$",
                      recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  stem <- sub("\\.[^.]+$", "", basename(files))
  suffix <- if (case == "BaseCase") { "" } else { paste0("_", case) }
  props_all <- c("depth", "thickness_p10", "thickness_p50", "thickness_p90",
                 "permeability_p10", "permeability_p50", "permeability_p90",
                 "porosity", "net_to_gross", "temperature",
                 "transmissivity_p10", "transmissivity_p50",
                 "transmissivity_p90", "flow_rate_p10", "flow_rate_p50",
                 "flow_rate_p90", "power_p10", "power_p50", "power_p90",
                 "heat_in_place", "potential_recoverable_heat",
                 "economic_potential")
  want <- if (is.null(properties)) { props_all } else { properties }
  out <- list()
  for (p in want) {
    target <- paste0(aquifer, "_", p, suffix)
    hit <- files[tolower(stem) == tolower(target)]
    if (case == "BaseCase") {
      hit <- hit[!grepl("Heat Pump|Stimulation", hit)]
    }
    if (length(hit)) {
      out[[p]] <- read_raster_any(hit[1])
      out[[p]]$property <- p
    }
  }
  if (!length(out)) {
    stop("No ThermoGIS layers for aquifer '", aquifer, "' (case ", case,
       ") under ", folder, ". Available aquifers: ",
       paste(thermogis_aquifers(folder), collapse = ", "))
  }
  structure(out, class = "gd_thermogis", aquifer = aquifer, case = case)
}

#' List the aquifer codes available in a ThermoGIS folder
#' @param folder root folder.
#' @export
thermogis_aquifers <- function(folder) {
  f <- list.files(folder, pattern = "_depth\\.(nc|asc|tif)$", recursive = TRUE,
                  ignore.case = TRUE)
  sort(unique(sub("_depth\\..*$", "", basename(f), ignore.case = TRUE)))
}

#' All ThermoGIS properties at one or more points
#'
#' @param tg a \code{gd_thermogis} from \code{\link{read_thermogis_aquifer}}.
#' @param x,y RD New coordinates (m).
#' @return a data frame, one row per point, one column per property.
#' @export
thermogis_at <- function(tg, x, y) {
  stopifnot(inherits(tg, "gd_thermogis"))
  vals <- vector("list", length(tg))
  names(vals) <- names(tg)
  for (kg in seq_along(tg)) {
    vals[kg] <- list(grid_value(tg[[kg]], x, y))
  }
  as.data.frame(c(list(x = x, y = y), vals))
}

#' Query the live ThermoGIS web service at a point
#'
#' Calls the ArcGIS REST \code{identify} operation of the ThermoGIS service
#' for one aquifer and returns the underlying pixel VALUE of every layer --
#' the same numbers the downloadable grids hold, without downloading them.
#' Needs internet access; uses base R only.
#'
#' @param aquifer ThermoGIS aquifer code, e.g. \code{"SLDN_STACKED"}.
#' @param x,y RD New coordinates (m) of a single point.
#' @param base the service root.
#' @param version service version suffix.
#' @return a named numeric vector, names like \code{"depth [m]"}.
#' @examples
#' \dontrun{ thermogis_identify("SLDN_STACKED", 78000, 452500) }
#' @export
thermogis_identify <- function(aquifer, x, y,
    base = "https://gis.gdngeoservices.nl/standalone/rest/services/thermogis_gdn",
    version = "v1") {
  u <- sprintf(paste0("%s/%s_%s/MapServer/identify?geometry=%.1f,%.1f",
                      "&geometryType=esriGeometryPoint&sr=28992&layers=all",
                      "&tolerance=0&mapExtent=%.1f,%.1f,%.1f,%.1f",
                      "&imageDisplay=100,100,96&returnGeometry=false&f=json"),
               base, aquifer, version, x, y, x, y, x + 1000, y + 1000)
  txt <- paste(readLines(url(u), warn = FALSE), collapse = "")
  blocks <- strsplit(txt, '\\{"layerId"')[[1]][-1]
  nm <- sub('.*?"layerName"\\s*:\\s*"([^"]+)".*', "\\1", blocks, perl = TRUE)
  val <- sub('.*?Pixel Value"\\s*:\\s*"([^"]*)".*', "\\1", blocks, perl = TRUE)
  has <- grepl("Pixel Value", blocks)
  out <- suppressWarnings(as.numeric(val[has]))
  names(out) <- sub(paste0("^", aquifer, " "), "", nm[has])
  out[!is.finite(out) | out <= -9998] <- NA
  out
}

#' Build an aquifer and a geotherm from ThermoGIS values
#'
#' Maps one ThermoGIS cell onto the inputs of \code{\link{aquifer_spec}} and
#' \code{\link{geotherm}}. ThermoGIS gives the aquifer TOP depth, the GROSS
#' thickness, net-to-gross, permeability and the aquifer temperature from its
#' 3D temperature model. The geotherm is calibrated so that the model
#' reproduces that temperature at mid-aquifer -- which is exactly where
#' \code{doublet_build()} evaluates it.
#'
#' Salinity and well spacing are NOT in ThermoGIS and must be supplied.
#'
#' @param v a named list or one-row data frame with at least \code{depth},
#'   \code{thickness_p50}, \code{permeability_p50}, \code{net_to_gross},
#'   \code{temperature}; the names used by \code{\link{thermogis_at}}.
#' @param salinity brine salinity (mass fraction).
#' @param well_distance well spacing at reservoir level (m).
#' @param surface_temp mean surface temperature (degC).
#' @param percentile which thickness and permeability to use: "p50", "p10"
#'   (ThermoGIS convention: optimistic) or "p90" (pessimistic).
#' @return a list with \code{aquifer} and \code{geotherm}.
#' @export
aquifer_from_thermogis <- function(v, salinity, well_distance,
                                   surface_temp = 10, percentile = "p50") {
  g <- function(k) {
    r <- v[[k]]
    if (is.null(r) || !is.finite(r)) {
      stop("ThermoGIS value '", k, "' is missing or not finite")
    }
    r
  }
  top <- g("depth")
  H   <- g(paste0("thickness_", percentile))
  k   <- g(paste0("permeability_", percentile))
  ntg <- g("net_to_gross")
  Tm  <- g("temperature")
  list(aquifer = aquifer_spec(top_depth_prod = top, top_depth_inj = top,
                              thickness = H, permeability = mdarcy_to_m2(k),
                              ntg = ntg, salinity = salinity,
                              well_distance = well_distance),
       geotherm = geotherm(surface_temp, temp_at_depth = Tm,
                           depth = top + H / 2))
}

# Back out to QGIS

#' Write vector results as CSV with WKT geometry, for QGIS
#'
#' QGIS opens these directly with Layer > Add Layer > Add Delimited Text
#' Layer, geometry definition "Well known text (WKT)", CRS EPSG:28992 (or
#' whatever \code{crs_note} says). No GDAL or sf needed on the R side.
#'
#' @param edges data frame with \code{x0, y0, x1, y1} (a network) -- or
#' @param points data frame with \code{x, y}.
#' @param path output CSV.
#' @param keep columns to carry across as attributes.
#' @export
write_wkt_csv <- function(path, edges = NULL, points = NULL, keep = NULL) {
  if (!is.null(edges)) {
    wkt <- sprintf("LINESTRING (%.2f %.2f, %.2f %.2f)",
                   edges$x0, edges$y0, edges$x1, edges$y1)
    df <- data.frame(wkt = wkt, edges[, intersect(keep, names(edges)), drop = FALSE])
  } else if (!is.null(points)) {
    wkt <- sprintf("POINT (%.2f %.2f)", points$x, points$y)
    df <- data.frame(wkt = wkt, points[, intersect(keep, names(points)), drop = FALSE])
  } else {
    stop("Supply edges or points.")
  }
  utils::write.csv(df, path, row.names = FALSE, fileEncoding = "UTF-8")
  invisible(path)
}

#' Convert local-metric results to RD New
#'
#' The surface tools work in a local projection centred on the study area
#' (\code{\link{project_lonlat}}). This maps those coordinates to RD New so
#' that network and client layers line up with ThermoGIS grids in QGIS.
#'
#' @param x,y local coordinates (m).
#' @param ref the projection reference from \code{\link{read_osm_buildings}}.
#' @return a list with RD \code{x}, \code{y}.
#' @export
local_to_rd <- function(x, y, ref) {
  ll <- unproject_xy(x, y, ref)
  wgs84_to_rd(ll$lat, ll$lon)
}
