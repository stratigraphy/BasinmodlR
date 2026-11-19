# 07-spatial.R -- local projection, OSM import and map plotting
#
# Deliberately dependency-free: no sf, no sp, no GDAL. A district-heating
# study covers a few square kilometres, over which a local equirectangular
# projection about the site centroid is accurate to far better than the
# uncertainty in anything else in this model (< 0.1 m per km at these
# latitudes). If you later need true CRS handling, swap `project_lonlat`
# for sf::st_transform and nothing else changes.
#
# Input format is produced by data/fetch_osm.py, which downloads from
# OpenStreetMap via Overpass and flattens to CSV. Any other source works
# as long as it provides the same columns.

#' Project longitude/latitude to local metric coordinates
#'
#' Equirectangular projection about a reference point: x east, y north, both
#' in metres from the reference. Distortion grows with distance from the
#' reference and with latitude; keep the study area within a few tens of km.
#'
#' @param lon,lat coordinates in decimal degrees.
#' @param lon0,lat0 reference point; defaults to the centroid of the input.
#' @return a list with \code{x}, \code{y} (metres) and the reference point.
#' @examples
#' p <- project_lonlat(c(11.58, 11.59), c(53.37, 53.38))
#' round(p$x); round(p$y)
#' @export
project_lonlat <- function(lon, lat, lon0 = NULL, lat0 = NULL) {
  if (is.null(lon0)) {
    lon0 <- mean(range(lon, na.rm = TRUE))
  }
  if (is.null(lat0)) {
    lat0 <- mean(range(lat, na.rm = TRUE))
  }
  m_per_deg_lat <- 111132.92 - 559.82 * cos(2 * lat0 * pi / 180) +
    1.175 * cos(4 * lat0 * pi / 180)
  m_per_deg_lon <- 111412.84 * cos(lat0 * pi / 180) -
    93.5 * cos(3 * lat0 * pi / 180)
  list(x = (lon - lon0) * m_per_deg_lon,
       y = (lat - lat0) * m_per_deg_lat,
       lon0 = lon0, lat0 = lat0,
       m_per_deg_lon = m_per_deg_lon, m_per_deg_lat = m_per_deg_lat)
}

#' @rdname project_lonlat
#' @param x,y local metric coordinates.
#' @param ref the list returned by \code{project_lonlat}.
#' @export
unproject_xy <- function(x, y, ref) {
  list(lon = ref$lon0 + x / ref$m_per_deg_lon,
       lat = ref$lat0 + y / ref$m_per_deg_lat)
}

#' Read OSM building footprints
#'
#' @param path CSV written by \code{fetch_osm.py}: one row per building with
#'   \code{osm_id, building, amenity, shop, levels, height, name,
#'   footprint_m2, lon, lat}.
#' @param ref optional projection reference from \code{\link{project_lonlat}};
#'   created from the data if absent.
#' @return a data frame of buildings with added \code{x}, \code{y} (m), and the
#'   projection reference as attribute \code{"ref"}.
#' @export
read_osm_buildings <- function(path, ref = NULL) {
  b <- utils::read.csv(path, stringsAsFactors = FALSE, encoding = "UTF-8")
  stopifnot(all(c("footprint_m2", "lon", "lat") %in% names(b)))
  p <- if (is.null(ref)) {
    project_lonlat(b$lon, b$lat)
  } else { project_lonlat(b$lon, b$lat, ref$lon0, ref$lat0) }
  b$x <- p$x
  b$y <- p$y
  attr(b, "ref") <- p
  b
}

#' Read OSM street centrelines
#'
#' @param path CSV written by \code{fetch_osm.py}: one row per way VERTEX with
#'   \code{osm_id, highway, name, seq, lon, lat}.
#' @param ref projection reference; strongly recommended to pass the one from
#'   \code{\link{read_osm_buildings}} so both layers share an origin.
#' @param keep optional character vector of \code{highway} values to retain.
#' @return a data frame of vertices with \code{x}, \code{y}, ordered within way.
#' @export
read_osm_streets <- function(path, ref = NULL, keep = NULL) {
  s <- utils::read.csv(path, stringsAsFactors = FALSE, encoding = "UTF-8")
  stopifnot(all(c("osm_id", "seq", "lon", "lat") %in% names(s)))
  if (!is.null(keep)) {
    s <- s[s$highway %in% keep, , drop = FALSE]
  }
  p <- if (is.null(ref)) {
    project_lonlat(s$lon, s$lat)
  } else { project_lonlat(s$lon, s$lat, ref$lon0, ref$lat0) }
  s$x <- p$x
  s$y <- p$y
  s <- s[order(s$osm_id, s$seq), , drop = FALSE]
  attr(s, "ref") <- p
  s
}

#' Read OSM building outlines (polygon rings)
#'
#' Optional: only needed to draw filled building polygons on maps. The model
#' itself works from centroids and footprint areas alone.
#'
#' @param path CSV with \code{osm_id, seq, lon, lat}, one row per ring vertex.
#' @param ref projection reference.
#' @return a data frame of ring vertices with \code{x}, \code{y}.
#' @export
read_osm_outlines <- function(path, ref = NULL) {
  o <- utils::read.csv(path, stringsAsFactors = FALSE, encoding = "UTF-8")
  p <- if (is.null(ref)) {
    project_lonlat(o$lon, o$lat)
  } else { project_lonlat(o$lon, o$lat, ref$lon0, ref$lat0) }
  o$x <- p$x
  o$y <- p$y
  o[order(o$osm_id, o$seq), , drop = FALSE]
}

# Map plotting helpers (base graphics, so they work on any R install)

#' Open a square-aspect map canvas
#'
#' @param xlim,ylim extents in metres; derived from \code{x},\code{y} if absent.
#' @param x,y optional coordinates used to set the extent.
#' @param margin fractional padding around the extent.
#' @param bg background colour.
#' @param main title.
#' @export
map_canvas <- function(x = NULL, y = NULL, xlim = NULL, ylim = NULL,
                       margin = 0.04, bg = "white", main = "") {
  if (is.null(xlim)) {
    xlim <- range(x, na.rm = TRUE)
  }
  if (is.null(ylim)) {
    ylim <- range(y, na.rm = TRUE)
  }
  dx <- diff(xlim)
  dy <- diff(ylim)
  xlim <- xlim + c(-1, 1) * margin * dx
  ylim <- ylim + c(-1, 1) * margin * dy
  graphics::par(mar = c(2.2, 2.2, if (nzchar(main)) { 2.4 } else { 0.6 }, 0.6),
                bg = bg, xaxs = "i", yaxs = "i")
  graphics::plot.new()
  graphics::plot.window(xlim = xlim, ylim = ylim, asp = 1)
  if (nzchar(main)) {
    graphics::title(main = main, cex.main = 1.0, font.main = 1)
  }
  invisible(list(xlim = xlim, ylim = ylim))
}

#' Draw building polygons, optionally shaded by a value
#'
#' @param outlines data frame from \code{\link{read_osm_outlines}}.
#' @param values optional named numeric vector indexed by \code{osm_id}.
#' @param palette function taking n and returning n colours.
#' @param breaks optional numeric breaks for the colour classes.
#' @param border border colour, \code{NA} for none.
#' @param default_col fill used where no value is available.
#' @return invisibly, the breaks and colours used (for the legend).
#' @export
map_buildings <- function(outlines, values = NULL,
                          palette = grDevices::hcl.colors,
                          breaks = NULL, border = NA, default_col = "grey88") {
  ids <- unique(outlines$osm_id)
  cols <- rep(default_col, length(ids))
  names(cols) <- as.character(ids)
  info <- NULL
  if (!is.null(values)) {
    v <- values[as.character(ids)]
    if (is.null(breaks)) {
      fin <- v[is.finite(v)]
      breaks <- if (length(fin) > 5) {
        unique(stats::quantile(fin, seq(0, 1, length.out = 6), na.rm = TRUE))
      } else { range(fin, na.rm = TRUE) }
    }
    nb <- max(length(breaks) - 1, 1)
    pal <- palette(nb, "YlOrRd", rev = TRUE)
    k <- cut(v, breaks = breaks, include.lowest = TRUE, labels = FALSE)
    cols[!is.na(k)] <- pal[k[!is.na(k)]]
    info <- list(breaks = breaks, colours = pal)
  }
  sp <- split(outlines, outlines$osm_id)
  for (id in names(sp)) {
    g <- sp[[id]]
    graphics::polygon(g$x, g$y, col = cols[[id]], border = border, lwd = 0.3)
  }
  invisible(info)
}

#' Draw street centrelines
#' @param streets data frame from \code{\link{read_osm_streets}}.
#' @param col line colour.
#' @param lwd line width.
#' @export
map_streets <- function(streets, col = "grey62", lwd = 0.7) {
  sp <- split(streets, streets$osm_id)
  for (w in sp) {
    graphics::lines(w$x, w$y, col = col, lwd = lwd)
  }
  invisible(NULL)
}

#' Draw a routed pipe network, line width scaled by nominal diameter
#'
#' @param edges data frame with \code{x0,y0,x1,y1} and optionally \code{dn_mm}.
#' @param col line colour.
#' @param lwd_range line widths mapped to the smallest and largest DN.
#' @export
map_network <- function(edges, col = "#B2182B", lwd_range = c(1.2, 5)) {
  lw <- if (!is.null(edges$dn_mm) && diff(range(edges$dn_mm)) > 0) {
    r <- range(edges$dn_mm)
    lwd_range[1] + (edges$dn_mm - r[1]) / diff(r) * diff(lwd_range)
  } else { rep(mean(lwd_range), nrow(edges)) }
  graphics::segments(edges$x0, edges$y0, edges$x1, edges$y1,
                     col = col, lwd = lw, lend = 1)
  invisible(NULL)
}

#' Add a metric scale bar
#' @param length_m bar length in metres; chosen automatically if \code{NULL}.
#' @param pos corner, one of "bottomleft", "bottomright".
#' @param col bar and text colour.
#' @export
map_scalebar <- function(length_m = NULL, pos = "bottomleft", col = "grey20") {
  u <- graphics::par("usr")
  if (is.null(length_m)) {
    target <- 0.22 * (u[2] - u[1])
    nice <- c(50, 100, 200, 250, 500, 1000, 2000, 5000)
    length_m <- nice[which.min(abs(nice - target))]
  }
  pad <- 0.05 * (u[2] - u[1])
  y <- u[3] + 0.06 * (u[4] - u[3])
  x0 <- if (pos == "bottomleft") { u[1] + pad } else { u[2] - pad - length_m }
  graphics::segments(x0, y, x0 + length_m, y, lwd = 3, col = col, lend = 1)
  graphics::segments(c(x0, x0 + length_m), y - 0.008 * (u[4] - u[3]),
                     c(x0, x0 + length_m), y + 0.008 * (u[4] - u[3]),
                     lwd = 3, col = col)
  graphics::text(x0 + length_m / 2, y, pos = 3, offset = 0.35, col = col,
                 cex = 0.75,
                 labels = if (length_m >= 1000) {
                   paste0(length_m / 1000, " km")
                 } else { paste0(length_m, " m") })
  invisible(length_m)
}

#' Add a north arrow
#' @param pos corner, "topright" or "topleft".
#' @param col colour.
#' @export
map_north <- function(pos = "topright", col = "grey20") {
  u <- graphics::par("usr")
  pad <- 0.05 * (u[2] - u[1])
  x <- if (pos == "topright") { u[2] - pad } else { u[1] + pad }
  y <- u[4] - 0.10 * (u[4] - u[3])
  h <- 0.055 * (u[4] - u[3])
  graphics::arrows(x, y, x, y + h, length = 0.07, lwd = 2, col = col)
  graphics::text(x, y + h, "N", pos = 3, offset = 0.2, cex = 0.8, col = col)
  invisible(NULL)
}

#' Add a graduated-colour legend for a map
#' @param breaks numeric breaks.
#' @param colours colours, length one less.
#' @param title legend title.
#' @param pos corner.
#' @param digits label rounding.
#' @param fmt optional function formatting a break value to a label.
#' @export
map_legend <- function(breaks, colours, title = "", pos = "topleft",
                       digits = 0, fmt = NULL) {
  if (is.null(fmt)) {
    lab <- format(round(breaks, digits), big.mark = " ", trim = TRUE)
  } else {
    lab <- character(length(breaks))
    for (i in seq_along(breaks)) {
      lab[i] <- fmt(breaks[[i]])
    }
  }
  txt <- paste(lab[-length(lab)], lab[-1], sep = " \u2013 ")
  graphics::legend(pos, legend = txt, fill = colours, bty = "n",
                   cex = 0.72, title = title, title.adj = 0, border = NA,
                   inset = c(0.01, 0.02))
  invisible(NULL)
}

#' Rasterise point values onto a regular grid (heat density map)
#'
#' Sums \code{value} into square cells, giving for example annual heat demand
#' per hectare -- the standard screening map for district-heating viability.
#'
#' @param x,y point coordinates (m).
#' @param value value to sum into cells.
#' @param cell cell size (m).
#' @return a list with \code{xs}, \code{ys} (cell centres) and matrix \code{z}.
#' @export
rasterise_sum <- function(x, y, value, cell = 100) {
  xr <- range(x, na.rm = TRUE)
  yr <- range(y, na.rm = TRUE)
  # +1 so that a point lying exactly on the upper edge of the extent gets
  # its own cell rather than being clamped back into the previous one.
  nx <- max(1L, as.integer(diff(xr) %/% cell) + 1L)
  ny <- max(1L, as.integer(diff(yr) %/% cell) + 1L)
  ix <- pmin(nx, pmax(1L, as.integer((x - xr[1]) %/% cell) + 1L))
  iy <- pmin(ny, pmax(1L, as.integer((y - yr[1]) %/% cell) + 1L))
  z <- matrix(0, nx, ny)
  cell_id <- (iy - 1L) * nx + ix
  occupied <- sort(unique(cell_id))
  for (k in seq_along(occupied)) {
    z[occupied[k]] <- sum(value[which(cell_id == occupied[k])])
  }
  z[!is.finite(z)] <- 0
  list(xs = xr[1] + (seq_len(nx) - 0.5) * cell,
       ys = yr[1] + (seq_len(ny) - 0.5) * cell,
       z = z, cell = cell, x0 = xr[1], y0 = yr[1], nx = nx, ny = ny)
}

#' Look up a raster value at point locations
#'
#' Companion to \code{\link{rasterise_sum}}: gives every building the heat
#' density of the cell it sits in, which is the quantity a density threshold
#' screens on.
#'
#' @param r a raster list from \code{\link{rasterise_sum}}.
#' @param x,y point coordinates (m).
#' @return numeric vector of cell values, 0 outside the raster.
#' @export
density_at_points <- function(r, x, y) {
  ix <- as.integer((x - r$x0) %/% r$cell) + 1L
  iy <- as.integer((y - r$y0) %/% r$cell) + 1L
  ok <- ix >= 1 & ix <= r$nx & iy >= 1 & iy <= r$ny
  out <- numeric(length(x))
  out[ok] <- r$z[cbind(ix[ok], iy[ok])]
  out
}


#' Open a PNG device that works on Windows, macOS and Linux
#'
#' Uses the platform's default bitmap type (never a cairo device), so figure
#' scripts run the same on Windows, macOS and Linux.
#'
#' @param file output path.
#' @param width,height pixels.
#' @param res resolution (ppi).
#' @export
gd_png <- function(file, width = 1800, height = 1600, res = 220) {
  grDevices::png(file, width = width, height = height, res = res)
}
