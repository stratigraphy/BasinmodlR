# prospects.R -- the three ways to describe where to look
# A single site            (prospect_site)
# Gridded maps             (prospects_from_grid)
# Borehole point data      (prospects_from_boreholes)
# All return the same "prospect table": one row per candidate location.

.PROSPECT_REQUIRED <- c("x", "y", "top_depth", "thickness", "permeability_md",
                        "ntg", "salinity_ppm", "surface_temp", "gradient_c_km")
# optional uncertainty columns (used by Monte Carlo when present)
.PROSPECT_OPTIONAL <- c("perm_p90_md", "perm_p10_md",
                        "thick_minus_sd", "thick_plus_sd",
                        "depth_minus_sd", "depth_plus_sd",
                        "ntg_min", "ntg_max", "gradient_sd_c_km")

#' Validate and standardise a prospect table
#'
#' Required columns: \code{x, y, top_depth} (m TVD), \code{thickness} (m),
#' \code{permeability_md}, \code{ntg}, \code{salinity_ppm}, \code{surface_temp}
#' (degC), \code{gradient_c_km}.  Optional uncertainty columns:
#' \code{perm_p90_md, perm_p10_md, thick_minus_sd, thick_plus_sd, depth_minus_sd,
#' depth_plus_sd, ntg_min, ntg_max}.  An \code{id} column is created if missing.
#'
#' @param df a data frame.
#' @return a data frame of class \code{gx_prospects}.
#' @export
prospect_table <- function(df) {
  df <- as.data.frame(df)
  miss <- setdiff(.PROSPECT_REQUIRED, names(df))
  if (length(miss)) {
    stop("Missing prospect columns: ", paste(miss, collapse = ", "))
  }
  if (!"id" %in% names(df)) {
    df$id <- sprintf("P%03d", seq_len(nrow(df)))
  }
  df$id <- as.character(df$id)
  bad <- !stats::complete.cases(df[, .PROSPECT_REQUIRED])
  if (any(bad)) {
    warning(sum(bad), " prospect(s) with missing required values were dropped.")
    df <- df[!bad, , drop = FALSE]
  }
  stopifnot(all(df$thickness > 0), all(df$permeability_md > 0),
            all(df$ntg > 0 & df$ntg <= 1), all(df$top_depth > 0),
            all(df$gradient_c_km > 0))
  rownames(df) <- NULL
  structure(df, class = c("gx_prospects", "data.frame"))
}

#' A single site
#'
#' @param id site label.
#' @param x,y coordinates.
#' @param top_depth aquifer top (m TVD).
#' @param thickness gross aquifer thickness (m).
#' @param permeability_md permeability (mD).
#' @param ntg net-to-gross.
#' @param salinity_ppm salinity (ppm).
#' @param surface_temp mean surface temperature (degC).
#' @param gradient_c_km geothermal gradient (degC/km).
#' @param ... optional uncertainty columns, see \code{\link{prospect_table}}.
#' @return a one-row \code{gx_prospects}.
#' @export
prospect_site <- function(id = "Site", x, y, top_depth, thickness, permeability_md,
                          ntg, salinity_ppm, surface_temp, gradient_c_km, ...) {
  prospect_table(data.frame(id = id, x = x, y = y, top_depth = top_depth,
                            thickness = thickness, permeability_md = permeability_md,
                            ntg = ntg, salinity_ppm = salinity_ppm,
                            surface_temp = surface_temp, gradient_c_km = gradient_c_km,
                            ..., stringsAsFactors = FALSE))
}

#' Prospects from gridded maps
#'
#' @param grid either a data frame with one row per cell, or a
#'   \code{terra::SpatRaster} whose layers are the map layers.
#' @param map named character vector mapping prospect columns to grid
#'   column / layer names, e.g. \code{c(top_depth = "depth_top", thickness = "thk", ...)}.
#'   Columns not in \code{map} are assumed to carry their standard name.
#' @param constants named list of values applied to every cell for properties
#'   that have no map (e.g. \code{list(salinity_ppm = 140000, ntg = 0.8)}).
#' @param min_depth,max_depth optional depth window (m) to keep.
#' @return a \code{gx_prospects} table.
#' @export
prospects_from_grid <- function(grid, map = character(), constants = list(),
                                min_depth = 0, max_depth = Inf) {
  if (inherits(grid, "SpatRaster")) {
    if (!requireNamespace("terra", quietly = TRUE)) {
      stop("Package 'terra' is needed to read raster input.")
    }
    df <- as.data.frame(grid, xy = TRUE, na.rm = FALSE)
  } else {
    df <- as.data.frame(grid)
  }
  out <- data.frame(row.names = seq_len(nrow(df)))
  for (col in c(.PROSPECT_REQUIRED, .PROSPECT_OPTIONAL, "id")) {
    src <- if (col %in% names(map)) { map[[col]] } else { col }
    if (!is.null(constants[[col]])) {
      out[[col]] <- constants[[col]]
    } else if (src %in% names(df)) {
      out[[col]] <- df[[src]]
    }
  }
  out <- out[!is.na(out$top_depth) & out$top_depth >= min_depth &
               out$top_depth <= max_depth, , drop = FALSE]
  prospect_table(out)
}

#' Prospects interpolated from borehole data
#'
#' Inverse-distance weighting of borehole values onto target locations.
#' Permeability and thickness are interpolated in log space.  The geothermal
#' gradient at each borehole is backed out from its bottom-hole temperature
#' (\code{bht_temp} at \code{bht_depth}) and \code{surface_temp}.
#'
#' @param boreholes data frame with \code{x, y, top_depth, thickness,
#'   permeability_md, ntg, salinity_ppm, surface_temp, bht_temp, bht_depth}
#'   (optionally \code{gradient_c_km} instead of the BHT pair).
#' @param targets data frame with \code{x, y} (and optional \code{id}); or a
#'   list \code{list(xlim=, ylim=, n=)} describing a regular grid.
#' @param power IDW power.
#' @param max_dist maximum distance (same units as x, y) to the nearest
#'   borehole; targets further away are dropped (no extrapolation).
#' @param n_nearest number of nearest boreholes used per target.
#' @return a \code{gx_prospects} table with the standard deviations of the
#'   neighbouring values filled in as uncertainty columns where they can be estimated.
#' @export
prospects_from_boreholes <- function(boreholes, targets, power = 2,
                                     max_dist = Inf, n_nearest = 6) {
  bh <- as.data.frame(boreholes)
  if (!"gradient_c_km" %in% names(bh)) {
    need <- c("bht_temp", "bht_depth", "surface_temp")
    if (!all(need %in% names(bh))) {
      stop("Boreholes need `gradient_c_km`, or `bht_temp`, `bht_depth`, `surface_temp`.")
    }
    bh$gradient_c_km <- (bh$bht_temp - bh$surface_temp) / bh$bht_depth * 1000
  }
  need <- c("x", "y", "top_depth", "thickness", "permeability_md", "ntg",
            "salinity_ppm", "surface_temp", "gradient_c_km")
  miss <- setdiff(need, names(bh))
  if (length(miss)) {
    stop("Missing borehole columns: ", paste(miss, collapse = ", "))
  }
  if (nrow(bh) < 3) {
    stop("At least 3 boreholes are needed to interpolate.")
  }
  if (is.list(targets) && !is.data.frame(targets)) {
    gx <- seq(targets$xlim[1], targets$xlim[2], length.out = targets$n)
    gy <- seq(targets$ylim[1], targets$ylim[2], length.out = targets$n)
    targets <- expand.grid(x = gx, y = gy)
  }
  tg <- as.data.frame(targets)
  if (!"id" %in% names(tg)) {
    tg$id <- sprintf("P%03d", seq_len(nrow(tg)))
  }
  logv <- c("permeability_md", "thickness")
  linv <- c("top_depth", "ntg", "salinity_ppm", "surface_temp", "gradient_c_km")
  out <- tg[, c("id", "x", "y"), drop = FALSE]
  k <- min(n_nearest, nrow(bh))
  res <- matrix(NA_real_, nrow(tg), length(c(logv, linv)),
                dimnames = list(NULL, c(logv, linv)))
  perm_sd <- rep(NA_real_, nrow(tg))
  keep <- rep(TRUE, nrow(tg))
  for (i in seq_len(nrow(tg))) {
    d <- sqrt((bh$x - tg$x[i])^2 + (bh$y - tg$y[i])^2)
    if (min(d) > max_dist) {
      keep[i] <- FALSE
      next
    }
    o <- order(d)[seq_len(k)]
    w <- 1 / pmax(d[o], 1e-9)^power
    w <- w / sum(w)
    for (v in linv)  {
      res[i, v] <- sum(w * bh[[v]][o])
    }
    for (v in logv)  {
      res[i, v] <- exp(sum(w * log(bh[[v]][o])))
    }
    perm_sd[i] <- sqrt(sum(w * (log(bh$permeability_md[o]) -
                                  sum(w * log(bh$permeability_md[o])))^2))
  }
  out <- cbind(out, as.data.frame(res))
  # permeability spread -> P90/P10 (log-normal-style) from neighbouring wells
  ok <- is.finite(perm_sd) & perm_sd > 0
  out$perm_p90_md <- ifelse(ok, out$permeability_md * exp(-1.2816 * perm_sd), NA)
  out$perm_p10_md <- ifelse(ok, out$permeability_md * exp( 1.2816 * perm_sd), NA)
  out <- out[keep, , drop = FALSE]
  prospect_table(out)
}

# distance between a client and each prospect, in km
client_distance_km <- function(prospects, client) {
  if (identical(client$coords, "lonlat")) {
    r <- pi / 180
    R <- 6371.0088
    dphi <- (prospects$y - client$y) * r
    dl <- (prospects$x - client$x) * r
    a <- sin(dphi / 2)^2 + cos(client$y * r) * cos(prospects$y * r) * sin(dl / 2)^2
    2 * R * asin(pmin(1, sqrt(a)))
  } else {
    sqrt((prospects$x - client$x)^2 + (prospects$y - client$y)^2) / 1000
  }
}
