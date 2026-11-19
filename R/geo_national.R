# national.R -- portfolio-scale client screening (the "nation-wide" model)
#
# After Arts (2018, NUON internship): instead of one client and its network,
# screen THOUSANDS of clients at once.
# Every aquifer layer of the national ThermoGIS download is sampled at
# every client (sample_aquifers),
# Per client the best value over the layers is taken (summarise_aquifers):
# max power, min cost, max temperature, max permeability,
# Any number of constraint layers exclude, flag or require (constraint_layer,
# exclusion_zones / apply_exclusions); nothing is hard-wired to licences,
# Thresholds come from editable presets (sector_rules),
# Clients come from any number of groups (client_layer / client_table), each
# with its own demand unit, full-load hours and supply temperature; a site must
# carry >= 25 % of the doublet alone or pooled with clients of ANY group nearby,
# Optionally the best geology within a search radius is used (geology_grid),
# because the rock under a client may be poor while better rock is nearby.
# Everything is a plain function over data frames and sf layers; the layers are yours.


# Neighbour search by grid bucketing (portfolio scale: 1e5 clients are fine) ####
.bucket <- function(x, y, r) paste(floor(x / r), floor(y / r))
.near_idx <- function(cx, cy, px, py, r) {
  key <- .bucket(px, py, r)
  idx <- split(seq_along(px), key)
  cxi <- floor(cx / r)
  cyi <- floor(cy / r)
  out <- vector("list", length(cx))
  for (i in seq_along(cx)) {
    ks <- as.vector(outer(cxi[i] + -1:1, cyi[i] + -1:1, function(a, b) paste(a, b)))
    j <- unlist(idx[ks], use.names = FALSE)
    if (!length(j)) {
      out[i] <- list(integer())
    } else {
      out[i] <- list(j[sqrt((px[j] - cx[i])^2 + (py[j] - cy[i])^2) <= r])
    }
  }
  out
}
.neighbour_sums <- function(cx, cy, px, py, v, r) {
  # other points within r (a point at the client's own position, i.e. the client itself, is left out once)
  nb <- .near_idx(cx, cy, px, py, r)
  self <- seq_along(cx)                        # pool starts with the clients themselves
  s <- numeric(length(cx))
  for (i in seq_along(cx)) {
    j <- setdiff(nb[[i]], self[i])
    s[i] <- sum(v[j])
  }
  nn <- numeric(length(cx))
  for (i in seq_along(cx)) {
    nn[i] <- length(setdiff(nb[[i]], self[i]))
  }
  list(sum = s, n = nn)
}
.best_near <- function(cx, cy, px, py, val, r) {
  nb <- .near_idx(cx, cy, px, py, r)
  o <- vector("list", length(cx))
  for (i in seq_along(cx)) {
    j <- nb[[i]]
    j <- j[is.finite(val[j])]
    if (!length(j)) {
      o[i] <- list(c(NA, NA, NA))
    } else {
      k <- j[which.max(val[j])]
      o[i] <- list(c(k, val[k], sqrt((px[k] - cx[i])^2 + (py[k] - cy[i])^2)))
    }
  }
  m <- do.call(rbind, o)
  list(j = m[, 1], value = m[, 2], dist = m[, 3])
}

# per-group summaries over the groups `gs` (in that order; named by `gs` when it is character), for report tables
.group_sums <- function(v, g, gs) {
  out <- numeric(length(gs))
  for (i in seq_along(gs)) {
    out[i] <- sum(v[g == gs[i]])
  }
  if (is.character(gs)) {
    names(out) <- gs
  }
  out
}
.group_unique <- function(v, g, gs) {
  out <- character(length(gs))
  for (i in seq_along(gs)) {
    out[i] <- paste(unique(v[g == gs[i]]), collapse = "/")
  }
  if (is.character(gs)) {
    names(out) <- gs
  }
  out
}

.calibrate_sampled <- function(d, fa, design, n, salinity_ppm) {
  f0 <- do.call(screen_mwth, c(list(d$depth, d$thickness, d$perm_md, temp_c = d$temp_c), fa))$mwth
  cand <- which(f0 > 1)                           # net power is negative for weak cells (pump losses): calibrate where it counts
  if (length(cand) < 12) {
    cand <- which(f0 > 0.3)
  }
  if (length(cand) < 8) {
    cand <- which(f0 > 0.15)
  }
  if (length(cand) < 8) {
    stop("Too few productive cells to calibrate; give `dp_bar` or set calibrate = FALSE.")
  }
  ord <- cand[order(f0[cand])]
  pick <- ord[unique(round(seq(1, length(ord), length.out = min(n, length(ord)))))]
  L <- data.frame(id = sprintf("k%d", seq_along(pick)), x = 0, y = 0, top_depth = d$depth[pick],
                  thickness = d$thickness[pick], perm_md = d$perm_md[pick], temp_c = d$temp_c[pick])
  pr <- layers_to_prospects(L, salinity_ppm = salinity_ppm)
  cl <- client_report("National sample", "Calibration", "BasinmodlR", heat_price = 10,
                      injection_temp = fa$t_inj, full_load_hours = 6000)
  sr <- screen_prospects(pr, cl, design, example_assumptions(), mc_n = 0, cores = 1)
  calibrate_fast_screen(sr, pr, min_mw = 0.1, t_inj = fa$t_inj, spacing_m = fa$spacing_m, rw_m = 0.108, skin = fa$skin)
}

#' Aquifers in a ThermoGIS download folder
#' @param folder the \code{thermogis_webmaps...} folder.
#' @return character vector of sub-folders that hold depth, thickness, permeability and temperature.
#' @export
list_aquifers <- function(folder) {
  d <- list.dirs(folder, recursive = FALSE, full.names = FALSE)
  need <- c("depth", "thickness", "perm_md", "temp_c")
  ok <- logical(length(d))
  for (i in seq_along(d)) {
    found <- character(length(need))
    for (k in seq_along(need)) {
      found[k] <- .tg_find(folder, d[i], need[k])
    }
    ok[i] <- !any(is.na(found))
  }
  d[ok]
}

.xy <- function(x) {
  if (inherits(x, "sf")) {
    m <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(x)))
    return(data.frame(x = m[, 1], y = m[, 2]))
  }
  stopifnot(all(c("x", "y") %in% names(x)))
  data.frame(x = x$x, y = x$y)
}

#' Sample every aquifer layer at every client
#'
#' The national grids are never reprojected or loaded whole: the client coordinates are
#' transformed to each raster's own CRS (ED50 / UTM 31N for the 2018 release) and the values
#' read at those points.  For each client and each aquifer the table holds depth, thickness,
#' permeability, temperature, ThermoGIS' own power and flow when present, and the power, flow and
#' levelised cost of the closed-form screen (\code{\link{screen_mwth}}, \code{\link{screen_utc}}).
#' A client is only \dQuote{in} an aquifer where depth, thickness, permeability and temperature
#' are all present (the same footprint rule as \code{\link{thermogis_rasters}}).
#'
#' @param points data frame with \code{x}, \code{y} (and \code{id}), or an \code{sf} object.
#' @param folder ThermoGIS download folder (one sub-folder per aquifer).
#' @param aquifers aquifer names; default all that \code{\link{list_aquifers}} finds.
#' @param crs CRS of the point coordinates (default RD New).
#' @param t_inj injection temperature (degC).
#' @param dp_bar overpressure (bar) for the closed-form screen.  \code{NULL} (default) with \code{calibrate = TRUE}
#'   fits it once to \code{n_calib} full-engine runs of the sampled cells (see \code{\link{calibrate_fast_screen}}),
#'   so the national numbers agree with the engine; with \code{calibrate = FALSE} the admissible-overpressure
#'   rule is used, which is optimistic (roughly a factor 2 higher than the full engine for the Dutch aquifers).
#' @param calibrate,n_calib calibrate \code{dp_bar} on the full engine (default) and with how many runs.
#' @param salinity_ppm brine salinity used for viscosity (default 100,000 ppm).
#' @param design a \code{\link{well_design}} (well distance, skin).
#' @param financing,... passed to \code{\link{screen_utc}} (e.g. \code{elec_price}, \code{full_load_hours}).
#' @param progress print a line per aquifer.
#' @return a long data frame of class \code{gx_sampled}: one row per client and aquifer in which the client lies.
#' @export
sample_aquifers <- function(points, folder, aquifers = NULL, crs = "EPSG:28992", t_inj = 30,
                            dp_bar = NULL, calibrate = TRUE, n_calib = 25, salinity_ppm = 100000,
                            design = well_design(), financing = "loan",
                            ..., progress = FALSE) {
  .need("terra")
  .need("sf")
  p <- .xy(points)
  p$id <- if ("id" %in% names(points)) { as.character(points$id) } else { sprintf("P%d", seq_len(nrow(p))) }
  if (is.null(aquifers)) {
    aquifers <- list_aquifers(folder)
  }
  if (!length(aquifers)) {
    stop("No aquifer found in ", folder)
  }
  skin <- mean(c(design$skin_prod, design$skin_inj))
  pts <- sf::st_as_sf(p, coords = c("x", "y"), crs = crs, remove = FALSE)
  out <- vector("list", length(aquifers))
  for (ai in seq_along(aquifers)) {
    a <- aquifers[[ai]]
    what <- c("depth", "thickness", "perm_md", "temp_c", "power_mw", "flow_m3h", "eur_gj")
    files <- character(length(what))
    for (wi in seq_along(what)) {
      files[wi] <- .tg_find(folder, a, what[wi])
    }
    names(files) <- what
    if (any(is.na(files[1:4]))) {
      if (progress) {
        message("skip ", a, " (files missing)")
      }
      next
    }
    files <- files[!is.na(files)]
    r0 <- terra::rast(files[[1]])
    xy <- sf::st_coordinates(sf::st_transform(pts, terra::crs(r0)))
    v <- vector("list", length(files))
    for (fi in seq_along(files)) {
      v[fi] <- list(terra::extract(terra::rast(files[[fi]]), xy)[, 1])
    }
    names(v) <- names(files)
    d <- as.data.frame(v)
    names(d) <- names(files)
    names(d)[names(d) == "power_mw"] <- "tg_mwth"
    names(d)[names(d) == "flow_m3h"] <- "tg_m3h"
    names(d)[names(d) == "eur_gj"] <- "tg_utc"
    inn <- is.finite(d$depth) & is.finite(d$thickness) & d$thickness > 0 & is.finite(d$perm_md) & is.finite(d$temp_c)
    if (progress) {
      message(sprintf("%-10s %d of %d clients inside", a, sum(inn), nrow(p)))
    }
    if (!any(inn)) {
      next
    }
    for (nm in c("tg_mwth", "tg_m3h", "tg_utc")) {
      if (!nm %in% names(d)) {
        d[[nm]] <- NA_real_
      }
    }
    d <- d[inn, , drop = FALSE]
    out[ai] <- list(data.frame(id = p$id[inn], x = p$x[inn], y = p$y[inn], aquifer = a, d, stringsAsFactors = FALSE))
  }
  out <- do.call(rbind, out)
  if (is.null(out)) {
    stop("No client lies inside any aquifer footprint.")
  }
  fa <- list(t_inj = t_inj, spacing_m = design$well_distance_m, skin = skin, salinity = salinity_ppm / 1e6)
  cal <- NULL
  if (is.null(dp_bar) && calibrate) {
    cal <- tryCatch(.calibrate_sampled(out, fa, design, n_calib, salinity_ppm), error = function(e) NULL)
    if (is.null(cal)) {
      warning("Too few productive sampled cells to calibrate the closed-form screen on the full engine; using the default ",
              "effective overpressure of 6.5 bar (fitted on Dutch West Netherlands Basin cells). Pass `dp_bar` to override.", call. = FALSE)
      cal <- list(dp_bar = 6.5, spearman = NA_real_, median_ratio = NA_real_, n = 0L)
    }
    dp_bar <- cal$dp_bar
    if (progress) {
      message(sprintf("overpressure %.1f bar (rank correlation %.2f, n = %d)", cal$dp_bar, cal$spearman, cal$n))
    }
  }
  sc <- do.call(screen_mwth, c(list(out$depth, out$thickness, out$perm_md, temp_c = out$temp_c, dp_bar = dp_bar), fa))
  out$mwth <- sc$mwth
  out$m3h <- sc$q_m3h
  out$utc <- screen_utc(out$mwth, out$depth + out$thickness / 2, financing = financing, ...)
  structure(out, class = c("gx_sampled", "data.frame"), t_inj = t_inj, dp_bar = dp_bar, calibration = cal)
}

#' Best geology per client over all aquifers
#'
#' The thesis' reading of ~29 layers: each criterion is a boundary condition on its own layer
#' (maximum power over the layers, minimum cost over the layers, maximum temperature, maximum
#' permeability), so the layer that gives the power need not be the one that gives the lowest cost.
#' With \code{same_layer = TRUE} the thresholds must hold in ONE layer, which is stricter and
#' more honest; thresholds then come from \code{rules}.
#' @param s a \code{gx_sampled}.
#' @param rules optional rule set from \code{\link{sector_rules}}, needed for \code{same_layer = TRUE}.
#' @param same_layer require all geological thresholds in a single aquifer.
#' @param power which power to use: \code{"engine"} (closed-form screen, default) or \code{"thermogis"}.
#' @return data frame, one row per client: \code{n_aquifers}, \code{best_mwth}, \code{best_mwth_aquifer},
#'   \code{min_utc}, \code{min_utc_aquifer}, \code{max_temp_c}, \code{max_perm_md}, \code{max_tg_mwth}, \code{min_tg_utc} (ThermoGIS' own cost layer),
#'   \code{best_depth_m}, \code{best_m3h}.
#' @export
summarise_aquifers <- function(s, rules = NULL, same_layer = FALSE, power = c("engine", "thermogis")) {
  power <- match.arg(power)
  s <- as.data.frame(s)
  s$p <- if (power == "thermogis" && "tg_mwth" %in% names(s)) { s$tg_mwth } else { s$mwth }
  if (same_layer) {
    if (is.null(rules)) {
      stop("same_layer = TRUE needs `rules`.")
    }
    ok <- with(s, is.finite(p) & p >= rules$min_mwth & temp_c >= rules$min_temp_c &
                 perm_md >= rules$min_perm_md & is.finite(utc) & utc > 0 & utc <= rules$max_utc)
    s$p[!ok] <- NA_real_
    s$utc[!ok] <- NA_real_
  }
  s$id <- as.character(s$id)
  ids <- unique(s$id)
  pw <- ifelse(is.finite(s$p), s$p, -Inf)
  ut <- ifelse(is.finite(s$utc) & s$utc > 0, s$utc, Inf)
  first <- function(ord) ord[!duplicated(s$id[ord])]
  ip <- first(order(s$id, -pw))
  iu <- first(order(s$id, ut))
  pick <- function(i, col) s[[col]][i][match(ids, s$id[i])]
  r <- data.frame(id = ids, x = pick(match(ids, s$id), "x"), y = pick(match(ids, s$id), "y"),
                  n_aquifers = as.vector(table(factor(s$id, ids))), stringsAsFactors = FALSE)
  bp <- pw[ip][match(ids, s$id[ip])]
  r$best_mwth <- ifelse(is.finite(bp), bp, 0)
  r$best_mwth_aquifer <- ifelse(is.finite(bp), pick(ip, "aquifer"), NA_character_)
  bu <- ut[iu][match(ids, s$id[iu])]
  r$min_utc <- ifelse(is.finite(bu), bu, NA_real_)
  r$min_utc_aquifer <- ifelse(is.finite(bu), pick(iu, "aquifer"), NA_character_)
  mx <- function(v) {
    sp <- split(v, factor(s$id, ids))
    m <- numeric(length(sp))
    for (i in seq_along(sp)) {
      m[i] <- if (all(is.na(sp[[i]]))) { NA_real_ } else { max(sp[[i]], na.rm = TRUE) }
    }
    m
  }
  r$max_temp_c <- mx(s$temp_c)
  r$max_perm_md <- mx(s$perm_md)
  r$max_tg_mwth <- if ("tg_mwth" %in% names(s)) { mx(s$tg_mwth) } else { NA_real_ }
  if ("tg_utc" %in% names(s)) {
    tu <- ifelse(is.finite(s$tg_utc) & s$tg_utc > 0, s$tg_utc, NA)
    sp <- split(tu, factor(s$id, ids))
    m <- numeric(length(sp))
    for (i in seq_along(sp)) {
      m[i] <- if (all(is.na(sp[[i]]))) { NA_real_ } else { min(sp[[i]], na.rm = TRUE) }
    }
    r$min_tg_utc <- m
  } else {
    r$min_tg_utc <- NA_real_
  }
  r$best_depth_m <- ifelse(is.finite(bp), pick(ip, "depth"), NA_real_)
  r$best_m3h <- ifelse(is.finite(bp), pick(ip, "m3h"), NA_real_)
  rownames(r) <- NULL
  r
}

#' Sector rule sets for client selection
#'
#' Defaults follow Arts (2018): greenhouses (selection model 1), industry (per-layer thresholds,
#' demand from CO2 emissions, buffers 250 m ... 2 km) and utilities (selection model 2.0: temperature
#' above 60 degC, power above 5 MWth, cost below 100 EUR/GJ, permeability above 13 mD, area base load
#' above 5 MWth).  All numbers are editable arguments.
#' @param sector \code{"greenhouse"}, \code{"industry"}, \code{"utilities"} or \code{"custom"}.
#' @param ... any field to override (see below).
#' @return a list: \code{sector, min_temp_c, min_mwth, max_utc, min_perm_md, min_demand_mw, min_share,
#'   group_radius_m, min_group_mw, hours}.
#'   \code{min_share} is the part of the doublet a client or group must be able to take (0.25),
#'   \code{group_radius_m} the buffer radius within which neighbours may pool their demand,
#'   \code{hours} the full-load hours that turn annual MWh into MW.
#' @export
sector_rules <- function(sector = c("greenhouse", "industry", "utilities", "custom"), ...) {
  sector <- match.arg(sector)
  base <- switch(sector,
    greenhouse = list(min_temp_c = 60, min_mwth = 3, max_utc = 30, min_perm_md = 100,
                      min_demand_mw = 0, min_share = 0.25, group_radius_m = 500, hours = 4000),
    industry   = list(min_temp_c = 60, min_mwth = 5, max_utc = 30, min_perm_md = 100,
                      min_demand_mw = 1, min_share = 0.25, group_radius_m = 1000, hours = 6000),
    utilities  = list(min_temp_c = 60, min_mwth = 5, max_utc = 100, min_perm_md = 13,
                      min_demand_mw = 0, min_share = 0.25, group_radius_m = 500, hours = 6000),
    custom     = list(min_temp_c = 0, min_mwth = 0, max_utc = Inf, min_perm_md = 0,
                      min_demand_mw = 0, min_share = 0.25, group_radius_m = 0, hours = 6000))
  base$sector <- sector
  base$min_group_mw <- if (sector == "utilities") { 5 } else { 0 }
  utils::modifyList(base, list(...))
}

#' Screen a whole client portfolio
#'
#' Applies, in order, the thesis' selection steps and records for every candidate site the first criterion it
#' fails (\code{fail}) and a flag for each one, so the funnel (\code{\link{client_funnel}}) shows where
#' the portfolio is lost.
#' \enumerate{
#'   \item \strong{inside_footprint}: the site lies in at least one aquifer;
#'   \item \strong{temperature} (the client's own required supply temperature), \strong{permeability},
#'     \strong{power}, \strong{cost}: the geological thresholds on the best-of-layers summary;
#'   \item \strong{restrictions}: inside an \code{"exclude"} layer, or outside the \code{"require"} layers
#'     (see \code{\link{constraint_layer}});
#'   \item \strong{demand}: the client's own demand is at least \code{min_share} of the doublet power, or the
#'     clients of \emph{any} group within \code{group_radius_m} together reach it (\code{group_mw}).  A neighbour
#'     only counts if the temperature available at the site meets the neighbour's own \code{min_temp_c}.
#' }
#' @param clients data frame with \code{id, x, y} and \code{demand_mw} (or \code{annual_MWh}, converted with
#'   \code{hours} or \code{rules$hours}); optional \code{group}, \code{min_temp_c} (default \code{rules$min_temp_c}),
#'   \code{site} (\code{FALSE}: demand only).  \code{\link{client_table}} builds it from several layers.
#' @param geology a \code{gx_sampled} (from \code{\link{sample_aquifers}}) or an already summarised table.
#' @param rules a \code{\link{sector_rules}} list (geological thresholds and pooling rules).
#' @param zones optional \code{gx_zones} (\code{\link{exclusion_zones}}).
#' @param require_mode with several \code{"require"} layers: inside \code{"any"} or \code{"all"} of them.
#' @param licence_mode deprecated shortcut: sets the action of layers whose name starts with \code{"licen"}
#'   (\code{"exclude"}, \code{"include"} = flag, \code{"only"} = require).  Prefer \code{\link{constraint_layer}}.
#' @param neighbours deprecated: list of data frames (\code{x, y, demand_mw}) added as demand-only clients.
#' @param same_layer,power passed to \code{\link{summarise_aquifers}}.
#' @param search_grid optional \code{\link{geology_grid}}; with \code{search_radius_m} the best geology within that
#'   radius replaces the geology under the site if it is better.
#' @param search_radius_m radius for \code{search_grid} (m).
#' @return a data frame of class \code{gx_client_screen}, one row per candidate site.
#' @export
screen_clients <- function(clients, geology, rules = sector_rules("greenhouse"), zones = NULL,
                           require_mode = c("any", "all"), licence_mode = NULL, neighbours = list(),
                           same_layer = FALSE, power = c("engine", "thermogis"),
                           search_grid = NULL, search_radius_m = 0) {
  power <- match.arg(power)
  require_mode <- match.arg(require_mode)
  cl <- as.data.frame(clients)
  if (!"id" %in% names(cl)) {
    cl$id <- sprintf("C%d", seq_len(nrow(cl)))
  }
  cl$id <- as.character(cl$id)
  if (!"hours" %in% names(cl)) {
    cl$hours <- rules$hours
  }
  if (!"demand_mw" %in% names(cl)) {
    if (!"annual_MWh" %in% names(cl)) {
      stop("clients need `demand_mw` or `annual_MWh`.")
    }
    cl$demand_mw <- cl$annual_MWh / cl$hours
  }
  if (!"group" %in% names(cl)) {
    cl$group <- rules$sector
  }
  if (!"min_temp_c" %in% names(cl)) {
    cl$min_temp_c <- rules$min_temp_c
  }
  cl$min_temp_c[is.na(cl$min_temp_c)] <- rules$min_temp_c
  if (!"site" %in% names(cl)) {
    cl$site <- TRUE
  }
  for (nb in neighbours) {
    if (NROW(nb)) {
      cl <- rbind(cl[, c("id", "group", "x", "y", "demand_mw", "hours", "min_temp_c", "site")],
                data.frame(id = sprintf("nb%d", seq_len(nrow(nb))), group = "neighbours", x = nb$x, y = nb$y,
                           demand_mw = nb$demand_mw, hours = rules$hours, min_temp_c = rules$min_temp_c, site = FALSE))
    }
  }
  cl$.row <- seq_len(nrow(cl))
  g <- if (inherits(geology, "gx_sampled")) { summarise_aquifers(geology, rules, same_layer, power) } else { geology }
  g <- g[, setdiff(names(g), c("x", "y")), drop = FALSE]
  cl <- merge(cl, g, by = "id", all.x = TRUE, sort = FALSE)
  cl <- cl[order(cl$.row), ]
  cl$.row <- NULL
  cl$inside_footprint <- !is.na(cl$n_aquifers)
  cl$geology_basis <- ifelse(cl$inside_footprint, "under client", NA_character_)
  # best geology within a search radius
  if (!is.null(search_grid) && search_radius_m > 0) {
    gg <- as.data.frame(search_grid)[is.finite(search_grid$best_mwth), ]
    nn <- .best_near(cl$x, cl$y, gg$x, gg$y, gg$best_mwth, search_radius_m)
    better <- cl$site & !is.na(nn$j) & (is.na(cl$best_mwth) | nn$value > 1.05 * cl$best_mwth)
    cl$geology_dist_m <- ifelse(better, nn$dist, 0)
    j <- nn$j[better]
    for (nm in c("n_aquifers", "best_mwth", "best_mwth_aquifer", "min_utc", "min_utc_aquifer",
                 "max_temp_c", "max_perm_md", "best_depth_m", "best_m3h")) {
      if (nm %in% names(gg)) {
        cl[[nm]][better] <- gg[[nm]][j]
      }
    }
    cl$inside_footprint <- cl$inside_footprint | better
    cl$geology_basis[better] <- sprintf("best within %g m", search_radius_m)
  }
  cl$best_mwth[is.na(cl$best_mwth)] <- 0
  # criteria
  cl$ok_temperature <- cl$inside_footprint & cl$max_temp_c >= cl$min_temp_c
  cl$ok_permeability <- cl$inside_footprint & cl$max_perm_md >= rules$min_perm_md
  cl$ok_power <- cl$inside_footprint & cl$best_mwth >= rules$min_mwth
  cl$ok_cost <- cl$inside_footprint & is.finite(cl$min_utc) & cl$min_utc > 0 & cl$min_utc <= rules$max_utc
  # restrictions: any number of layers, each excluding, flagging or requiring
  cl$excluded_by <- ""
  cl$flagged_by <- ""
  cl$inside_required <- TRUE
  if (!is.null(zones)) {
    if (!is.null(licence_mode)) {
      licence_mode <- match.arg(licence_mode, c("exclude", "include", "only"))
      if (is.null(zones$action)) {
        zones$action <- stats::setNames(rep("exclude", length(zones$layers)), names(zones$layers))
      }
      lic <- grepl("^licen[cs]e", names(zones$layers))
      zones$action[lic] <- c(exclude = "exclude", include = "flag", only = "require")[[licence_mode]]
    }
    z <- apply_exclusions(cl[, c("x", "y")], zones, require_mode = require_mode)
    cl$excluded_by <- z$excluded_by
    cl$flagged_by <- z$flagged_by
    cl$inside_required <- z$inside_required
    lic <- grep("^excl_licen[cs]e", names(z), value = TRUE)
    if (length(lic)) {
      cl$in_licence <- rowSums(z[, lic, drop = FALSE]) > 0
    }
  }
  cl$restricted <- nzchar(cl$excluded_by) | !cl$inside_required
  # demand pooled over all groups within the radius
  cand <- which(cl$site)
  pool <- .pool_demand(cl, cand, rules$group_radius_m)
  out <- cl[cand, , drop = FALSE]
  out$neighbour_mw <- pool$sum
  out$neighbour_n <- pool$n
  out$group_mw <- out$demand_mw + out$neighbour_mw
  out$group_mix <- pool$mix
  out$n_groups <- pool$groups
  need <- rules$min_share * out$best_mwth
  out$carries_alone <- out$demand_mw >= need & out$demand_mw >= rules$min_demand_mw
  out$carries_group <- out$group_mw >= need & out$group_mw >= max(rules$min_group_mw, rules$min_demand_mw)
  out$ok_demand <- out$best_mwth > 0 & (out$carries_alone | out$carries_group)
  out$demand_basis <- ifelse(out$carries_alone, "alone",
                       ifelse(out$carries_group, ifelse(out$n_groups > 1, "with neighbours (mixed groups)", "with neighbours"), "no"))
  out$demand_share <- ifelse(out$best_mwth > 0, out$group_mw / out$best_mwth, NA_real_)
  # funnel
  steps <- c(inside_footprint = "inside_footprint", temperature = "ok_temperature", permeability = "ok_permeability",
             power = "ok_power", cost = "ok_cost", restrictions = "ok_restr", demand = "ok_demand")
  out$ok_restr <- !out$restricted
  out$fail <- NA_character_
  for (k in rev(seq_along(steps))) {
    out$fail[!out[[steps[k]]]] <- names(steps)[k]
  }
  out$passes <- is.na(out$fail)
  out$ok_restr <- NULL
  out$sector <- rules$sector
  out <- out[order(-out$passes, -ifelse(is.na(out$best_mwth), 0, out$best_mwth), out$min_utc), ]
  rownames(out) <- NULL
  buffer_m <- NULL
  if (!is.null(zones)) {
    buffer_m <- numeric(length(zones$layers))
    for (lyr_i in seq_along(zones$layers)) {
      lyr <- names(zones$layers)[lyr_i]
      buffer_m[lyr_i] <- if (lyr %in% names(zones$buffer_m)) { zones$buffer_m[[lyr]] } else { 0 }
    }
    names(buffer_m) <- names(zones$layers)
  }
  structure(out, class = c("gx_client_screen", "data.frame"), rules = rules,
            licence_mode = if (is.null(licence_mode)) { "per layer" } else { licence_mode },
            constraints = if (is.null(zones)) { NULL } else {
              data.frame(layer = names(zones$layers),
                         action = if (is.null(zones$action)) { "exclude" } else { unname(zones$action[names(zones$layers)]) },
                         buffer_m = buffer_m)
            },
            demand_pool = cl[, c("id", "group", "x", "y", "demand_mw", "min_temp_c", "site")])
}

#' Where the portfolio is lost
#'
#' Sequential funnel: how many clients (and how much demand) are left after each criterion, in the order
#' the thesis applied them.
#' @param x a \code{gx_client_screen}.
#' @return data frame: \code{step, clients_left, demand_mw_left, lost}.
#' @export
client_funnel <- function(x) {
  steps <- c("inside_footprint", "temperature", "permeability", "power", "cost", "restrictions", "demand")
  x <- as.data.frame(x)
  alive <- rep(TRUE, nrow(x))
  out <- data.frame(step = "all clients", clients_left = nrow(x), demand_mw_left = sum(x$demand_mw, na.rm = TRUE), lost = 0)
  for (s in steps) {
    alive <- alive & (is.na(x$fail) | match(x$fail, steps) > match(s, steps))
    out <- rbind(out, data.frame(step = s, clients_left = sum(alive), demand_mw_left = sum(x$demand_mw[alive], na.rm = TRUE),
                                 lost = out$clients_left[nrow(out)] - sum(alive)))
  }
  out
}

#' @export
print.gx_client_screen <- function(x, ...) {
  r <- attr(x, "rules")
  if (is.null(r)) {
    return(print(as.data.frame(x), ...))
  }
  cat(sprintf("BasinmodlR client screen (%s): %d clients, %d pass (%.1f MWth of demand)\n",
              r$sector, nrow(x), sum(x$passes), sum(x$demand_mw[x$passes], na.rm = TRUE)))
  print(client_funnel(x), row.names = FALSE, digits = 3)
  invisible(x)
}

#' Best geology on a grid, for the search-radius rule
#'
#' QGIS cannot sample a raster within a radius, so the thesis made a 100 m point grid and selected the best
#' point near each client.  Here the aquifer rasters are sampled at grid points (default every 250 m, the native cell
#' size of ThermoGIS) over an extent and summarised per point; hand the result to \code{\link{screen_clients}}
#' as \code{search_grid}.
#' @param folder,aquifers,crs,t_inj,... as in \code{\link{sample_aquifers}}.
#' @param extent \code{c(xmin, xmax, ymin, ymax)} in \code{crs}.
#' @param spacing_m grid spacing.
#' @return data frame of class \code{gx_geology_grid} (one row per grid point, \code{id}, \code{x}, \code{y}, summary columns).
#' @export
geology_grid <- function(folder, extent, aquifers = NULL, spacing_m = 250, crs = "EPSG:28992", t_inj = 30, ...) {
  gx <- seq(extent[1], extent[2], by = spacing_m)
  gy <- seq(extent[3], extent[4], by = spacing_m)
  g <- expand.grid(x = gx, y = gy)
  g$id <- sprintf("g%d", seq_len(nrow(g)))
  s <- sample_aquifers(g, folder, aquifers, crs = crs, t_inj = t_inj, ...)
  r <- summarise_aquifers(s)
  structure(r, class = c("gx_geology_grid", "data.frame"))
}

#' Write a client screen to a GeoPackage (QGIS-ready)
#' @param x a \code{gx_client_screen}.
#' @param file path of the \code{.gpkg}.
#' @param crs CRS of \code{x}/\code{y}.
#' @param only_passing write only the clients that pass.
#' @return the file name, invisibly.
#' @export
write_client_screen_gis <- function(x, file, crs = "EPSG:28992", only_passing = FALSE) {
  .need("sf")
  d <- as.data.frame(x)
  if (only_passing) {
    d <- d[d$passes, , drop = FALSE]
  }
  is_lst <- logical(length(d))
  for (i in seq_along(d)) {
    is_lst[i] <- is.list(d[[i]])
  }
  d <- d[, !is_lst, drop = FALSE]
  sf_d <- sf::st_as_sf(d, coords = c("x", "y"), crs = crs, remove = FALSE)
  if (file.exists(file)) {
    unlink(file)
  }
  sf::st_write(sf_d, file, layer = "clients", quiet = TRUE)
  fun <- client_funnel(x)
  sf::st_write(fun, file, layer = "funnel", quiet = TRUE)
  invisible(file)
}

#' Portfolio screening from GIS layers (the function behind the QGIS tool and the Shiny tab)
#'
#' Reads one or more client groups (any CRS, any sector), samples the ThermoGIS aquifer rasters at every
#' candidate site, applies any number of constraint layers and the thresholds, and writes a GeoPackage.
#' @param clients one \code{sf} layer or path (with \code{demand_field}), or a list of \code{\link{client_layer}}s
#'   for several groups (greenhouses, industry, utilities, ... pooled together).
#' @param folder ThermoGIS download folder (the one holding one sub-folder per aquifer; a file or an aquifer
#'   sub-folder inside it is accepted too).
#' @param demand_field,demand_unit,id_field for a single \code{clients} layer: see \code{\link{client_layer}}.
#' @param zones constraint layers: a \code{gx_zones}, a list of \code{\link{constraint_layer}}s, or a named list of
#'   \code{sf} layers or paths (only geometry is used; action from \code{zone_action}, default \code{"exclude"}).
#' @param buffer_m named buffers (m) per zone name, e.g. \code{c(induced_quakes = 1000)}.
#' @param zone_action named actions per zone name (\code{"exclude"}, \code{"flag"}, \code{"require"}).
#' @param require_mode see \code{\link{screen_clients}}.
#' @param neighbours,neighbour_demand_field deprecated: extra demand-only points (use a \code{client_layer(site = FALSE)}).
#' @param sector,... passed to \code{\link{sector_rules}} (thresholds, e.g. \code{min_mwth = 2}).
#' @param licence_mode,same_layer,power,search_radius_m,t_inj,aquifers see the other functions.
#' @param crs working CRS (metres), default RD New.
#' @param file output GeoPackage; \code{NULL} for no file.
#' @return the \code{gx_client_screen}.
#' @export
screen_clients_gis <- function(clients, folder, demand_field = NULL, demand_unit = c("MWh", "GJ", "MW", "kWh_m2"),
                               id_field = NULL, zones = list(), buffer_m = c(induced_quakes = 1000),
                               zone_action = character(), require_mode = c("any", "all"),
                               neighbours = NULL, neighbour_demand_field = NULL,
                               sector = "greenhouse", ..., licence_mode = NULL, same_layer = FALSE,
                               power = "engine", search_radius_m = 0, t_inj = 30, aquifers = NULL,
                               crs = "EPSG:28992", file = NULL) {
  .need("sf")
  demand_unit <- match.arg(demand_unit)
  require_mode <- match.arg(require_mode)
  rules <- sector_rules(sector, ...)
  rs <- resolve_thermogis_folder(folder, aquifers)
  folder <- rs$folder
  aquifers <- rs$aquifers
  # clients
  if (inherits(clients, "gx_client_layer")) {
    clients <- list(clients)
  }
  if (!(is.list(clients) && !inherits(clients, c("sf", "data.frame")))) {
    if (is.null(demand_field) || !nzchar(demand_field)) {
      stop("Give the demand field of the clients.")
    }
    clients <- list(client_layer(clients, demand_field, demand_unit, group = rules$sector, id_field = id_field,
                                 hours = rules$hours, min_temp_c = rules$min_temp_c))
  }
  if (!is.null(neighbours)) {
    clients <- c(clients, list(client_layer(neighbours, neighbour_demand_field, demand_unit, group = "neighbours",
                                          hours = rules$hours, min_temp_c = rules$min_temp_c, site = FALSE)))
  }
  tab <- client_table(clients, crs = crs)
  sites <- tab[tab$site, ]
  if (!nrow(sites)) {
    stop("No client group is marked as a possible doublet site.")
  }
  s <- sample_aquifers(sites, folder, aquifers, crs = crs, t_inj = t_inj)
  # constraints
  zl <- NULL
  if (inherits(zones, "gx_zones")) {
    zl <- zones
  } else if (length(zones)) {
    zl <- exclusion_zones(zones, crs = crs, buffer_m = buffer_m, action = zone_action)
  }
  grid <- NULL
  if (search_radius_m > 0) {
    ext <- c(range(sites$x) + c(-1, 1) * search_radius_m, range(sites$y) + c(-1, 1) * search_radius_m)
    grid <- geology_grid(folder, ext, aquifers, spacing_m = 250, crs = crs, t_inj = t_inj)
  }
  x <- screen_clients(tab, s, rules, zl, require_mode = require_mode, licence_mode = licence_mode,
                      same_layer = same_layer, power = power, search_grid = grid, search_radius_m = search_radius_m)
  attr(x, "crs") <- crs
  if (!is.null(file)) {
    write_client_screen_gis(x, file, crs = crs)
  }
  x
}

#' Find the ThermoGIS folder the user meant
#'
#' Accepts the download folder itself, any file inside it, or one aquifer's sub-folder (then only that aquifer
#' is used), with forward or back slashes and with or without a trailing separator.
#' @param folder path.
#' @param aquifers optional aquifer names.
#' @return list \code{folder}, \code{aquifers}.
#' @export
resolve_thermogis_folder <- function(folder, aquifers = NULL) {
  if (is.null(folder) || !nzchar(trimws(folder))) {
    stop("ThermoGIS folder is empty.")
  }
  f <- normalizePath(sub("[/\\\\]+$", "", trimws(gsub("^['\"]|['\"]$", "", folder))), winslash = "/", mustWork = FALSE)
  if (!file.exists(f)) {
    stop(sprintf("ThermoGIS folder not found: %s", f))
  }
  if (!dir.exists(f)) {
    f <- dirname(f)
  }
  for (k in 0:3) {
    a <- list_aquifers(f)
    if (length(a)) {
      return(list(folder = f, aquifers = aquifers))
    }
    me <- basename(f)
    up <- dirname(f)
    if (up == f) {
      break
    }
    if (me %in% list_aquifers(up)) {
      return(list(folder = up, aquifers = if (is.null(aquifers)) { me } else { aquifers }))
    }
    f <- up
  }
  stop(sprintf("No ThermoGIS aquifers (sub-folders with depth, thickness, permeability and temperature grids) found in or above %s.", folder))
}

#' HTML summary of a client screen
#' @param x a \code{gx_client_screen}.
#' @param file output \code{.html}.
#' @param top_n clients listed.
#' @return the file name, invisibly.
#' @export
render_client_screen_report <- function(x, file, top_n = 25) {
  r <- attr(x, "rules")
  f <- client_funnel(x)
  d <- as.data.frame(x)
  esc <- function(z) gsub("<", "&lt;", as.character(z))
  tbl <- function(df) {
    h <- paste0("<tr>", paste0("<th>", esc(names(df)), "</th>", collapse = ""), "</tr>")
    dm <- as.matrix(df)
    b <- character(nrow(dm))
    for (i in seq_len(nrow(dm))) {
      b[i] <- paste0("<tr>", paste0("<td>", esc(trimws(dm[i, ])), "</td>", collapse = ""), "</tr>")
    }
    paste0("<table>", h, paste(b, collapse = ""), "</table>")
  }
  fmt <- function(v, k = 2) ifelse(is.finite(v), formatC(v, format = "f", digits = k), "")
  top <- head(d[d$passes, ], top_n)
  tt <- if (nrow(top)) {
    data.frame(client = top$id, group = top$group, demand_MW = fmt(top$demand_mw),
          pooled_MW = fmt(top$group_mw), pooled_groups = top$group_mix, doublet_MWth = fmt(top$best_mwth),
          layer = top$best_mwth_aquifer, UTC_EUR_GJ = fmt(top$min_utc, 1), T_max_C = fmt(top$max_temp_c, 0),
          flags = top$flagged_by, basis = top$demand_basis)
  } else { NULL }
  pool <- attr(x, "demand_pool")
  grp <- if (!is.null(pool)) {
    gs <- unique(pool$group)
    sites_passing <- numeric(length(gs))
    for (i in seq_along(gs)) {
      sites_passing[i] <- sum(d$passes & d$group == gs[i])
    }
    if (is.character(gs)) {
      names(sites_passing) <- gs
    }
    data.frame(group = gs, clients = as.vector(table(factor(pool$group, gs))),
               possible_sites = .group_sums(pool$site, pool$group, gs),
               demand_MW = fmt(.group_sums(pool$demand_mw, pool$group, gs), 1),
               needs_degC = .group_unique(pool$min_temp_c, pool$group, gs),
               sites_passing = sites_passing)
  } else { NULL }
  cons <- attr(x, "constraints")
  html <- sprintf('<!doctype html><meta charset="utf-8"><title>BasinmodlR portfolio screen</title><style>body{font:15px/1.5 system-ui,sans-serif;max-width:64rem;margin:2rem auto;padding:0 1rem;color:#222}table{border-collapse:collapse;margin:1rem 0}td,th{border-bottom:1px solid #ddd;padding:.3rem .7rem;text-align:left}th{background:#f3f5f7}</style><h1>Portfolio screen</h1><p>%d candidate sites, <b>%d pass</b> (%.1f MW of own demand). Thresholds: power &ge; %g MWth, cost &le; %g EUR/GJ, permeability &ge; %g mD, supply temperature per client group; a site, alone or pooled with clients of any group within %g m, must take &ge; %g%% of the doublet.</p><h2>Client groups</h2>%s<h2>Constraint layers</h2>%s<h2>Where the portfolio is lost</h2>%s<h2>Sites that pass</h2>%s<p style="color:#777;font-size:13px">Power and cost from the closed-form screen calibrated on the full engine; geology is the best over all sampled aquifers (each criterion on its own layer unless "same layer" was requested). A neighbour adds its demand only if the temperature at the site meets the neighbour&#39;s own requirement.</p>',
    nrow(d), sum(d$passes), sum(d$demand_mw[d$passes], na.rm = TRUE),
    r$min_mwth, r$max_utc, r$min_perm_md, r$group_radius_m, 100 * r$min_share,
    if (is.null(grp)) { "" } else { tbl(grp) }, if (is.null(cons)) { "<p>None.</p>" } else { tbl(cons) },
    tbl(.fmt_col(f, "demand_mw_left", fmt, 1)), if (is.null(tt)) { "<p>None.</p>" } else { tbl(tt) })
  writeLines(html, file)
  invisible(file)
}

# Copy of a table with one column formatted
.fmt_col <- function(d, col, fmt, digits) {
  d[[col]] <- fmt(d[[col]], digits)
  d
}
