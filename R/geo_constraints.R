# constraints.R -- where you may NOT drill, and who else is nearby
#
# From the client-selection models in Arts (2018): exclusion layers
# (licences, drilling-free zones, water protection, nature areas, existing
# heat networks of other operators, induced earthquakes with a 1 km radius)
# and radius statistics around clients (100 m ... 2 km) to group neighbours.
# Everything is country-agnostic: you supply the layers.

#' One constraint layer: what it is, what it does, how far it reaches
#'
#' Any polygon, line or point layer can constrain a screen.  What the layer \emph{means} is up to you; what
#' it \emph{does} is one of three actions:
#' \describe{
#'   \item{\code{"exclude"}}{a client inside the layer (after buffering) is removed: nature reserves,
#'     drinking-water protection, drilling-free zones, induced earthquakes with a 1 km radius, a competitor's licence...}
#'   \item{\code{"flag"}}{a client inside is kept but marked (\code{flagged_by}): e.g. licences of partners,
#'     existing heat networks you could connect to, areas needing an extra permit.}
#'   \item{\code{"require"}}{a client must lie inside: your own concession, a study area, a municipality.
#'     With several require layers \code{require_mode} in \code{\link{screen_clients}} says whether one
#'     (\code{"any"}, default) or all (\code{"all"}) must contain the client.}
#' }
#' @param x an \pkg{sf}/\code{sfc} layer or a path readable by \code{sf::st_read}.  Only geometry is used.
#' @param name label used in the output columns; layers with the same name are merged into one.
#' @param action \code{"exclude"}, \code{"flag"} or \code{"require"}.
#' @param buffer_m buffer (m) applied before testing; negative values shrink polygons.
#' @return an object of class \code{gx_constraint}.
#' @export
constraint_layer <- function(x, name = NULL, action = c("exclude", "flag", "require"), buffer_m = 0) {
  action <- match.arg(action)
  if (is.null(name)) {
    name <- if (is.character(x)) { tools::file_path_sans_ext(basename(x)) } else { "layer" }
  }
  structure(list(x = x, name = .safe_name(name), action = action, buffer_m = as.numeric(buffer_m)),
            class = "gx_constraint")
}

.safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_]+", "_", trimws(x))
  x <- gsub("^_+|_+$", "", x)
  ifelse(nzchar(x), x, "layer")
}

#' Constraint (exclusion) layers
#'
#' Collects any number of layers into one object for \code{\link{screen_clients}} and
#' \code{\link{screen_prospect}}.  Pass named \pkg{sf} layers (or paths) and/or
#' \code{\link{constraint_layer}} objects; nothing about the layers is hard-wired.
#' Named layers are \code{"exclude"} unless \code{action} says otherwise; layers given the same name are merged.
#'
#' @param ... named \code{sf} layers or paths (any CRS; transformed to \code{crs}), or \code{\link{constraint_layer}}s.
#' @param crs projected CRS (metres) of the prospect/client coordinates (EPSG code or \code{sf::crs}).
#' @param buffer_m named numeric vector of buffers (m) per layer name for the plain named layers;
#'   \code{c(induced_quakes = 1000)} is the thesis' rule.
#' @param action named character vector of actions per layer name for the plain named layers (default \code{"exclude"}).
#' @param clip optional \code{c(xmin, xmax, ymin, ymax)} in \code{crs}: layers are cut to this box first
#'   (much faster with national layers and a regional study).
#' @return an object of class \code{gx_zones} with \code{layers}, \code{action}, \code{buffer_m}, \code{crs}.
#' @export
exclusion_zones <- function(..., crs, buffer_m = numeric(), action = character(), clip = NULL) {
  .need("sf")
  z <- list(...)
  if (length(z) == 1 && is.list(z[[1]]) && !inherits(z[[1]], c("sf", "sfc", "gx_constraint")) && is.null(names(z))) {
    z <- z[[1]]
  }                                   # a single list of layers
  if (!length(z)) {
    stop("Give at least one layer.")
  }
  nms <- names(z)
  if (is.null(nms)) {
    nms <- rep("", length(z))
  }
  one_spec <- function(i) {
    zi <- z[[i]]
    if (inherits(zi, "gx_constraint")) {
      if (nzchar(nms[i])) {
        zi$name <- .safe_name(nms[i])
      }
      return(zi)
    }
    nm <- if (nzchar(nms[i])) { nms[i] } else if (is.character(zi)) { tools::file_path_sans_ext(basename(zi)) } else { stop("Name every layer.") }
    act <- if (nm %in% names(action)) { action[[nm]] } else { "exclude" }
    b <- if (nm %in% names(buffer_m)) { buffer_m[[nm]] } else { 0 }
    constraint_layer(zi, nm, act, b)
  }
  specs <- vector("list", length(z))
  for (i in seq_along(z)) {
    specs[i] <- list(one_spec(i))
  }
  crs <- sf::st_crs(crs)
  if (isTRUE(sf::st_is_longlat(crs))) {
    stop("`crs` must be projected (metres).")
  }
  geom <- function(s) {
    x <- if (is.character(s$x)) { sf::st_read(s$x, quiet = TRUE) } else { s$x }
    g <- sf::st_geometry(sf::st_transform(x, crs))
    g <- g[!sf::st_is_empty(g)]
    if (!is.null(clip) && length(g)) {
      bb <- sf::st_bbox(c(xmin = clip[1] - abs(s$buffer_m), xmax = clip[2] + abs(s$buffer_m),
                          ymin = clip[3] - abs(s$buffer_m), ymax = clip[4] + abs(s$buffer_m)), crs = crs)
      g <- g[lengths(sf::st_intersects(g, sf::st_as_sfc(bb))) > 0]
      if (length(g)) {
        g <- suppressWarnings(sf::st_crop(sf::st_make_valid(g), bb))
      }
    }
    if (s$buffer_m != 0) {
      g <- sf::st_buffer(g, s$buffer_m)
    }
    if (!length(g)) {
      return(sf::st_sfc(crs = crs))
    }
    sf::st_union(sf::st_make_valid(g))
  }
  spec_names <- character(length(specs))
  for (k in seq_along(specs)) {
    spec_names[k] <- specs[[k]][["name"]]
  }
  un <- unique(spec_names)
  layers <- list()
  act <- character()
  buf <- numeric()
  for (nm in un) {
    is_nm <- logical(length(specs))
    for (k in seq_along(specs)) {
      is_nm[k] <- specs[[k]]$name == nm
    }
    ss <- specs[is_nm]
    ss_act <- character(length(ss))
    for (k in seq_along(ss)) {
      ss_act[k] <- ss[[k]][["action"]]
    }
    a <- unique(ss_act)
    if (length(a) > 1) {
      stop(sprintf("Layers named '%s' have different actions.", nm))
    }
    gs <- vector("list", length(ss))
    for (k in seq_along(ss)) {
      gs[k] <- list(geom(ss[[k]]))
    }
    gs <- gs[lengths(gs) > 0]
    layers[[nm]] <- if (length(gs)) { sf::st_union(do.call(c, gs)) } else { sf::st_sfc(crs = crs) }
    act[nm] <- a
    ss_buf <- numeric(length(ss))
    for (k in seq_along(ss)) {
      ss_buf[k] <- ss[[k]][["buffer_m"]]
    }
    buf[nm] <- max(ss_buf)
  }
  structure(list(layers = layers, action = act, buffer_m = buf, crs = crs), class = "gx_zones")
}

#' @export
print.gx_zones <- function(x, ...) {
  a <- x$action
  if (is.null(a)) {
    a <- stats::setNames(rep("exclude", length(x$layers)), names(x$layers))
  }
  cat(sprintf("BasinmodlR constraint layers (%d):\n", length(x$layers)))
  for (nm in names(x$layers)) {
    cat(sprintf("  %-28s %-8s buffer %g m\n", nm, a[[nm]],
                                          if (nm %in% names(x$buffer_m)) { x$buffer_m[[nm]] } else { 0 }))
  }
  invisible(x)
}

#' Flag prospects or clients that fall in a constraint layer
#'
#' Adds one logical column per layer (\code{excl_<name>}), and \code{excluded}, \code{excluded_by}
#' (layers with action \code{"exclude"}), \code{flagged_by} (action \code{"flag"}) and
#' \code{inside_required} (inside the \code{"require"} layers, see \code{require_mode}).
#' \code{\link{screen_prospect}} skips rows with \code{excluded == TRUE}.
#' @param points data frame with \code{x}, \code{y} in the zones' CRS.
#' @param zones a \code{gx_zones}.
#' @param require_mode \code{"any"} (inside at least one require layer) or \code{"all"}.
#' @return \code{points} with extra columns.
#' @export
apply_exclusions <- function(points, zones, require_mode = c("any", "all")) {
  .need("sf")
  require_mode <- match.arg(require_mode)
  stopifnot(inherits(zones, "gx_zones"))
  act <- zones$action
  if (is.null(act)) {
    act <- stats::setNames(rep("exclude", length(zones$layers)), names(zones$layers))
  }
  pts <- sf::st_as_sf(points[, c("x", "y")], coords = c("x", "y"), crs = zones$crs)
  hit <- matrix(FALSE, nrow = nrow(points), ncol = length(zones$layers))
  for (k in seq_along(zones$layers)) {
    g <- zones$layers[[k]]
    hit[, k] <- if (!length(g)) { rep(FALSE, nrow(points)) } else { lengths(sf::st_intersects(pts, g)) > 0 }
  }
  dimnames(hit) <- list(NULL, names(zones$layers))
  if (!is.matrix(hit)) {
    hit <- matrix(hit, nrow = nrow(points), dimnames = list(NULL, names(zones$layers)))
  }
  for (nm in colnames(hit)) {
    points[[paste0("excl_", nm)]] <- hit[, nm]
  }
  lab <- function(cols) {
    if (!length(cols)) {
      return(rep("", nrow(points)))
    }
    hc <- hit[, cols, drop = FALSE]
    res <- character(nrow(hc))
    for (r in seq_len(nrow(hc))) {
      h <- hc[r, ]
      res[r] <- paste(cols[h], collapse = ", ")
    }
    res
  }
  ex <- names(act)[act == "exclude"]
  fl <- names(act)[act == "flag"]
  rq <- names(act)[act == "require"]
  points$excluded <- if (length(ex)) { rowSums(hit[, ex, drop = FALSE]) > 0 } else { FALSE }
  points$excluded_by <- lab(ex)
  points$flagged_by <- lab(fl)
  points$inside_required <- if (!length(rq)) { TRUE } else if (require_mode == "any")
    { rowSums(hit[, rq, drop = FALSE]) > 0 } else { rowSums(hit[, rq, drop = FALSE]) == length(rq) }
  points
}

#' Statistics of one set of points within a radius of another
#'
#' The thesis' buffer models: for each client, sum (or mean/max) a value of all
#' other points within 100, 200, ... 2000 m.  Use it to see whether neighbouring
#' greenhouses or industries together carry a doublet.
#' @param centres data frame with \code{x, y} (the clients or prospects).
#' @param points data frame with \code{x, y} and \code{value}.
#' @param value name of the column in \code{points} to aggregate.
#' @param radii radii (m).
#' @param fun \code{"sum"}, \code{"mean"}, \code{"max"}, \code{"min"}, \code{"median"} or \code{"count"}.
#' @param include_self if \code{FALSE}, points at distance 0 are left out.
#' @return \code{centres} with one column per radius, e.g. \code{sum_500m}.
#' @export
buffer_stats <- function(centres, points, value, radii = c(100, 250, 500, 1000, 2000),
                         fun = c("sum", "mean", "max", "min", "median", "count"),
                         include_self = TRUE) {
  fun <- match.arg(fun)
  v <- points[[value]]
  d <- sqrt(outer(centres$x, points$x, "-")^2 + outer(centres$y, points$y, "-")^2)
  f <- switch(fun, sum = function(z) sum(z), mean = mean, max = max, min = min,
              median = stats::median, count = length)
  empty <- if (fun %in% c("sum", "count")) { 0 } else { NA_real_ }
  for (r in radii) {
    col <- numeric(nrow(centres))
    for (i in seq_len(nrow(centres))) {
      sel <- d[i, ] <= r & (include_self | d[i, ] > 0)
      col[i] <- if (!any(sel)) { empty } else { f(v[sel]) }
    }
    centres[[sprintf("%s_%gm", fun, r)]] <- col
  }
  centres
}

#' Best prospect within a radius of each client
#'
#' The thesis asked whether better rock lies near a client even if not under it.
#' For every client the best prospect within \code{radius_m} (by \code{field}) is found.
#' @param clients data frame with \code{x, y}.
#' @param prospects data frame with \code{x, y, id} and \code{field}.
#' @param radius_m search radius (m).
#' @param field column used to choose.
#' @param maximise \code{TRUE} for power/NPV, \code{FALSE} for UTC/distance.
#' @return \code{clients} with \code{best_id}, \code{best_value}, \code{best_dist_m}, \code{n_in_radius}.
#' @export
best_within_radius <- function(clients, prospects, radius_m, field, maximise = TRUE) {
  d <- sqrt(outer(clients$x, prospects$x, "-")^2 + outer(clients$y, prospects$y, "-")^2)
  v <- prospects[[field]]
  one_best <- function(i) {
    sel <- which(d[i, ] <= radius_m & is.finite(v))
    if (!length(sel)) {
      return(c(NA, NA, NA, 0))
    }
    j <- sel[if (maximise) { which.max(v[sel]) } else { which.min(v[sel]) }]
    c(j, v[j], d[i, j], length(sel))
  }
  out <- matrix(NA_real_, nrow = nrow(clients), ncol = 4)
  for (i in seq_len(nrow(clients))) {
    out[i, ] <- one_best(i)
  }
  clients$best_id <- ifelse(is.na(out[, 1]), NA_character_, prospects$id[out[, 1]])
  clients$best_value <- out[, 2]
  clients$best_dist_m <- out[, 3]
  clients$n_in_radius <- out[, 4]
  clients
}

#' Does one client carry enough of the doublet?
#'
#' The thesis' rule: a single client should take at least a quarter of the
#' doublet's output, otherwise a group of clients is needed.
#' @param client_mw client heat demand (MWth).
#' @param doublet_mw doublet power (MWth).
#' @param min_share minimum share (default 0.25).
#' @return logical vector.
#' @export
client_carries_doublet <- function(client_mw, doublet_mw, min_share = 0.25) {
  client_mw >= min_share * doublet_mw
}
