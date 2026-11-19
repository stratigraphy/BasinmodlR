# client_groups.R -- who could take the heat (any sector, any number of groups)
#
# A screen is not tied to one kind of client.  Any point or polygon layer can
# be a client group: greenhouses, industry, hospitals, swimming pools, housing
# blocks, a district heating network's substations.  Each group carries its own
# demand definition, full-load hours and required supply temperature; groups
# are pooled when they lie close together, so a mix of small clients can
# carry a doublet that none of them carries alone.

#' One client group
#'
#' Describes how to read clients from one layer.  Combine any number of them with
#' \code{\link{client_table}} or pass them as a list to \code{\link{screen_clients_gis}}.
#'
#' @param x \pkg{sf} layer (points, lines or polygons; the centroid is used) or a path, or a data frame with
#'   \code{x}, \code{y} in \code{crs}.
#' @param demand the demand: a field name, or one number for every feature.
#' @param demand_unit unit of \code{demand}: \code{"MWh"} (per year), \code{"GJ"} (per year), \code{"MW"}
#'   (average heat load), or \code{"kWh_m2"} (per year and m2 of the feature's area, e.g. 240 for Dutch greenhouses).
#' @param group label of the group (default: \code{sector} or the file name).
#' @param sector optional preset from \code{\link{sector_rules}} supplying \code{hours} and \code{min_temp_c}.
#' @param id_field optional field with an id; otherwise \code{<group>-1, <group>-2, ...}.
#' @param hours full-load hours per year that turn annual energy into MW (default from \code{sector}, else 6000).
#' @param min_temp_c supply temperature this group needs (degC; default from \code{sector}, else 60).
#' @param site \code{TRUE} if a doublet may be placed at these clients; \code{FALSE} for groups that only add
#'   demand to their neighbours (e.g. housing connected to a network).
#' @param filter optional R expression (as a string) selecting features, e.g. \code{"type == 'hospital'"}.
#' @param return_temp_c temperature the group returns (degC); sets the doublet's temperature drop in
#'   \code{\link{couple_potential}} (default by sector: greenhouse 30, industry 50, utilities 40, otherwise 35).
#' @param price_eur_gj what the group pays for heat (EUR/GJ; default by sector: greenhouse 10, industry 12,
#'   utilities 15, otherwise 12 -- roughly gas parity; set your own).
#' @return an object of class \code{gx_client_layer}.
#' @export
client_layer <- function(x, demand, demand_unit = c("MWh", "GJ", "MW", "kWh_m2"), group = NULL, sector = NULL,
                         id_field = NULL, hours = NULL, min_temp_c = NULL, site = TRUE, filter = NULL,
                         return_temp_c = NULL, price_eur_gj = NULL) {
  demand_unit <- match.arg(demand_unit)
  pr <- if (!is.null(sector)) { sector_rules(sector) } else { NULL }
  sd <- c(greenhouse = 30, industry = 50, utilities = 40)
  sp <- c(greenhouse = 10, industry = 12, utilities = 15)
  if (is.null(return_temp_c)) {
    return_temp_c <- if (!is.null(sector) && sector %in% names(sd)) { sd[[sector]] } else { 35 }
  }
  if (is.null(price_eur_gj)) {
    price_eur_gj <- if (!is.null(sector) && sector %in% names(sp)) { sp[[sector]] } else { 12 }
  }
  if (is.null(group)) {
    group <- if (!is.null(sector)) { sector } else if (is.character(x)) { tools::file_path_sans_ext(basename(x)) } else { "clients" }
  }
  structure(list(x = x, demand = demand, demand_unit = demand_unit, group = as.character(group),
                 id_field = id_field,
                 hours = if (!is.null(hours)) { hours } else if (!is.null(pr)) { pr$hours } else { 6000 },
                 min_temp_c = if (!is.null(min_temp_c)) { min_temp_c } else if (!is.null(pr)) { pr$min_temp_c } else { 60 },
                 site = isTRUE(site), filter = filter, return_temp_c = return_temp_c, price_eur_gj = price_eur_gj),
            class = "gx_client_layer")
}

#' All client groups in one table
#'
#' Reads each \code{\link{client_layer}}, applies its filter, turns its demand into MW, and stacks the groups.
#' @param ... \code{\link{client_layer}}s (or one list of them).
#' @param crs working CRS in metres (default RD New).
#' @return data frame \code{id, group, x, y, demand_mw, annual_MWh, hours, min_temp_c, site, return_temp_c, price_eur_gj}.
#' @export
client_table <- function(..., crs = "EPSG:28992") {
  ls <- list(...)
  if (length(ls) == 1 && is.list(ls[[1]]) && !inherits(ls[[1]], "gx_client_layer")) {
    ls <- ls[[1]]
  }
  if (!length(ls)) {
    stop("Give at least one client layer.")
  }
  one_layer <- function(L) {
    if (!inherits(L, "gx_client_layer")) {
      stop("Each client group must be a client_layer().")
    }
    x <- L$x
    if (is.character(x)) {
      .need("sf")
      x <- sf::st_read(x, quiet = TRUE)
    }
    if (!is.null(L$filter) && nzchar(L$filter)) {
      keep <- eval(parse(text = L$filter), as.data.frame(x), parent.frame())
      x <- x[!is.na(keep) & keep, ]
    }
    if (!nrow(x)) {
      return(NULL)
    }
    if (inherits(x, "sf")) {
      x <- sf::st_transform(x, crs)
      g <- sf::st_geometry(x)
      xy <- sf::st_coordinates(suppressWarnings(sf::st_point_on_surface(g)))
      area <- if (all(sf::st_geometry_type(g) %in% c("POLYGON", "MULTIPOLYGON"))) { as.numeric(sf::st_area(g)) } else { NA_real_ }
      d <- sf::st_drop_geometry(x)
    } else {
      stopifnot(all(c("x", "y") %in% names(x)))
      xy <- cbind(x$x, x$y)
      area <- if ("area_m2" %in% names(x)) { x$area_m2 } else { NA_real_ }
      d <- as.data.frame(x)
    }
    v <- if (is.numeric(L$demand)) { rep(L$demand, nrow(d)) } else {
      if (!L$demand %in% names(d)) {
        stop(sprintf("Group '%s': no field '%s' (fields: %s).", L$group, L$demand,
                                                paste(names(d), collapse = ", ")))
      }
      suppressWarnings(as.numeric(d[[L$demand]]))
    }
    mwh <- switch(L$demand_unit, MWh = v, GJ = v / 3.6, MW = v * L$hours,
                  kWh_m2 = {
                    if (all(is.na(area))) {
                      stop(sprintf("Group '%s': kWh_m2 needs polygons.", L$group))
                    }
                    v * area / 1000
                  })
    id <- if (!is.null(L$id_field) && nzchar(L$id_field) && L$id_field %in% names(d)) { as.character(d[[L$id_field]]) } else
      { sprintf("%s-%d", L$group, seq_len(nrow(d))) }
    data.frame(id = id, group = L$group, x = xy[, 1], y = xy[, 2], demand_mw = mwh / L$hours, annual_MWh = mwh,
               hours = L$hours, min_temp_c = L$min_temp_c, site = L$site,
               return_temp_c = if (is.null(L$return_temp_c)) { 35 } else { L$return_temp_c },
               price_eur_gj = if (is.null(L$price_eur_gj)) { 12 } else { L$price_eur_gj }, stringsAsFactors = FALSE)
  }
  out <- vector("list", length(ls))
  for (k in seq_along(ls)) {
    out[k] <- list(one_layer(ls[[k]]))
  }
  names(out) <- names(ls)
  out <- do.call(rbind, out)
  if (is.null(out)) {
    stop("No clients left after the filters.")
  }
  out$id <- make.unique(out$id)
  out <- out[is.finite(out$demand_mw) & out$demand_mw > 0, ]
  rownames(out) <- NULL
  out
}

#' @export
print.gx_client_layer <- function(x, ...) {
  cat(sprintf("client group '%s': demand %s [%s], %g h/yr, needs %g degC%s%s\n", x$group,
              if (is.numeric(x$demand)) { format(x$demand) } else { x$demand }, x$demand_unit, x$hours, x$min_temp_c,
              if (x$site) { "" } else { ", demand only (no doublet site)" },
              if (!is.null(x$filter)) { paste0(", filter: ", x$filter) } else { "" }))
  invisible(x)
}

# pooled demand with temperature compatibility: candidate i takes the demand of every other client within r
# whose required supply temperature does not exceed the temperature available at i
.pool_demand <- function(cl, cand, r) {
  n <- length(cand)
  res <- list(sum = numeric(n), n = integer(n), mix = character(n), groups = integer(n))
  if (r <= 0 || !n) {
    res$mix <- ifelse(cand > 0, sprintf("%s %.2f", cl$group[cand], cl$demand_mw[cand]), "")
    res$groups <- rep(1L, n)
    return(res)
  }
  nb <- .near_idx(cl$x[cand], cl$y[cand], cl$x, cl$y, r)
  for (k in seq_len(n)) {
    i <- cand[k]
    t_av <- cl$max_temp_c[i]
    j <- setdiff(nb[[k]], i)
    j <- if (is.finite(t_av)) { j[cl$min_temp_c[j] <= t_av] } else { integer() }
    res$sum[k] <- sum(cl$demand_mw[j])
    res$n[k] <- length(j)
    all_j <- c(i, j)
    by_grp <- split(cl$demand_mw[all_j], cl$group[all_j])
    s <- numeric(length(by_grp))
    for (g in seq_along(by_grp)) {
      z <- by_grp[[g]]
      s[g] <- if (length(z)) { sum(z) } else { NA_real_ }
    }
    names(s) <- names(by_grp)
    s <- sort(s, decreasing = TRUE)
    res$mix[k] <- paste(sprintf("%s %.2f", names(s), s), collapse = "; ")
    res$groups[k] <- length(s)
  }
  res
}
