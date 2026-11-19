#' Identify heat-demand clusters (candidate clients / energy-centre sites)
#'
#' When there is no client yet, this finds where one could be. The building
#' stock (with demand) is summed onto a grid; cells are ranked by demand
#' density and merged into clusters of contiguous dense cells. Each cluster
#' reports its total demand, number of buildings, the largest single
#' consumer (anchor load) and a demand-weighted centroid, which is a sensible
#' energy-centre location to hand to \code{\link{client_heat_network}}.
#'
#' @param buildings a building table with \code{x, y, demand_MWh_yr}.
#' @param cell grid cell size (m).
#' @param min_density_MWh_ha minimum cell density, in MWh/yr per hectare, for a
#'   cell to belong to a cluster.
#' @param min_demand_MWh minimum cluster demand to report.
#' @return a data frame of clusters, densest first: \code{cluster, x, y,
#'   n_buildings, demand_MWh, anchor_MWh, area_ha, density_MWh_ha}.
#' @export
find_heat_clusters <- function(buildings, cell = 100, min_density_MWh_ha, min_demand_MWh = 0) {
  r <- rasterise_sum(buildings$x, buildings$y, buildings$demand_MWh_yr, cell = cell)
  ha <- (cell / 100)^2
  dens <- r$z / ha
  hot <- which(dens >= min_density_MWh_ha, arr.ind = TRUE)
  if (!nrow(hot)) {
    return(data.frame())
  }
  # connected components on the 8-neighbourhood
  lab <- matrix(0L, r$nx, r$ny)
  lab[hot] <- NA
  k <- 0L
  for (i in seq_len(nrow(hot))) {
    a <- hot[i, 1]
    b <- hot[i, 2]
    if (!is.na(lab[a, b])) {
      next
    }
    k <- k + 1L
    stack <- list(c(a, b))
    lab[a, b] <- k
    while (length(stack)) {
      p <- stack[[length(stack)]]
      stack[[length(stack)]] <- NULL
      for (da in -1:1) {
        for (db in -1:1) {
          q <- p + c(da, db)
          if (q[1] < 1 || q[2] < 1 || q[1] > r$nx || q[2] > r$ny) {
            next
          }
          if (is.na(lab[q[1], q[2]])) {
            lab[q[1], q[2]] <- k
            stack[[length(stack) + 1]] <- q
          }
        }
      }
    }
  }
  ix <- pmin(r$nx, pmax(1L, as.integer((buildings$x - r$x0) %/% cell) + 1L))
  iy <- pmin(r$ny, pmax(1L, as.integer((buildings$y - r$y0) %/% cell) + 1L))
  bl <- lab[cbind(ix, iy)]
  out <- vector("list", k)
  for (c in seq_len(k)) {
    m <- which(bl == c)
    if (!length(m)) {
      out[c] <- list(NULL)
      next
    }
    w <- buildings$demand_MWh_yr[m]
    cells <- sum(lab == c, na.rm = TRUE)
    out[[c]] <- data.frame(cluster = c, x = sum(buildings$x[m] * w) / sum(w), y = sum(buildings$y[m] * w) / sum(w),
                           n_buildings = length(m), demand_MWh = sum(w), anchor_MWh = max(w),
                           area_ha = cells * ha, density_MWh_ha = sum(w) / (cells * ha))
  }
  out <- do.call(rbind, out)
  out <- out[out$demand_MWh >= min_demand_MWh, , drop = FALSE]
  out <- out[order(-out$density_MWh_ha), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Largest individual heat consumers
#' @param buildings building table with \code{demand_MWh_yr}.
#' @param n how many to return.
#' @return the \code{n} largest consumers (anchor-load candidates).
#' @export
anchor_loads <- function(buildings, n = 20) {
  b <- buildings[order(-buildings$demand_MWh_yr), , drop = FALSE]
  head(b[, intersect(c("osm_id", "name", "class", "building", "x", "y", "footprint_m2", "demand_MWh_yr"), names(b))], n)
}
