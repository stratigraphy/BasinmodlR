# maps.R -- base-graphics maps and figures for network clients
# (built on the map_* helpers of the doublet engine; no sf needed)

.BLUE <- "#2166AC"
.RED <- "#B2182B"

#' Heat demand per building
#' @param client a \code{gx_client_network}.
#' @return invisibly the colour classes used.
#' @export
map_demand <- function(client) {
  b <- client$buildings
  map_canvas(b$x, b$y, main = "Estimated annual heat demand per building")
  map_streets(client$streets, col = "grey80", lwd = 0.6)
  info <- NULL
  if (!is.null(client$outlines)) {
    info <- map_buildings(client$outlines, values = stats::setNames(b$demand_MWh_yr, b$osm_id))
  } else {
    graphics::points(b$x, b$y, pch = 15, cex = 0.4, col = "#D6604D")
  }
  graphics::points(client$plant_node_xy[1], client$plant_node_xy[2], pch = 24, cex = 1.3,
                   bg = .BLUE, col = "white", lwd = 1.5)
  graphics::text(client$plant_node_xy[1], client$plant_node_xy[2], "energy centre", pos = 4,
                 offset = 0.6, cex = 0.7, col = .BLUE, font = 2)
  if (!is.null(info)) {
    map_legend(info$breaks, info$colours, "MWh/yr", "topleft")
  }
  map_scalebar()
  map_north()
  invisible(info)
}

#' Heat demand density on a grid
#' @param client a \code{gx_client_network}.
#' @param cell cell size (m).
#' @export
map_demand_density <- function(client, cell = 100) {
  b <- client$buildings
  dens <- rasterise_sum(b$x, b$y, b$demand_MWh_yr, cell = cell)
  map_canvas(b$x, b$y, main = sprintf("Heat demand density (MWh/yr per %.0f m cell)", cell))
  pal <- grDevices::hcl.colors(32, "YlOrRd", rev = TRUE)
  graphics::image(dens$xs, dens$ys, dens$z, col = pal, add = TRUE, useRaster = TRUE)
  map_streets(client$streets, col = "grey30", lwd = 0.45)
  graphics::points(client$plant_node_xy[1], client$plant_node_xy[2], pch = 24, cex = 1.3,
                   bg = .BLUE, col = "white", lwd = 1.5)
  map_legend(seq(0, max(dens$z), length.out = 7), grDevices::hcl.colors(6, "YlOrRd", rev = TRUE),
             "MWh/cell/yr", "topleft")
  map_scalebar()
  map_north()
  invisible(dens)
}

#' The routed distribution network
#' @param client a \code{gx_client_network}.
#' @param network optional alternative \code{gd_network} (default: the client's own).
#' @param clients optional alternative clients table for the dots.
#' @param main title.
#' @export
map_distribution <- function(client, network = client$network, clients = client$clients, main = NULL) {
  b <- client$buildings
  if (is.null(main)) {
    main <- sprintf("Routed network: %.1f km of main, DN%d to DN%d", network$trench_m / 1000,
                  min(network$edges$dn_mm), max(network$edges$dn_mm))
  }
  map_canvas(b$x, b$y, main = main)
  if (!is.null(client$outlines)) {
    map_buildings(client$outlines, border = NA, default_col = "grey86")
  }
  map_streets(client$streets, col = "grey78", lwd = 0.5)
  map_network(network$edges)
  graphics::points(clients$x[network$reached], clients$y[network$reached], pch = 16, cex = 0.3, col = .BLUE)
  graphics::points(client$plant_node_xy[1], client$plant_node_xy[2], pch = 24, cex = 1.4,
                   bg = .BLUE, col = "white", lwd = 1.5)
  graphics::legend("topleft", bty = "n", cex = 0.72,
                   legend = c("main (width ~ DN)", "connected client", "energy centre"),
                   lwd = c(3, NA, NA), pch = c(NA, 16, 24), pt.cex = c(NA, 0.6, 1.1),
                   col = c(.RED, .BLUE, "black"), pt.bg = c(NA, NA, .BLUE))
  map_scalebar()
  map_north()
  invisible(NULL)
}

#' Two connection strategies side by side: everything in reach vs density-pruned
#' @param client a \code{gx_client_network}.
#' @return a data frame comparing the two strategies (invisibly), after plotting.
#' @export
plot_connection_strategies <- function(client) {
  mk <- function(cl) {
    cl$peak_kW <- client_peak_load(cl$demand_contracted_MWh_yr, client$individual_flh)
    design_network(client$streets, cl, cl$peak_kW, client$plant_xy,
                   delta_t = client$surface$delta_t, dn_series = client$dn, cost_a = client$cost_a,
                   cost_b = client$cost_b, service_cost_per_m = client$service_cost_per_m,
                   v_max = 2.5, r_max = 150)
  }
  sc <- list(`A: all buildings in reach` = client$candidates, `B: pruned by linear heat density` = client$clients)
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar))
  graphics::par(mfrow = c(1, 2))
  sc_names <- names(sc)
  tab <- vector("list", length(sc_names))
  for (i in seq_along(sc_names)) {
    nm <- sc_names[i]
    cl <- sc[[nm]]
    cl$peak_kW <- client_peak_load(cl$demand_contracted_MWh_yr, client$individual_flh)
    net <- mk(cl)
    dem <- sum(cl$demand_contracted_MWh_yr)
    map_distribution(client, net, cl, main = nm)
    graphics::mtext(sprintf("%d clients, %.1f km main, %.2f MWh/(m yr)", net$n_reached,
                            net$trench_m / 1000, dem / net$trench_m), side = 1, line = 0.6, cex = 0.8)
    tab[[i]] <- data.frame(strategy = nm, clients = net$n_reached, demand_MWh = round(dem),
                           mains_km = round(net$trench_m / 1000, 2), service_km = round(net$service_m / 1000, 2),
                           lhd = round(dem / net$trench_m, 2), network_M = round(net$cost_total / 1e6, 2),
                           per_MWh_yr = round(net$cost_total / dem))
  }
  invisible(do.call(rbind, tab))
}

#' Prospects, the town and the transmission mains of the best prospects
#'
#' @param screen a ranked \code{gx_screen} with a network client.
#' @param top_n number of best prospects whose routed transmission main is drawn.
#' @param field result column used for colour (default \code{"npv_total"}).
#' @export
map_prospects <- function(screen, top_n = 3, field = "npv_total") {
  cl <- screen$client
  r <- screen$results
  ok <- r[r$status == "ok", ]
  xr <- range(c(r$x, cl$streets$x))
  yr <- range(c(r$y, cl$streets$y))
  yr[2] <- yr[2] + 0.22 * diff(yr)   # head-room so the legend never covers prospects
  map_canvas(xlim = xr, ylim = yr, main = "Prospects, town and transmission routes")
  map_streets(cl$streets, col = "grey70", lwd = 0.5)
  map_network(cl$network$edges, lwd_range = c(0.8, 2.4))
  v <- ok[[field]]
  pal <- grDevices::hcl.colors(100, "RdYlGn")
  col <- pal[pmax(1, pmin(100, 1 + round(99 * (v - min(v)) / max(1e-9, diff(range(v))))))]
  bad <- r[r$status != "ok", ]
  if (nrow(bad)) {
    graphics::points(bad$x, bad$y, pch = 4, col = "grey55", cex = 0.9)
  }
  top <- head(ok[order(ok$rank), ], top_n)
  for (i in seq_len(nrow(top))) {
    rt <- transmission_route(cl, top$x[i], top$y[i])$segments
    graphics::segments(rt$x0, rt$y0, rt$x1, rt$y1, col = .BLUE, lwd = 2.2, lend = 1)
  }
  graphics::points(ok$x, ok$y, pch = 21, bg = col, col = "grey20", cex = 1.7)
  graphics::text(top$x, top$y, labels = top$rank, cex = 0.7, font = 2)
  graphics::points(cl$plant_node_xy[1], cl$plant_node_xy[2], pch = 24, cex = 1.6, bg = .BLUE, col = "white")
  graphics::legend("topleft", bty = "n", cex = 0.72, ncol = 2,
                   legend = c(sprintf("prospect, coloured by %s", switch(field, npv_total = "NPV (green = better)", utc_per_gj = "break-even price", field)), "rank (best three)",
                              "transmission main", "evaluation failed", "energy centre"),
                   pch = c(21, NA, NA, 4, 24), pt.bg = c("#91CF60", NA, NA, NA, .BLUE),
                   lwd = c(NA, NA, 2.2, NA, NA), col = c("grey20", NA, .BLUE, "grey55", "black"))
  map_scalebar()
  map_north()
  invisible(NULL)
}

#' Load-duration curve with the geothermal contribution
#' @param coupled a \code{gd_coupled} (from a network screen's details).
#' @export
plot_load_duration <- function(coupled) {
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar))
  graphics::par(mar = c(4.2, 4.4, 2.6, 1.2))
  ord <- order(-coupled$hourly$plant_kW)
  ldc <- coupled$hourly$plant_kW[ord] / 1000
  geo <- coupled$hourly$geo_kW[ord] / 1000
  graphics::plot(seq_along(ldc), ldc, type = "n", xlab = "hours per year exceeded", ylab = "load (MW)",
                 main = "Load duration curve and geothermal coverage")
  graphics::polygon(c(1, seq_along(ldc), length(ldc)), c(0, ldc, 0), col = "grey88", border = NA)
  graphics::polygon(c(1, seq_along(geo), length(geo)), c(0, geo, 0), col = "#E8903A", border = NA)
  graphics::lines(seq_along(ldc), ldc, lwd = 1.6)
  graphics::abline(h = coupled$geo_capacity_kW / 1000, lty = 2, col = .RED)
  graphics::legend("topright", bty = "n", cex = 0.85,
                   legend = c(sprintf("geothermal: %.0f%% of annual heat", 100 * coupled$geothermal_share),
                              "peak boiler", sprintf("geothermal capacity %.2f MW", coupled$geo_capacity_kW / 1000)),
                   fill = c("#E8903A", "grey88", NA), border = NA, lty = c(NA, NA, 2), col = c(NA, NA, .RED))
}

#' Capital cost by group and item
#' @param capex a \code{gd_capex}.
#' @export
plot_capex <- function(capex) {
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar))
  graphics::par(mar = c(4.2, 9.5, 2.6, 1.2))
  graphics::barplot(sort(capex$by_group) / 1e6, horiz = TRUE, las = 1, col = "#4C78A8", border = NA,
                    xlab = "million", main = sprintf("Capital cost build-up, total %.1f million", capex$total / 1e6))
}

#' Return-temperature trade-off for one prospect of a network client
#'
#' The coupled scan of the doublet engine: for each network return
#' temperature the doublet is re-solved and the distribution network is
#' re-sized, so both effects (more geothermal power, smaller pipes) are seen.
#'
#' @param screen a \code{gx_screen} with a network client.
#' @param id prospect id (default: the best-ranked).
#' @param t_return_range return temperatures to test (degC).
#' @return a data frame, one row per return temperature.
#' @export
scan_client_return_temp <- function(screen, id = NULL, t_return_range = seq(30, 65, by = 5)) {
  cl <- screen$client
  if (cl$type != "network") {
    stop("Only for network clients.")
  }
  r <- screen$results
  if (is.null(id)) {
    id <- r$id[which(r$status == "ok")[1]]
  }
  d <- screen$details[[id]]$result$doublet
  nf <- function(dt) design_network(cl$streets, cl$clients, cl$clients$peak_kW, cl$plant_xy,
                                    delta_t = dt, dn_series = cl$dn, cost_a = cl$cost_a, cost_b = cl$cost_b,
                                    service_cost_per_m = cl$service_cost_per_m, v_max = 2.5, r_max = 150)
  scan_return_temp(d, cl$surface, cl$load, t_return_range, nf)
}

#' Plot the return-temperature trade-off
#' @param scan output of \code{\link{scan_client_return_temp}}.
#' @export
plot_return_scan <- function(scan) {
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar))
  graphics::par(mar = c(4.2, 4.4, 2.8, 4.8))
  graphics::plot(scan$t_return, scan$doublet_MW, type = "b", pch = 16, col = .RED, lwd = 2,
                 xlab = "network return temperature (degC)", ylab = "doublet thermal power (MW)",
                 main = "The coupled trade-off: return temperature")
  graphics::par(new = TRUE)
  graphics::plot(scan$t_return, scan$network_cost / 1e6, type = "b", pch = 17, col = .BLUE, lwd = 2,
                 axes = FALSE, xlab = "", ylab = "")
  graphics::axis(4, col = .BLUE, col.axis = .BLUE)
  graphics::mtext("network capital cost (million)", side = 4, line = 3, col = .BLUE, cex = 0.95)
  graphics::legend("bottomleft", bty = "n", cex = 0.85, inset = 0.02,
                   legend = c("doublet power (left axis)", "network cost (right axis)"),
                   col = c(.RED, .BLUE), pch = c(16, 17), lwd = 2)
}
