# 09-network.R -- street-graph routing, pipe sizing and network losses
#
# The routing tool. Takes a street centreline layer and a set of clients,
# and returns the trench route, its total length, the nominal diameter of
# every section and the resulting heat loss, pumping power and cost.
#
# Method: the network is a tree rooted at the plant. Routes follow streets,
# because that is where a trench can actually be dug. The tree is the union
# of the shortest paths from the plant to every connected client -- the
# shortest-path heuristic for the Steiner tree problem, which is standard
# practice in district-heating planning and is within a few percent of
# optimal on street graphs. Diameters are then sized from the diversified
# peak load carried by each section.
#
# Base R only: a binary-heap Dijkstra is implemented here rather than
# depending on igraph.

#' Build a routable graph from street centrelines
#'
#' Vertices are snapped onto a grid of \code{snap_tolerance} metres so that
#' ways sharing a junction share a node, then long edges are subdivided so
#' that no edge exceeds \code{max_edge_length}. Subdivision matters: clients
#' are snapped to the nearest node, so dense nodes mean short, realistic
#' service connections.
#'
#' @param streets data frame from \code{\link{read_osm_streets}} with
#'   \code{osm_id}, \code{seq}, \code{x}, \code{y}.
#' @param snap_tolerance grid size for welding coincident vertices (m).
#' @param max_edge_length edges longer than this are subdivided (m).
#' @return an object of class \code{gd_graph}: \code{nodes} (id, x, y),
#'   \code{edges} (from, to, length_m, highway) and a CSR adjacency index.
#' @export
build_street_graph <- function(streets, snap_tolerance = 1,
                               max_edge_length = 25) {
  stopifnot(all(c("osm_id", "seq", "x", "y") %in% names(streets)))
  s <- streets[order(streets$osm_id, streets$seq), , drop = FALSE]

  # Raw edges between consecutive vertices of the same way
  same <- s$osm_id[-1] == s$osm_id[-nrow(s)]
  x0 <- s$x[-nrow(s)][same]
  y0 <- s$y[-nrow(s)][same]
  x1 <- s$x[-1][same]
  y1 <- s$y[-1][same]
  hw <- if (is.null(s$highway)) { rep("", sum(same)) } else { s$highway[-1][same] }

  # Subdivide long edges
  len <- sqrt((x1 - x0)^2 + (y1 - y0)^2)
  nsub <- pmax(1L, ceiling(len / max_edge_length))
  if (any(nsub > 1)) {
    ex0 <- ey0 <- ex1 <- ey1 <- numeric(sum(nsub))
    ehw <- character(sum(nsub))
    k <- 1L
    for (i in seq_along(len)) {
      m <- nsub[i]
      t0 <- (seq_len(m) - 1) / m
      t1 <- seq_len(m) / m
      idx <- k:(k + m - 1L)
      ex0[idx] <- x0[i] + (x1[i] - x0[i]) * t0
      ey0[idx] <- y0[i] + (y1[i] - y0[i]) * t0
      ex1[idx] <- x0[i] + (x1[i] - x0[i]) * t1
      ey1[idx] <- y0[i] + (y1[i] - y0[i]) * t1
      ehw[idx] <- hw[i]
      k <- k + m
    }
    x0 <- ex0
    y0 <- ey0
    x1 <- ex1
    y1 <- ey1
    hw <- ehw
  }

  # Weld coincident vertices onto a snapping grid
  key <- function(x, y) paste(round(x / snap_tolerance),
                              round(y / snap_tolerance), sep = "_")
  kk <- c(key(x0, y0), key(x1, y1))
  uk <- unique(kk)
  id <- match(kk, uk)
  nn <- length(uk)
  allx <- c(x0, x1)
  ally <- c(y0, y1)
  nodes <- data.frame(id = seq_len(nn),
                      x = as.numeric(.group_stat(allx, id, mean)[as.character(seq_len(nn))]),
                      y = as.numeric(.group_stat(ally, id, mean)[as.character(seq_len(nn))]))

  ne <- length(x0)
  from <- id[seq_len(ne)]
  to <- id[ne + seq_len(ne)]
  keep <- from != to
  from <- from[keep]
  to <- to[keep]
  hw <- hw[keep]
  length_m <- sqrt((nodes$x[to] - nodes$x[from])^2 +
                   (nodes$y[to] - nodes$y[from])^2)

  # Drop duplicate edges, keeping the shortest
  ek <- paste(pmin(from, to), pmax(from, to), sep = "_")
  o <- order(ek, length_m)
  from <- from[o]
  to <- to[o]
  hw <- hw[o]
  length_m <- length_m[o]
  ek <- ek[o]
  first <- !duplicated(ek)
  edges <- data.frame(from = from[first], to = to[first],
                      length_m = length_m[first], highway = hw[first],
                      stringsAsFactors = FALSE)

  g <- structure(list(nodes = nodes, edges = edges), class = "gd_graph")
  .graph_index(g)
}

# Build a compressed adjacency index (both directions) for fast traversal.
.graph_index <- function(g) {
  nn <- nrow(g$nodes)
  u <- c(g$edges$from, g$edges$to)
  v <- c(g$edges$to,   g$edges$from)
  w <- rep(g$edges$length_m, 2)
  e <- rep(seq_len(nrow(g$edges)), 2)
  o <- order(u)
  u <- u[o]
  v <- v[o]
  w <- w[o]
  e <- e[o]
  cnt <- tabulate(u, nbins = nn)
  g$adj <- list(start = c(0L, cumsum(cnt)), to = v, w = w, edge = e)
  g
}

#' @export
print.gd_graph <- function(x, ...) {
  cat(sprintf("<gd_graph> %d nodes, %d edges, %.2f km of street\n",
              nrow(x$nodes), nrow(x$edges), sum(x$edges$length_m) / 1000))
  invisible(x)
}

#' Keep only the largest connected component of a graph
#'
#' OSM extracts clipped to a bounding box always contain stubs and islands.
#' Routing on a disconnected graph silently drops clients, so this is run by
#' default inside \code{\link{design_network}}.
#'
#' @param g a \code{gd_graph}.
#' @return the subgraph of the largest component, renumbered.
#' @export
graph_largest_component <- function(g) {
  nn <- nrow(g$nodes)
  comp <- integer(nn)
  cur <- 0L
  for (s in seq_len(nn)) {
    if (comp[s]) {
      next
    }
    cur <- cur + 1L
    stack <- s
    comp[s] <- cur
    while (length(stack)) {
      v <- stack[length(stack)]
      stack <- stack[-length(stack)]
      rng <- (g$adj$start[v] + 1L):g$adj$start[v + 1L]
      if (g$adj$start[v + 1L] > g$adj$start[v]) {
        nb <- g$adj$to[rng]
        nb <- nb[comp[nb] == 0L]
        if (length(nb)) {
          comp[nb] <- cur
          stack <- c(stack, nb)
        }
      }
    }
  }
  big <- which.max(tabulate(comp))
  keepn <- which(comp == big)
  remap <- integer(nn)
  remap[keepn] <- seq_along(keepn)
  e <- g$edges[comp[g$edges$from] == big & comp[g$edges$to] == big, , drop = FALSE]
  e$from <- remap[e$from]
  e$to <- remap[e$to]
  out <- structure(list(nodes = data.frame(id = seq_along(keepn),
                                           x = g$nodes$x[keepn],
                                           y = g$nodes$y[keepn]),
                        edges = e), class = "gd_graph")
  .graph_index(out)
}

#' Snap points to their nearest graph node
#'
#' @param x,y point coordinates (m).
#' @param g a \code{gd_graph}.
#' @param cell spatial-hash cell size (m) used to avoid an all-pairs search.
#' @return a data frame with \code{node} and \code{service_m}, the
#'   straight-line distance from the point to that node -- the service pipe
#'   from the street main into the building.
#' @export
snap_to_graph <- function(x, y, g, cell = 60) {
  nx <- g$nodes$x
  ny <- g$nodes$y
  gx <- floor(nx / cell)
  gy <- floor(ny / cell)
  key <- paste(gx, gy, sep = "_")
  buckets <- split(seq_along(nx), key)

  node <- integer(length(x))
  dist <- numeric(length(x))
  for (i in seq_along(x)) {
    cx <- floor(x[i] / cell)
    cy <- floor(y[i] / cell)
    cand <- integer(0)
    r <- 0L
    while (!length(cand) && r <= 6L) {
      ks <- as.vector(outer((cx - r):(cx + r), (cy - r):(cy + r),
                            function(a, b) paste(a, b, sep = "_")))
      cand <- unlist(buckets[intersect(ks, names(buckets))], use.names = FALSE)
      r <- r + 1L
    }
    if (!length(cand)) {
      cand <- seq_along(nx)
    }
    d <- sqrt((nx[cand] - x[i])^2 + (ny[cand] - y[i])^2)
    j <- which.min(d)
    node[i] <- cand[j]
    dist[i] <- d[j]
  }
  data.frame(node = node, service_m = dist)
}

#' Shortest paths from one node (Dijkstra, binary heap)
#'
#' @param g a \code{gd_graph}.
#' @param source source node id.
#' @return a list with \code{dist} (m) and \code{prev} (predecessor node) and
#'   \code{prev_edge} (edge used), both \code{NA} for unreachable nodes.
#' @export
dijkstra <- function(g, source) {
  nn <- nrow(g$nodes)
  if (length(source) != 1L || is.na(source) || source < 1 || source > nn) {
    stop("`source` must be a single valid node id in 1:", nn)
  }
  dist <- rep(Inf, nn)
  prev <- rep(NA_integer_, nn)
  pedge <- rep(NA_integer_, nn)
  done <- logical(nn)
  dist[source] <- 0

  # binary min-heap over (key, node)
  hk <- numeric(nn + 1L)
  hv <- integer(nn + 1L)
  hn <- 0L
  push <- function(k, v) {
    hn <<- hn + 1L
    if (hn > length(hk)) {
      hk <<- c(hk, numeric(length(hk)))
      hv <<- c(hv, integer(length(hv)))
    }
    i <- hn
    hk[i] <<- k
    hv[i] <<- v
    while (i > 1L) {
      p <- i %/% 2L
      if (hk[p] <= hk[i]) {
        break
      }
      tk <- hk[p]
      hk[p] <<- hk[i]
      hk[i] <<- tk
      tv <- hv[p]
      hv[p] <<- hv[i]
      hv[i] <<- tv
      i <- p
    }
  }
  pop <- function() {
    top <- hv[1L]
    hk[1L] <<- hk[hn]
    hv[1L] <<- hv[hn]
    hn <<- hn - 1L
    i <- 1L
    repeat {
      l <- 2L * i
      r <- l + 1L
      m <- i
      if (l <= hn && hk[l] < hk[m]) {
        m <- l
      }
      if (r <= hn && hk[r] < hk[m]) {
        m <- r
      }
      if (m == i) {
        break
      }
      tk <- hk[m]
      hk[m] <<- hk[i]
      hk[i] <<- tk
      tv <- hv[m]
      hv[m] <<- hv[i]
      hv[i] <<- tv
      i <- m
    }
    top
  }

  push(0, source)
  st <- g$adj$start
  while (hn > 0L) {
    u <- pop()
    if (done[u]) {
      next
    }
    done[u] <- TRUE
    if (st[u + 1L] > st[u]) {
      rng <- (st[u] + 1L):st[u + 1L]
      for (k in rng) {
        v <- g$adj$to[k]
        if (done[v]) {
          next
        }
        nd <- dist[u] + g$adj$w[k]
        if (nd < dist[v]) {
          dist[v] <- nd
          prev[v] <- u
          pedge[v] <- g$adj$edge[k]
          push(nd, v)
        }
      }
    }
  }
  list(dist = dist, prev = prev, prev_edge = pedge)
}

#' Route a network tree from the plant to a set of clients
#'
#' Union of the shortest paths from \code{plant_node} to each client node.
#' Returns the edges used, the trench length, and the peak load carried by
#' each edge after accumulating client loads up the tree.
#'
#' @param g a \code{gd_graph}.
#' @param plant_node node id of the energy centre.
#' @param client_nodes node ids of the connected clients (repeats allowed).
#' @param client_load_kW peak load of each client (kW), same length.
#' @return a list with \code{edges} (the routed sections with
#'   \code{load_kW} and endpoint coordinates), \code{trench_m},
#'   \code{reached} (logical per client) and the Dijkstra solution.
#' @export
route_network <- function(g, plant_node, client_nodes, client_load_kW) {
  stopifnot(length(client_nodes) == length(client_load_kW))
  sp <- dijkstra(g, plant_node)
  reached <- is.finite(sp$dist[client_nodes])

  ne <- nrow(g$edges)
  load <- numeric(ne)
  n_down <- integer(ne)
  used <- logical(ne)

  for (i in which(reached)) {
    v <- client_nodes[i]
    l <- client_load_kW[i]
    while (!is.na(sp$prev[v])) {
      e <- sp$prev_edge[v]
      used[e] <- TRUE
      load[e] <- load[e] + l
      n_down[e] <- n_down[e] + 1L
      v <- sp$prev[v]
    }
  }

  ed <- g$edges[used, , drop = FALSE]
  ed$load_kW <- load[used]
  ed$n_clients <- n_down[used]       # clients supplied THROUGH this section
  ed$x0 <- g$nodes$x[ed$from]
  ed$y0 <- g$nodes$y[ed$from]
  ed$x1 <- g$nodes$x[ed$to]
  ed$y1 <- g$nodes$y[ed$to]

  list(edges = ed, trench_m = sum(ed$length_m),
       reached = reached, paths = sp, plant_node = plant_node)
}

#' Prune a network to a minimum linear heat density
#'
#' The client-screening tool that actually works. Filtering buildings by
#' their own demand, or by a radius, ignores the thing that decides viability:
#' how much pipe has to be laid to reach them. A cul-de-sac of six bungalows
#' 400 m off the main route kills a scheme's economics however reasonable
#' each individual building looks.
#'
#' This walks the routed tree once, from the leaves inward. At each branch
#' it divides the heat delivered through that branch by the trench length of
#' everything retained downstream of it, and cuts the branch if that falls
#' below the threshold. Because sub-branches are judged first, a dense
#' district is never dropped merely because a marginal spur hangs off the
#' same feeder: the spur is cut, and the feeder is then judged on what remains.
#'
#' @param g a \code{gd_graph}.
#' @param plant_node node id of the energy centre.
#' @param client_nodes node id of each candidate client.
#' @param client_demand_MWh annual demand of each candidate (MWh/yr).
#' @param threshold minimum linear heat density, MWh per metre per year.
#'   Around 1.5 is a common screening value in central Europe; it depends
#'   entirely on local trench cost and heat price, so there is no default.
#' @param max_iter safety limit on pruning passes.
#' @return a list with \code{keep} (logical, per client), the number of
#'   \code{passes} used, and the resulting \code{lhd}.
#' @examples
#' \dontrun{
#'   pr <- prune_network_by_density(g, plant, nodes, demand, threshold = 1.5)
#'   clients <- clients[pr$keep, ]
#' }
#' @export
prune_network_by_density <- function(g, plant_node, client_nodes,
                                     client_demand_MWh, threshold,
                                     max_iter = 40) {
  # One bottom-up pass (deepest nodes first). Each branch is judged only
  # AFTER its own marginal sub-branches have been removed, so a branch is
  # kept if what survives beneath it pays for the pipe to reach it.
  #
  # The first version compared every node's FULL subtree to the threshold
  # in the same pass. A node next to the plant, whose subtree still held all
  # the marginal branches not yet removed, could then fall just below the
  # threshold and be cut -- dropping the dense districts behind it too. At
  # high thresholds the whole network collapsed to a handful of clients.
  sp <- dijkstra(g, plant_node)
  reach <- is.finite(sp$dist[client_nodes])
  keep <- reach
  idx <- which(reach)
  if (!length(idx)) {
    return(list(keep = keep, passes = 0L, trench_m = 0, lhd = NA_real_))
  }

  nn <- nrow(g$nodes)
  on_tree <- logical(nn)
  for (i in idx) {
    v <- client_nodes[i]
    while (!on_tree[v]) {
      on_tree[v] <- TRUE
      if (is.na(sp$prev[v])) {
        break
      }
      v <- sp$prev[v]
    }
  }
  tn <- which(on_tree)

  acc_d <- numeric(nn)
  agg <- .group_stat(client_demand_MWh[idx], client_nodes[idx], sum)
  acc_d[as.integer(names(agg))] <- as.numeric(agg)
  acc_l <- numeric(nn)
  cut <- logical(nn)

  for (v in tn[order(sp$dist[tn], decreasing = TRUE)]) {
    p <- sp$prev[v]
    if (is.na(p)) {
      next
    }                      # the plant itself is never cut
    l <- acc_l[v] + g$edges$length_m[sp$prev_edge[v]]
    if (acc_d[v] / l >= threshold) {
      acc_d[p] <- acc_d[p] + acc_d[v]
      acc_l[p] <- acc_l[p] + l
    } else {
      cut[v] <- TRUE
    }
  }

  for (i in idx) {
    v <- client_nodes[i]
    repeat {
      if (cut[v]) {
        keep[i] <- FALSE
        break
      }
      if (is.na(sp$prev[v])) {
        break
      }
      v <- sp$prev[v]
    }
  }

  tr <- if (any(keep)) {
    route_network(g, plant_node, client_nodes[keep], rep(1, sum(keep)))$trench_m
  } else { 0 }
  list(keep = keep, passes = 1L, trench_m = tr,
       lhd = if (tr > 0) { sum(client_demand_MWh[keep]) / tr } else { NA_real_ })
}

#' A standard nominal-diameter series for pre-insulated steel pipe
#'
#' Nominal diameters and the corresponding steel inner diameters of the
#' bonded pre-insulated twin and single pipes used across the European
#' district-heating industry (EN 253 family). This is an industry standard,
#' not a national policy choice, which is why a ready-made table is offered
#' here when nothing else in this package carries defaults. Supply your own
#' for other markets or materials.
#'
#' @return a data frame with \code{dn_mm} and \code{d_inner_m}.
#' @export
dn_series_en253 <- function() {
  data.frame(
    dn_mm     = c(20, 25, 32, 40, 50, 65, 80, 100, 125, 150,
                  200, 250, 300, 350, 400, 500, 600),
    d_inner_m = c(0.0217, 0.0285, 0.0372, 0.0431, 0.0545, 0.0704, 0.0825,
                  0.1071, 0.1325, 0.1603, 0.2101, 0.2630, 0.3127, 0.3444,
                  0.3938, 0.4954, 0.5958))
}

#' Choose a nominal diameter for a given heat load
#'
#' Picks the smallest pipe in the series that satisfies both the velocity
#' limit and the specific pressure-gradient limit. Both criteria matter:
#' velocity governs noise and erosion, pressure gradient governs pumping
#' cost. The friction factor is the same correlation used for the wellbore
#' (\code{\link{friction_factor}}), so the surface and subsurface hydraulics
#' are consistent.
#'
#' @param load_kW heat load carried by the section (kW).
#' @param delta_t design temperature difference between flow and return (K).
#' @param dn_series data frame with \code{dn_mm}, \code{d_inner_m}.
#' @param v_max maximum flow velocity (m/s); 1.5-3 m/s is normal practice,
#'   larger mains tolerating more.
#' @param r_max maximum specific pressure gradient (Pa/m); 100-200 Pa/m is
#'   normal practice for distribution mains.
#' @param t_mean mean water temperature used for properties (degC).
#' @param roughness absolute pipe roughness (m).
#' @return a data frame with the chosen \code{dn_mm}, \code{d_inner_m},
#'   \code{velocity_ms}, \code{gradient_Pa_m} and \code{mass_flow_kg_s}.
#' @examples
#' size_pipe(c(50, 500, 5000), delta_t = 40, dn_series = dn_series_en253())
#' @export
size_pipe <- function(load_kW, delta_t, dn_series,
                      v_max = 2.5, r_max = 150, t_mean = 65,
                      roughness = 4e-5) {
  rho <- brine_density(5e5, t_mean, 0)
  mu  <- brine_viscosity(5e5, t_mean, 0)
  cp  <- brine_heat_capacity(5e5, t_mean, 0)

  m_dot <- load_kW * 1000 / (cp * delta_t)          # kg/s
  q_vol <- m_dot / rho                              # m3/s

  di <- dn_series$d_inner_m
  n <- length(load_kW)
  out <- data.frame(dn_mm = rep(NA_real_, n), d_inner_m = rep(NA_real_, n),
                    velocity_ms = rep(NA_real_, n),
                    gradient_Pa_m = rep(NA_real_, n),
                    mass_flow_kg_s = m_dot)

  for (i in seq_along(load_kW)) {
    v  <- q_vol[i] / (pi / 4 * di^2)
    re <- rho * v * di / mu
    f  <- friction_factor(pmax(re, 1), roughness / di)
    r  <- f * rho * v^2 / (2 * di)
    okv <- v <= v_max
    okr <- r <= r_max
    j <- which(okv & okr)[1]
    if (is.na(j)) {
      j <- length(di)
    }                   # nothing big enough
    out$dn_mm[i] <- dn_series$dn_mm[j]
    out$d_inner_m[i] <- di[j]
    out$velocity_ms[i] <- v[j]
    out$gradient_Pa_m[i] <- r[j]
  }
  rownames(out) <- NULL
  out
}

#' Heat loss from a buried pre-insulated network
#'
#' \deqn{\dot{Q}_{loss} = \sum U_i L_i (T_{mean,i} - T_{ground})}
#' with \code{U} the linear heat-loss coefficient of the pipe pair (W/(m K)).
#' A compact, well-behaved approximation \code{U = u0 + u1 * DN} is used when
#' no table is supplied; replace it with manufacturer values for design work.
#'
#' @param dn_mm nominal diameter of each section.
#' @param length_m length of each section.
#' @param t_supply,t_return network design temperatures (degC).
#' @param t_ground undisturbed ground temperature at burial depth (degC).
#' @param u0,u1 coefficients of the linear-loss approximation (W/(m K) and
#'   W/(m K) per mm of DN).
#' @param u_table optional data frame with \code{dn_mm} and \code{u_W_mK},
#'   used in preference to the approximation.
#' @param hours annual operating hours used for the energy total.
#' @return a named vector: loss in kW and in MWh per year.
#' @export
network_heat_loss <- function(dn_mm, length_m, t_supply, t_return, t_ground,
                              u0 = 0.14, u1 = 0.0016, u_table = NULL,
                              hours = 8760) {
  u <- if (is.null(u_table)) {
    u0 + u1 * dn_mm
  } else { u_table$u_W_mK[match(dn_mm, u_table$dn_mm)] }
  dt <- (t_supply + t_return) / 2 - t_ground
  kw <- sum(u * length_m * dt) / 1000
  c(loss_kW = kw, loss_MWh_yr = kw * hours / 1000)
}

#' Distribution pumping power
#'
#' Pressure loss is twice the sum of the section gradients along the critical
#' path (flow plus return), with an allowance for fittings, plus the substation
#' differential pressure that must be maintained at the far end.
#'
#' @param critical_path_m length of the hydraulically worst route (m); the
#'   whole trench length is a conservative substitute.
#' @param mean_gradient_Pa_m mean specific pressure gradient (Pa/m).
#' @param dp_substation differential pressure to hold at the index client (Pa).
#' @param fittings_factor multiplier for bends, valves and tees.
#' @param flow_m3_s total circulating volume flow (m3/s).
#' @param pump_efficiency overall pump and motor efficiency.
#' @return a named vector with the pump head (Pa) and electrical power (kW).
#' @export
network_pump_power <- function(critical_path_m, mean_gradient_Pa_m,
                               flow_m3_s, dp_substation = 1e5,
                               fittings_factor = 1.3, pump_efficiency = 0.7) {
  dp <- 2 * critical_path_m * mean_gradient_Pa_m * fittings_factor + dp_substation
  c(head_Pa = dp, power_kW = dp * flow_m3_s / pump_efficiency / 1000)
}

#' Cost of a routed network
#'
#' Trench and pipe cost per metre is modelled as a linear function of nominal
#' diameter, \code{cost = a + b * DN}, which fits reported district-heating
#' construction costs well across the usual DN range. Coefficients are a
#' required input: they depend on ground conditions, surface reinstatement,
#' labour rates and year, and transfer badly between countries.
#'
#' @param dn_mm nominal diameter of each section.
#' @param length_m length of each section.
#' @param a fixed cost per metre of trench (currency per m).
#' @param b additional cost per metre per mm of DN.
#' @param surface_factor optional per-section multiplier for surface type
#'   (for example 1.0 in grass, 1.6 under an asphalt carriageway).
#' @return a named vector: total cost and mean cost per metre.
#' @export
network_cost <- function(dn_mm, length_m, a, b, surface_factor = 1) {
  per_m <- (a + b * dn_mm) * surface_factor
  c(total = sum(per_m * length_m), per_m_mean = sum(per_m * length_m) / sum(length_m))
}

#' Design a distribution network end to end
#'
#' Convenience wrapper: build the graph, snap the plant and the clients,
#' route the tree, apply diversity, size every section, and cost it.
#'
#' @param streets street centrelines (projected).
#' @param clients client buildings with \code{x}, \code{y} and a peak load.
#' @param client_peak_kW peak load per client (kW).
#' @param plant_xy length-2 plant location \code{c(x, y)}.
#' @param delta_t design flow-return temperature difference (K).
#' @param dn_series diameter series; see \code{\link{dn_series_en253}}.
#' @param cost_a,cost_b trench cost coefficients, see \code{\link{network_cost}}.
#' @param service_cost_per_m cost per metre of service connection.
#' @param f_inf,a_div diversity parameters, see \code{\link{diversified_peak}}.
#' @param ... passed to \code{\link{size_pipe}}.
#' @return an object of class \code{gd_network}.
#' @export
design_network <- function(streets, clients, client_peak_kW, plant_xy,
                           delta_t, dn_series, cost_a, cost_b,
                           service_cost_per_m = 0,
                           f_inf = 0.62, a_div = 0.6, ...) {
  g <- graph_largest_component(build_street_graph(streets))

  snap_c <- snap_to_graph(clients$x, clients$y, g)
  snap_p <- snap_to_graph(plant_xy[1], plant_xy[2], g)

  # Diversity depends on how many clients a SECTION serves. A branch feeding
  # one house must carry that house's full peak; only the trunk, feeding
  # hundreds, benefits from the full simultaneity reduction. The first
  # version applied the whole-network factor to every section, which
  # undersized every small branch by up to ~40 percent.
  n_served <- length(client_peak_kW)
  rt <- route_network(g, snap_p$node, snap_c$node, client_peak_kW)
  n_e <- pmax(1L, rt$edges$n_clients)
  f_e <- ifelse(n_e <= 1, 1, f_inf + (1 - f_inf) / n_e^a_div)
  rt$edges$diversity <- f_e
  rt$edges$load_div_kW <- rt$edges$load_kW * f_e
  f <- if (n_served <= 1) { 1 } else { f_inf + (1 - f_inf) / n_served^a_div }

  sz <- size_pipe(rt$edges$load_div_kW, delta_t, dn_series, ...)
  ed <- cbind(rt$edges, sz)

  cost_main <- network_cost(ed$dn_mm, ed$length_m, cost_a, cost_b)
  service_m <- sum(snap_c$service_m[rt$reached])

  structure(list(
    graph = g, edges = ed, snap_clients = snap_c, plant_node = snap_p$node,
    reached = rt$reached,
    trench_m = sum(ed$length_m),
    service_m = service_m,
    diversity_factor = f,
    # All mains leaving the plant, diversified over every client served.
    # (The first version took the single largest edge, which undercounts
    # whenever more than one main leaves the energy centre.)
    peak_at_plant_kW = sum(client_peak_kW[rt$reached]) * f,
    cost_main = unname(cost_main["total"]),
    cost_service = service_m * service_cost_per_m,
    cost_total = unname(cost_main["total"]) + service_m * service_cost_per_m,
    cost_per_m = unname(cost_main["per_m_mean"]),
    n_clients = n_served, n_reached = sum(rt$reached)
  ), class = "gd_network")
}

#' @export
print.gd_network <- function(x, ...) {
  cat("<gd_network>\n")
  cat(sprintf("  clients routed      : %d of %d\n", x$n_reached, x$n_clients))
  cat(sprintf("  trench length       : %.2f km of main + %.2f km of service\n",
              x$trench_m / 1000, x$service_m / 1000))
  cat(sprintf("  diversity factor    : %.2f at the plant, 1.00 on single-client branches\n",
              x$diversity_factor))
  cat(sprintf("  peak load at plant  : %.0f kW\n", x$peak_at_plant_kW))
  if (nrow(x$edges)) {
    cat(sprintf("  diameters           : DN%g to DN%g\n",
              min(x$edges$dn_mm), max(x$edges$dn_mm)))
  } else {
    cat("  diameters           : (no mains -- clients sit at the plant node)\n")
  }
  cat(sprintf("  network cost        : %.2f million (%.0f per m of trench)\n",
              x$cost_total / 1e6, x$cost_per_m))
  invisible(x)
}


#' Choose the densest set of clients a given source can supply
#'
#' The inverse of the usual question. Instead of "how much heat does this
#' district need", it asks "which clients should a source of this size
#' serve". It searches the density-pruning threshold (see
#' \code{\link{prune_network_by_density}}) by bisection until the retained
#' clients' annual demand matches a target -- typically the annual energy a
#' doublet of known capacity can carry as base load. Because pruning keeps the
#' densest branches first, the result is the cheapest network that uses the
#' source fully.
#'
#' @inheritParams prune_network_by_density
#' @param annual_target_MWh annual demand the selection should add up to.
#' @param thr_max upper end of the threshold search (MWh per m per year).
#' @param tol relative tolerance on the annual demand.
#' @return the pruning result for the chosen threshold, plus \code{threshold}
#'   and \code{annual_MWh}.
#' @export
select_market_for_capacity <- function(g, plant_node, client_nodes,
                                       client_demand_MWh, annual_target_MWh,
                                       thr_max = 50, tol = 0.02) {
  dem <- function(t) {
    r <- prune_network_by_density(g, plant_node, client_nodes,
                                  client_demand_MWh, t)
    r$annual_MWh <- sum(client_demand_MWh[r$keep])
    r$threshold <- t
    r
  }
  lo <- dem(0)
  if (lo$annual_MWh <= annual_target_MWh) {
    return(lo)
  }   # whole market fits
  a <- 0
  b <- thr_max
  best <- lo
  for (k in 1:40) {
    m <- 0.5 * (a + b)
    r <- dem(m)
    if (abs(r$annual_MWh - annual_target_MWh) / annual_target_MWh < tol) {
      return(r)
    }
    if (r$annual_MWh > annual_target_MWh) {
      a <- m
      best <- r
    } else {
      b <- m
    }
  }
  best
}
