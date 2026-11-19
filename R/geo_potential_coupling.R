# potential_coupling.R -- PART 2: which rock and which demand make a project
#
# Input: a subsurface potential (part 1, client-free) and any set of client
# groups.  For every cluster of nearby clients the model tries every allowed
# grid cell within pipeline reach and every aquifer under it, and evaluates
# the project: power from the flow and the clients' own return temperature,
# the heat actually sold on the pooled load-duration curve, capex (wells,
# pump, plant, pipeline, distribution, connections), opex (O&M, pumping),
# revenue at each group's heat price, NPV, IRR and levelised cost.  The best
# combination per cluster is kept, and a portfolio of non-overlapping
# projects is picked greedily by NPV.

.ldc_matrix <- function(peak, hours, n) {
  t <- (seq_len(n) - 0.5) / n
  lf <- pmin(pmax(hours / 8760, 0.02), 0.98)
  p <- lf / (1 - lf)
  outer(peak, rep(1, n)) * (1 - outer(rep(1, length(peak)), t)^matrix(p, length(peak), n))
}

.index_points <- function(px, py, r) {
  idx <- split(seq_along(px), paste(floor(px / r), floor(py / r)))
  function(cx, cy) {
    ks <- as.vector(outer(floor(cx / r) + -1:1, floor(cy / r) + -1:1, function(a, b) paste(a, b)))
    j <- unlist(idx[ks], use.names = FALSE)
    if (!length(j)) {
      return(integer())
    }
    j[sqrt((px[j] - cx)^2 + (py[j] - cy)^2) <= r]
  }
}

.irr_fin <- function(b, e, inv, sde) {
  key <- if (inv$decision == "equity") { "cost_of_equity" } else { "wacc" }
  f <- function(r) {
    i2 <- inv
    e2 <- e
    if (inv$decision == "pretax") {
      e2$discount_rate <- r
    } else {
      i2[[key]] <- r
    }
    .finance(b$capex, b$opex, b$heat_sold_mwh, b$price_eur_gj, b$power_mw, b$depth, e2, i2, sde)$npv
  }
  lo <- f(-0.3)
  hi <- f(1.5)
  if (!is.finite(lo) || !is.finite(hi) || lo * hi > 0) {
    return(NA_real_)
  }
  tryCatch(stats::uniroot(f, c(-0.3, 1.5))$root, error = function(e) NA_real_)
}

.pv_repl <- function(e) {
  if (e$pump_years <= 0) {
    return(0)
  }
  y <- seq(e$pump_years, e$lifetime - 1, by = e$pump_years)
  if (!length(y)) {
    0
  } else {
    sum((1 + e$discount_rate)^(-y))
  }
}
.af <- function(r, n) if (n <= 0) { 0 } else if (r == 0) { n } else { (1 - (1 + r)^(-n)) / r }

.irr <- function(capex, net, sub, sub_years, repl, e) {
  f <- function(r) -capex + net * .af(r, e$lifetime) + sub * .af(r, min(sub_years, e$lifetime)) -
    repl * {
    y <- if (e$pump_years > 0) { seq(e$pump_years, e$lifetime - 1, by = e$pump_years) } else { numeric() }
    if (!length(y)) {
      0
    } else {
      sum((1 + r)^(-y))
    }
  }
  if (!is.finite(f(-0.5 + 1e-6)) || f(-0.5 + 1e-6) * f(2) > 0) {
    return(NA_real_)
  }
  tryCatch(stats::uniroot(f, c(-0.5 + 1e-6, 2))$root, error = function(e) NA_real_)
}

#' Part 2: couple the subsurface potential to clients and find the projects that pay
#'
#' For every cluster of clients (each client with all clients within \code{cluster_radius_m}), every grid
#' cell of the potential within \code{max_pipe_m} that the constraint layers allow, and every aquifer under
#' that cell, a doublet project is evaluated:
#' \enumerate{
#'   \item supply temperature = reservoir temperature - heat-exchanger approach - pipeline loss; only clients
#'     whose required temperature is met take part;
#'   \item power = flow x rho c x (reservoir temperature - demand-weighted return temperature of those clients);
#'   \item heat sold = the part of the pooled load-duration curve under that power (base load);
#'   \item capex = wells (depth) + pump + plant (per MW) + transport pipeline + distribution + connections;
#'     opex = fixed O&M + pumping electricity + pump replacements; revenue at each group's heat price
#'     (+ optional production subsidy);
#'   \item NPV at the real discount rate, IRR and levelised cost (EUR/GJ).
#' }
#' The best layer and location per cluster is kept (\code{options} holds the best per cluster AND aquifer, i.e.
#' which layers could serve which demand).  The portfolio is then built greedily: the cluster with the highest
#' positive NPV becomes a project, its clients are served, cells within \code{min_doublet_spacing_m} of its
#' doublet are blocked, the affected clusters are re-evaluated, and so on.
#'
#' @param potential a \code{gx_potential} (\code{\link{subsurface_potential}}) or a path written by \code{\link{write_potential}}.
#' @param clients list of \code{\link{client_layer}}s, or a \code{\link{client_table}}.
#' @param zones constraint layers for the DOUBLET location: a \code{gx_zones} or a list of \code{\link{constraint_layer}}s.
#' @param require_mode see \code{\link{apply_exclusions}}.
#' @param economics \code{\link{project_economics}}; default the one stored with the potential.
#' @param cluster_radius_m radius within which clients pool their demand.
#' @param max_pipe_m maximum distance between doublet and cluster centre.
#' @param min_doublet_spacing_m minimum distance between doublets of different projects.
#' @param min_power_mw ignore layers giving less than this.
#' @param min_residual_share a client stays available for further projects while more than this share of its
#'   demand is not yet supplied (a large cluster can carry several doublets).
#' @param investor who builds it and how it is financed: an \code{\link{investor_profile}} or its name
#'   (\code{"project_finance"}, default, \code{"grower"}, \code{"utility"}, \code{"public_heat"}, \code{"pretax"}).
#'   It sets the cash-flow model (tax, debt, depreciation, EIA) and the decision: equity NPV with a minimum
#'   debt-service cover, or project NPV at the WACC.
#' @param sde an \code{\link{sde_scheme}} (or \code{TRUE} for the 2026 defaults) to include the SDE++; \code{NULL} = none.
#' @param ldc_n resolution of the load-duration curve.
#' @param trace optional client ids: for the clusters anchored at these clients every candidate (cell x aquifer)
#'   is kept in \code{x$trace}, for \code{\link{model_audit_report}}.
#' @param progress print progress.
#' @return a list of class \code{gx_coupling}: \code{projects}, \code{clients}, \code{options}, \code{cells}, \code{economics}, \code{settings}.
#' @export
couple_potential <- function(potential, clients, zones = NULL, require_mode = c("any", "all"), economics = NULL,
                             cluster_radius_m = 1000, max_pipe_m = 3000, min_doublet_spacing_m = 1500,
                             min_power_mw = 0.5, min_residual_share = 0.2, investor = investor_profile("project_finance"),
                             sde = NULL, ldc_n = 96, trace = NULL, progress = interactive()) {
  if (is.character(investor)) {
    investor <- investor_profile(investor)
  }
  stopifnot(inherits(investor, "gx_investor"))
  if (isTRUE(sde)) {
    sde <- sde_scheme()
  }
  if (isFALSE(sde)) {
    sde <- NULL
  }
  require_mode <- match.arg(require_mode)
  if (is.character(potential)) {
    potential <- read_potential(potential)
  }
  stopifnot(inherits(potential, "gx_potential"))
  crs <- attr(potential, "crs")
  e <- if (is.null(economics)) { attr(potential, "economics") } else { economics }
  if (is.null(e)) {
    e <- project_economics()
  }
  # clients
  if (inherits(clients, "gx_client_layer")) {
    clients <- list(clients)
  }
  cl <- if (is.data.frame(clients)) { as.data.frame(clients) } else { client_table(clients, crs = crs) }
  if (!"hours" %in% names(cl)) {
    cl$hours <- 6000
  }
  if (!"annual_MWh" %in% names(cl)) {
    cl$annual_MWh <- cl$demand_mw * cl$hours
  }
  for (nm in c("min_temp_c", "return_temp_c", "price_eur_gj")) {
    if (!nm %in% names(cl)) {
      cl[[nm]] <- c(min_temp_c = 60, return_temp_c = 35, price_eur_gj = 12)[[nm]]
    }
  }
  if (!"group" %in% names(cl)) {
    cl$group <- "clients"
  }
  cl$peak_mw <- cl$annual_MWh / cl$hours
  n <- nrow(cl)
  if (!n) {
    stop("No clients.")
  }
  Lu <- .ldc_matrix(rep(1, n), cl$hours, ldc_n)            # unit-peak load-duration curves
  resid <- cl$annual_MWh                                       # demand not yet supplied (MWh/yr)
  # allowed doublet cells
  P <- as.data.frame(potential)
  cells <- P[!duplicated(P$cell_id), c("cell_id", "x", "y")]
  cells$allowed <- TRUE
  cells$flagged_by <- ""
  cells$excluded_by <- ""
  if (!is.null(zones) && length(zones)) {
    zl <- if (inherits(zones, "gx_zones")) { zones } else
      { exclusion_zones(zones, crs = crs, clip = c(range(cells$x), range(cells$y)) + c(-1, 1, -1, 1) * 1000) }
    z <- apply_exclusions(cells[, c("x", "y")], zl, require_mode = require_mode)
    cells$allowed <- !z$excluded & z$inside_required
    cells$flagged_by <- z$flagged_by
    cells$excluded_by <- ifelse(z$inside_required, z$excluded_by,
                                                                   paste0(z$excluded_by, ifelse(nzchar(z$excluded_by), ", ", ""), "outside required"))
  }
  P <- P[P$cell_id %in% cells$cell_id[cells$allowed], ]
  P$cell_i <- match(P$cell_id, cells$cell_id)
  rows_of_cell <- split(seq_len(nrow(P)), factor(P$cell_i, seq_len(nrow(cells))))
  blocked <- rep(FALSE, nrow(cells))
  near_cells <- .index_points(cells$x, cells$y, max_pipe_m)
  if (progress) {
    message(sprintf("%d clients, %d allowed cells (of %d), %d cell-aquifer rows", n, sum(cells$allowed), nrow(cells), nrow(P)))
  }
  # clusters
  nb <- .near_idx(cl$x, cl$y, cl$x, cl$y, cluster_radius_m)
  keys <- character(length(nb))
  for (nb_i in seq_along(nb)) {
    keys[nb_i] <- paste(sort(nb[[nb_i]]), collapse = ",")
  }
  uk <- !duplicated(keys)
  uk_idx <- which(uk)
  clusters <- vector("list", length(uk_idx))
  for (nb_i in seq_along(uk_idx)) {
    clusters[nb_i] <- list(sort(nb[[uk_idx[nb_i]]]))
  }
  anchor <- cl$id[which(uk)]
  avail <- rep(TRUE, n)
  pv_rep <- .pv_repl(e)
  AF <- .af(e$discount_rate, e$lifetime)
  AFs <- .af(e$discount_rate, min(e$subsidy_years, e$lifetime))

  evaluate <- function(mem, per_aquifer = FALSE, keep_all = FALSE) {
    mem <- mem[avail[mem]]
    if (!length(mem)) {
      return(NULL)
    }
    w <- resid[mem]
    pk <- w / cl$hours[mem]
    cx <- sum(cl$x[mem] * w) / sum(w)
    cy <- sum(cl$y[mem] * w) / sum(w)
    ci <- near_cells(cx, cy)
    ci <- ci[cells$allowed[ci] & !blocked[ci]]
    R <- unlist(rows_of_cell[ci], use.names = FALSE)
    if (!length(R)) {
      return(list(status = "no allowed aquifer cell within reach", mem = mem, cx = cx, cy = cy))
    }
    d_km <- sqrt((P$x[R] - cx)^2 + (P$y[R] - cy)^2) / 1000
    t_sup <- P$temp_c[R] - e$hx_approach_k - e$pipe_loss_k_per_km * d_km
    U <- outer(t_sup, cl$min_temp_c[mem], ">=") * 1
    Eu <- as.vector(U %*% w)
    ok <- Eu > 0
    if (!any(ok)) {
      return(list(status = sprintf("temperature too low (best supply %.0f degC)", max(t_sup)), mem = mem, cx = cx, cy = cy))
    }
    R <- R[ok]
    d_km <- d_km[ok]
    t_sup <- t_sup[ok]
    U <- U[ok, , drop = FALSE]
    Eu <- Eu[ok]
    t_ret <- as.vector(U %*% (w * cl$return_temp_c[mem])) / Eu
    pw <- e$rho_c * P$q_m3h[R] * pmax(P$temp_c[R] - t_ret, 0)
    keep <- pw >= min_power_mw
    if (!any(keep)) {
      return(list(status = "no layer reaches the minimum power", mem = mem, cx = cx, cy = cy))
    }
    R <- R[keep]
    d_km <- d_km[keep]
    U <- U[keep, , drop = FALSE]
    Eu <- Eu[keep]
    t_ret <- t_ret[keep]
    pw <- pw[keep]
    Lt <- U %*% (Lu[mem, , drop = FALSE] * pk)
    cap <- pw * e$availability
    sold <- rowMeans(pmin(Lt, cap)) * 8760
    price <- as.vector(U %*% (w * cl$price_eur_gj[mem])) / Eu
    dmem <- sqrt((cl$x[mem] - cx)^2 + (cl$y[mem] - cy)^2)
    distr <- as.vector(U %*% dmem)
    peak_u <- as.vector(U %*% pk)
    cx_wells <- P$well_capex[R]
    cx_plant <- e$pump_capex + e$plant_per_mw * pw
    cx_pipe <- e$pipe_eur_m * d_km * 1000
    cx_distr <- e$distribution_eur_m * distr
    cx_conn <- e$connection_per_mw * pmin(peak_u, pw)
    capex <- cx_wells + cx_plant + cx_pipe + cx_distr + cx_conn
    elec <- P$pump_kw[R] / 1000 * sold / pw * e$elec_price
    opex_fix <- e$fixed_om * capex + (if (is.null(e$fixed_om_per_kw)) { 0 } else { e$fixed_om_per_kw }) * 1000 * pw
    opex <- opex_fix + elec
    rev <- sold * 3.6 * price
    sub <- sold * 3.6 * e$subsidy_eur_gj
    fin <- .finance(capex, opex, sold, price, pw, P$depth[R], e, investor, sde)
    npv <- fin$npv
    lcoh <- (capex + opex * AF + e$pump_capex * pv_rep) / (sold * 3.6 * AF)
    res <- data.frame(row = R, cell_id = P$cell_id[R], x = P$x[R], y = P$y[R], aquifer = P$aquifer[R],
                      depth = P$depth[R], temp_c = P$temp_c[R], q_m3h = P$q_m3h[R], t_return = t_ret, power_mw = pw,
                      heat_sold_mwh = sold, demand_mwh = Eu, coverage = sold / Eu, capacity_factor = sold / (pw * 8760),
                      pipe_m = d_km * 1000, capex = capex, opex = opex, opex_fixed = opex_fix, opex_pumping = elec,
                      revenue = rev, subsidy = sub, sde_year1 = fin$sde_year1, sde_category = fin$sde_category,
                      npv = npv, npv_equity = fin$npv_equity, npv_project = fin$npv_project, min_dscr = fin$min_dscr,
                      feasible = fin$feasible, lcoh_eur_gj = lcoh, price_eur_gj = price,
                      t_supply = t_sup[keep], n_users = rowSums(U), capex_wells = cx_wells, capex_plant_pump = cx_plant,
                      capex_pipeline = cx_pipe, capex_distribution = cx_distr, capex_connections = cx_conn,
                      stringsAsFactors = FALSE)
    b <- which.max(ifelse(res$feasible, res$npv, res$npv - 1e15))
    out <- list(status = "evaluated", mem = mem, cx = cx, cy = cy, best = res[b, ], users = mem[U[b, ] > 0])
    if (per_aquifer) {
      o <- res[order(res$aquifer, -res$npv), ]
      out$per_aquifer <- o[!duplicated(o$aquifer), ]
    }
    if (keep_all) {
      out$candidates <- res
      out$user_matrix <- U
    }
    out
  }

  if (progress) {
    message(sprintf("evaluating %d client clusters", length(clusters)))
  }
  ev <- vector("list", length(clusters))
  trace_out <- list()
  for (k in seq_along(clusters)) {
    keep_k <- !is.null(trace) && anchor[k] %in% trace
    ev[k] <- list(evaluate(clusters[[k]], per_aquifer = TRUE, keep_all = keep_k))
    if (keep_k) {
      trace_out[[anchor[k]]] <- c(ev[[k]], list(member_ids = cl$id[clusters[[k]]]))
    }
  }
  # options table: best per cluster and aquifer
  opt_rows <- vector("list", length(ev))
  for (ev_i in seq_along(ev)) {
    ev_v <- ev[[ev_i]]
    if (!is.null(ev_v$per_aquifer)) {
      opt_rows[ev_i] <- list(data.frame(cluster = ev_i, anchor = anchor[ev_i], n_clients = length(ev_v$mem), cluster_x = ev_v$cx, cluster_y = ev_v$cy,
                                        ev_v$per_aquifer[, setdiff(names(ev_v$per_aquifer), "row")], stringsAsFactors = FALSE))
    }
  }
  options <- do.call(rbind, opt_rows)
  # per client: best option over all clusters it belongs to, else the most informative reason
  best_for_client <- rep(-Inf, n)
  best_txt <- rep("", n)
  prio <- c("no allowed aquifer cell within reach" = 1, "no layer reaches the minimum power" = 2,
            "required temperature not reached in reach" = 3)
  reason <- rep(names(prio)[1], n)
  rp <- rep(0, n)
  setr <- function(idx, r) {
    up <- idx[prio[[r]] > rp[idx]]
    reason[up] <<- r
    rp[up] <<- prio[[r]]
  }
  for (k in seq_along(ev)) {
    v <- ev[[k]]
    if (is.null(v)) {
      next
    }
    if (v$status != "evaluated") {
      r <- if (grepl("^temperature", v$status)) { "required temperature not reached in reach" } else { v$status }
      setr(v$mem, r)
      next
    }
    setr(setdiff(v$mem, v$users), "required temperature not reached in reach")
    bn <- if (isTRUE(v$best$feasible)) { v$best$npv } else { min(v$best$npv, -1) }
    for (i in v$users) {
      if (bn > best_for_client[i]) {
        best_for_client[i] <- bn
        best_txt[i] <- sprintf("best: %s at %.0f m, NPV %.1f MEUR, %.1f EUR/GJ", v$best$aquifer, v$best$pipe_m, v$best$npv / 1e6, v$best$lcoh_eur_gj)
      }
    }
  }
  avail_any <- function(m) any(avail[m])
  # greedy portfolio
  projects <- list()
  served <- vector("list", n)
  anchor_cur <- anchor
  cur <- ev
  repeat {
    npv <- numeric(length(cur))
    for (cur_i in seq_along(cur)) {
      cur_v <- cur[[cur_i]]
      npv[cur_i] <- if (!is.null(cur_v) && identical(cur_v$status, "evaluated") && isTRUE(cur_v$best$feasible)) { cur_v$best$npv } else { -Inf }
    }
    k <- which.max(npv)
    if (!length(k) || !is.finite(npv[k]) || npv[k] <= 0) {
      break
    }
    v <- cur[[k]]
    pid <- length(projects) + 1L
    b <- v$best
    projects[[pid]] <- data.frame(project_id = pid, anchor = anchor_cur[k], b[, setdiff(names(b), "row")], cluster_x = v$cx, cluster_y = v$cy,
      n_clients = length(v$users), clients = paste(cl$id[v$users], collapse = ", "),
      group_mix = {
        gm <- split(resid[v$users], cl$group[v$users])
        s <- numeric(length(gm))
        for (gm_i in seq_along(gm)) {
          s[gm_i] <- if (length(gm[[gm_i]])) { sum(gm[[gm_i]]) } else { NA_real_ }
        }
        names(s) <- names(gm)
        s <- sort(s / 1000, decreasing = TRUE)
        paste(sprintf("%s %.1f GWh", names(s), s), collapse = "; ")
      },
      flagged_by = cells$flagged_by[match(b$cell_id, cells$cell_id)],
      irr = .irr_fin(b, e, investor, sde), stringsAsFactors = FALSE)
    for (i in v$users) {
      served[[i]] <- c(served[[i]], pid)
    }
    resid[v$users] <- resid[v$users] * (1 - min(1, b$coverage))
    avail <- resid > min_residual_share * cl$annual_MWh
    changed <- v$users
    dd <- sqrt((cells$x - b$x)^2 + (cells$y - b$y)^2)
    blocked[dd < min_doublet_spacing_m] <- TRUE
    is_redo <- logical(length(cur))
    for (cur_i in seq_along(cur)) {
      u <- cur[[cur_i]]
      is_redo[cur_i] <- !is.null(u) && (any(u$mem %in% changed) ||
                                          (identical(u$status, "evaluated") && blocked[match(u$best$cell_id, cells$cell_id)]))
    }
    redo <- which(is_redo)
    for (j in redo) {
      cur[j] <- list(evaluate(clusters[[j]]))
    }
    if (!avail_any(clusters[[k]])) {
      cur[[k]] <- NULL
      clusters[[k]] <- NULL
      anchor_cur <- anchor_cur[-k]
    }
    if (progress) {
      message(sprintf("project %d: %s, %s, %d clients, NPV %.1f MEUR", pid, b$aquifer, b$cell_id, length(v$users), b$npv / 1e6))
    }
  }
  pr <- if (length(projects)) { do.call(rbind, projects) } else { NULL }
  has <- lengths(served) > 0
  project_id <- integer(length(served))
  project_ids <- character(length(served))
  for (srv_i in seq_along(served)) {
    project_id[srv_i] <- if (length(served[[srv_i]])) { served[[srv_i]][1] } else { NA_integer_ }
    project_ids[srv_i] <- paste(served[[srv_i]], collapse = ",")
  }
  cl$project_id <- project_id
  cl$project_ids <- project_ids
  cl$share_supplied <- 1 - resid / cl$annual_MWh
  cl$status <- ifelse(has, "served",
               ifelse(is.finite(best_for_client), ifelse(best_for_client > 0, "viable, but taken by a better project",
                                                        "no project pays"), reason))
  cl$best_option <- best_txt
  cl$best_npv_meur <- ifelse(is.finite(best_for_client), best_for_client / 1e6, NA_real_)
  cells_inside <- NULL
  if (!is.null(zones) && length(zones)) {
    cells_inside <- numeric(length(zl$layers))
    for (lyr_i in seq_along(zl$layers)) {
      cells_inside[lyr_i] <- sum(z[[paste0("excl_", names(zl$layers)[lyr_i])]])
    }
    names(cells_inside) <- names(zl$layers)
  }
  structure(list(projects = pr, clients = cl, options = options, cells = cells, economics = e, investor = investor, sde = sde,
                 trace = trace_out, n_clusters = length(ev), ldc_n = ldc_n,
                 settings = list(cluster_radius_m = cluster_radius_m, max_pipe_m = max_pipe_m,
                                 min_doublet_spacing_m = min_doublet_spacing_m, min_power_mw = min_power_mw,
                                 min_residual_share = min_residual_share,
                                 crs = crs, potential_sources = attr(potential, "sources"),
                                 constraints = if (!is.null(zones) && length(zones)) {
                                   data.frame(layer = names(zl$layers), action = unname(zl$action[names(zl$layers)]),
                                            buffer_m = unname(zl$buffer_m[names(zl$layers)]),
                                            doublet_cells_inside = cells_inside)
                                 } else { NULL })),
            class = "gx_coupling")
}

#' @export
print.gx_coupling <- function(x, ...) {
  p <- x$projects
  c <- x$clients
  cat(sprintf("BasinmodlR coupling: %d clients (%.1f GWh/yr) -> %d projects, %d clients served (%.1f GWh/yr sold)\n",
              nrow(c), sum(c$annual_MWh) / 1000, if (is.null(p)) { 0 } else { nrow(p) }, sum(!is.na(c$project_id)),
              if (is.null(p)) { 0 } else { sum(p$heat_sold_mwh) / 1000 }))
  inv <- x$investor
  if (!is.null(inv)) {
    cat(sprintf("investor: %s (decides on %s NPV%s)%s\n", inv$type, inv$decision,
                                 if (inv$decision != "pretax") { sprintf(" at %.1f%%", 100 * if (inv$decision == "equity") { inv$cost_of_equity } else { inv$wacc }) } else { "" },
                                 if (!is.null(x$sde)) { "; SDE++ included" } else { "; no SDE++" }))
  }
  if (!is.null(p)) {
    print(data.frame(project = p$project_id, aquifer = p$aquifer, depth_m = round(p$depth), T_C = round(p$temp_c),
                                    MW = round(p$power_mw, 1), GWh = round(p$heat_sold_mwh / 1000, 1), clients = p$n_clients,
                                    capex_MEUR = round(p$capex / 1e6, 1), SDE_kEUR_y = round(p$sde_year1 / 1e3),
                                    NPV_MEUR = round(p$npv / 1e6, 1), IRR = round(100 * p$irr, 1),
                                    DSCR = round(p$min_dscr, 2), LCOH = round(p$lcoh_eur_gj, 1)),
                         row.names = FALSE)
  }
  print(table(status = c$status))
  invisible(x)
}

#' Which aquifer could serve which demand: NPV matrix
#' @param x a \code{gx_coupling}.
#' @param top clusters shown (by best NPV).
#' @return matrix clusters (anchor client) x aquifers of NPV (MEUR) of the best location for that pair.
#' @export
coupling_matrix <- function(x, top = 20) {
  o <- x$options
  if (is.null(o)) {
    return(NULL)
  }
  by_anchor <- split(o$npv, o$anchor)
  b <- numeric(length(by_anchor))
  for (ai in seq_along(by_anchor)) {
    b[ai] <- if (length(by_anchor[[ai]])) { max(by_anchor[[ai]]) } else { NA_real_ }
  }
  names(b) <- names(by_anchor)
  keep <- names(sort(b, decreasing = TRUE))[seq_len(min(top, length(b)))]
  o <- o[o$anchor %in% keep, ]
  fa <- as.factor(o$anchor)
  fq <- as.factor(o$aquifer)
  va <- o$npv / 1e6
  m <- matrix(NA_real_, nlevels(fa), nlevels(fq), dimnames = list(levels(fa), levels(fq)))
  for (ai in seq_len(nlevels(fa))) {
    for (qi in seq_len(nlevels(fq))) {
      sel <- which(as.integer(fa) == ai & as.integer(fq) == qi)
      if (length(sel)) {
        m[ai, qi] <- max(va[sel])
      }
    }
  }
  round(m[keep, , drop = FALSE], 1)
}

#' Write a coupling result to a GeoPackage
#'
#' Layers: \code{projects} (doublet location), \code{links} (lines doublet to each served client), \code{clients}
#' (with project and status), \code{options} (best per demand cluster and aquifer, at the doublet location),
#' \code{doublet_cells} (allowed / excluded grid cells).
#' @param x a \code{gx_coupling}.
#' @param file \code{.gpkg}.
#' @return the file, invisibly.
#' @export
write_coupling_gis <- function(x, file) {
  .need("sf")
  crs <- x$settings$crs
  if (file.exists(file)) {
    unlink(file)
  }
  w <- function(d, layer, geom) sf::st_write(sf::st_sf(d, geometry = geom), file, layer = layer, quiet = TRUE, append = file.exists(file))
  pts <- function(px, py) {
    g <- vector("list", length(px))
    for (i in seq_along(px)) {
      g[[i]] <- sf::st_point(c(px[i], py[i]))
    }
    g
  }
  c <- x$clients
  w(c, "clients", sf::st_sfc(pts(c$x, c$y), crs = crs))
  if (!is.null(x$projects)) {
    p <- x$projects
    w(p, "projects", sf::st_sfc(pts(p$x, p$y), crs = crs))
    s <- c[nzchar(c$project_ids), ]
    s <- s[rep(seq_len(nrow(s)), lengths(strsplit(s$project_ids, ","))), ]
    s$project_id <- as.integer(unlist(strsplit(c$project_ids[nzchar(c$project_ids)], ",")))
    pp <- p[match(s$project_id, p$project_id), ]
    links <- vector("list", nrow(s))
    for (i in seq_len(nrow(s))) {
      links[[i]] <- sf::st_linestring(rbind(c(pp$x[i], pp$y[i]), c(s$x[i], s$y[i])))
    }
    w(data.frame(project_id = s$project_id, client = s$id, group = s$group, length_m = sqrt((s$x - pp$x)^2 + (s$y - pp$y)^2)), "links",
      sf::st_sfc(links, crs = crs))
  }
  if (!is.null(x$options)) {
    o <- x$options
    w(o, "options", sf::st_sfc(pts(o$x, o$y), crs = crs))
  }
  ce <- x$cells
  w(ce, "doublet_cells", sf::st_sfc(pts(ce$x, ce$y), crs = crs))
  invisible(file)
}

#' HTML report of a coupling result
#' @param x a \code{gx_coupling}.
#' @param file \code{.html}.
#' @return the file, invisibly.
#' @export
render_coupling_report <- function(x, file) {
  esc <- function(z) gsub("<", "&lt;", as.character(z))
  tbl <- function(df) {
    dm <- as.matrix(df)
    rows <- character(nrow(dm))
    for (i in seq_len(nrow(dm))) {
      rows[i] <- paste0("<tr>", paste0("<td>", esc(trimws(dm[i, ])), "</td>", collapse = ""), "</tr>")
    }
    paste0("<table><tr>", paste0("<th>", esc(names(df)), "</th>", collapse = ""), "</tr>",
           paste(rows, collapse = ""), "</table>")
  }
  f <- function(v, k = 1) ifelse(is.finite(v), formatC(v, format = "f", digits = k), "")
  p <- x$projects
  c <- x$clients
  e <- x$economics
  pt <- if (is.null(p)) { "<p>No project has a positive NPV with these assumptions.</p>" } else {
    tbl(data.frame(
    project = p$project_id, aquifer = p$aquifer, depth_m = f(p$depth, 0), T_C = f(p$temp_c, 0), T_return_C = f(p$t_return, 0),
    flow_m3h = f(p$q_m3h, 0), power_MW = f(p$power_mw), sold_GWh = f(p$heat_sold_mwh / 1000), coverage = paste0(f(100 * p$coverage, 0), "%"),
    clients = p$n_clients, demand = p$group_mix, pipe_km = f(p$pipe_m / 1000), capex_MEUR = f(p$capex / 1e6),
    SDE_category = ifelse(is.na(p$sde_category), "", p$sde_category), SDE_kEUR_y1 = f(p$sde_year1 / 1e3, 0),
    NPV_MEUR = f(p$npv / 1e6), IRR = paste0(f(100 * p$irr), "%"), min_DSCR = f(p$min_dscr, 2),
    LCOH_EUR_GJ = f(p$lcoh_eur_gj), price_EUR_GJ = f(p$price_eur_gj),
    flags = p$flagged_by))
  }
  gs <- unique(c$group)
  gt <- tbl(data.frame(group = gs, clients = as.vector(table(factor(c$group, gs))),
                       demand_GWh = f(.group_sums(c$annual_MWh, c$group, gs) / 1000),
                       served = .group_sums(!is.na(c$project_id), c$group, gs),
                       supplied_GWh = f(.group_sums(c$share_supplied * c$annual_MWh, c$group, gs) / 1000),
                       needs_C = .group_unique(c$min_temp_c, c$group, gs),
                       returns_C = .group_unique(c$return_temp_c, c$group, gs),
                       price_EUR_GJ = .group_unique(c$price_eur_gj, c$group, gs)))
  st <- as.data.frame(table(status = c$status))
  names(st)[2] <- "clients"
  m <- coupling_matrix(x, 15)
  mt <- ""
  if (!is.null(m)) {
    mc <- matrix("", nrow(m), ncol(m), dimnames = dimnames(m))
    for (j in seq_len(ncol(m))) {
      mc[, j] <- ifelse(is.na(m[, j]), "", f(m[, j]))
    }
    md <- data.frame(cluster_anchor = rownames(m), mc, check.names = FALSE)
    mt <- tbl(md)
  }
  ct <- if (is.null(x$settings$constraints)) { "<p>None.</p>" } else { tbl(x$settings$constraints) }
  html <- sprintf('<!doctype html><meta charset="utf-8"><title>BasinmodlR coupling</title><style>body{font:14px/1.5 system-ui,sans-serif;max-width:72rem;margin:2rem auto;padding:0 1rem;color:#222}table{border-collapse:collapse;margin:1rem 0;font-size:13px}td,th{border-bottom:1px solid #ddd;padding:.25rem .5rem;text-align:left}th{background:#f3f5f7}</style>
<h1>Subsurface potential &times; heat demand</h1><p>Subsurface sources: %s. %d clients, <b>%d projects</b> with positive NPV serving %d clients (%.1f GWh/yr sold). Clusters within %g m, pipeline up to %g km, doublets at least %g m apart. Electricity %g EUR/MWh. %s</p><h2>Investor and subsidy</h2><p>%s</p>
<h2>Projects</h2>%s<h2>Client groups</h2>%s<h2>Why clients are not served</h2>%s<h2>Which aquifer serves which demand (NPV, MEUR, best location per pair)</h2>%s<h2>Constraint layers on the doublet location</h2>%s
<p style="color:#777;font-size:12px">Power = flow &times; &rho;c &times; (reservoir temperature &minus; demand-weighted return temperature). Heat sold = pooled load-duration curve under the doublet capacity (base load). Pre-tax real project economics; flows from the closed-form screen calibrated on the full doublet engine.</p>',
    paste(x$settings$potential_sources, collapse = ", "), nrow(c), if (is.null(p)) { 0 } else { nrow(p) }, sum(!is.na(c$project_id)),
    if (is.null(p)) { 0 } else { sum(p$heat_sold_mwh) / 1000 }, x$settings$cluster_radius_m, x$settings$max_pipe_m / 1000,
    x$settings$min_doublet_spacing_m, e$elec_price,
    if (e$subsidy_eur_gj > 0) { sprintf("Flat production subsidy %g EUR/GJ for %d years.", e$subsidy_eur_gj, e$subsidy_years) } else { "" },
    paste(esc(utils::capture.output(print(x$investor))), collapse = "<br>"),
    pt, gt, tbl(st), mt, ct)
  sd <- x$sde
  if (!is.null(sd)) {
    html <- sub("<h2>Projects</h2>", sprintf("<p>SDE++: basisbedrag %s, correctiebedrag %s EUR/kWh (floor %g), %d years, max %s full-load hours. Subsidy = (basisbedrag - max(correctiebedrag, basisenergieprijs)) x qualifying production.</p><h2>Projects</h2>",
    if (is.null(sd$basis)) { "by category (PBL advice 2026)" } else { paste(sd$basis, "EUR/kWh") },
    paste(unique(round(sd$correction, 4)), collapse = "/"), sd$floor, sd$years, if (is.null(sd$max_flh)) { "category" } else { sd$max_flh }), html, fixed = TRUE)
  }
  writeLines(html, file)
  invisible(file)
}
