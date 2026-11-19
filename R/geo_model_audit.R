# model_audit.R -- one report that shows every step behind a result
#
# Runs part 2 (couple_potential) on a part-1 potential, keeps every
# candidate of the cluster behind the best project, and writes an HTML
# report with the inputs, the intermediate numbers and the figures of
# each step, plus automatic warnings where the set-up looks doubtful.

.au_cols <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000",
              "#999999", "#882255", "#44AA99", "#117733", "#332288", "#AA4499", "#DDCC77", "#88CCEE")

.au_esc <- function(z) {
  z <- gsub("&", "&amp;", as.character(z), fixed = TRUE)
  gsub("<", "&lt;", z, fixed = TRUE)
}

.au_fmt <- function(v, digits = 3) {
  out <- character(length(v))
  for (i in seq_along(v)) {
    if (is.numeric(v[i]) && is.finite(v[i])) {
      a <- abs(v[i])
      if (a >= 1e4) {
        out[i] <- formatC(v[i], format = "f", digits = 0, big.mark = " ")
      } else if (v[i] == round(v[i])) {
        out[i] <- formatC(v[i], format = "f", digits = 0)
      } else if (a >= 100) {
        out[i] <- formatC(v[i], format = "f", digits = 1)
      } else {
        out[i] <- formatC(signif(v[i], digits), format = "fg", digits = digits)
      }
    } else if (is.numeric(v[i])) {
      out[i] <- ""
    } else {
      out[i] <- as.character(v[i])
    }
  }
  out
}

.au_table <- function(df, digits = 3, max_rows = 60) {
  if (is.null(df) || !nrow(df)) {
    return("<p><i>none</i></p>")
  }
  df <- utils::head(as.data.frame(df), max_rows)
  h <- character(ncol(df))
  for (j in seq_len(ncol(df))) {
    h[j] <- paste0("<th>", .au_esc(names(df)[j]), "</th>")
  }
  rows <- character(nrow(df))
  for (i in seq_len(nrow(df))) {
    cells <- character(ncol(df))
    for (j in seq_len(ncol(df))) {
      v <- df[[j]][i]
      txt <- if (is.numeric(v)) { .au_fmt(v, digits) } else if (is.logical(v)) { ifelse(is.na(v), "", ifelse(v, "yes", "no")) } else { as.character(v) }
      cls <- if (is.numeric(v)) { " class=\"num\"" } else { "" }
      cells[j] <- paste0("<td", cls, ">", .au_esc(txt), "</td>")
    }
    rows[i] <- paste0("<tr>", paste(cells, collapse = ""), "</tr>")
  }
  paste0("<table><tr>", paste(h, collapse = ""), "</tr>", paste(rows, collapse = ""), "</table>")
}

# draw a base-graphics figure into a PNG and return an <img> tag (embedded when jsonlite is there)
.au_fig <- function(draw, width = 900, height = 560, dir, name, caption = "") {
  f <- file.path(dir, paste0(name, ".png"))
  if (file.exists(f)) {
    unlink(f)
  }
  grDevices::png(f, width = width, height = height, res = 110, bg = "white")
  oldpar <- graphics::par(no.readonly = TRUE)
  ok <- tryCatch({
    draw()
    TRUE
  }, error = function(e) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, paste("figure failed:", conditionMessage(e)))
    FALSE
  })
  graphics::par(oldpar)
  grDevices::dev.off()
  src <- file.path(basename(dir), basename(f))
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    raw <- readBin(f, "raw", file.info(f)$size)
    src <- paste0("data:image/png;base64,", jsonlite::base64_enc(raw))
  }
  sprintf("<figure><img src=\"%s\" style=\"max-width:100%%\"><figcaption>%s</figcaption></figure>", src, caption)
}

.au_q <- function(v, p) {
  v <- v[is.finite(v)]
  if (!length(v)) {
    return(NA_real_)
  }
  as.numeric(stats::quantile(v, p))
}

#' Model audit report: every step from subsurface data to the selected projects
#'
#' Runs \code{\link{couple_potential}} on a subsurface potential (part 1) and writes one HTML report that shows
#' the inputs, settings, intermediate numbers and figures of every step, so that problems in the set-up can be
#' found:
#' \enumerate{
#'   \item part 1: sources and grid, per-aquifer statistics, the overpressure calibration, flow and power maps,
#'     a temperature-depth check, and (with \code{thermogis_folder}) a comparison with ThermoGIS' own power map;
#'   \item part 2 inputs: client groups, demand, clusters, constraint layers and allowed doublet cells;
#'   \item one worked cluster (the one behind the best project, or the best option when nothing pays): every
#'     candidate cell and aquifer, the temperature filter, return temperature, power, the load-duration curve and
#'     heat sold, the capex build-up, the SDE++ and the year-by-year cash flow of the chosen candidate;
#'   \item the portfolio: projects in the order they were chosen, the aquifer-by-demand matrix, why clients are not
#'     served;
#'   \item a one-at-a-time sensitivity of the chosen project and the result for every investor type;
#'   \item automatic warnings (very low flows, calibration quality, power limits, coverage, pipeline reach, ...).
#' }
#' @param potential a \code{gx_potential} (or its GeoPackage path).
#' @param clients client groups as for \code{\link{couple_potential}}.
#' @param zones constraint layers for the doublet location, as for \code{\link{couple_potential}}.
#' @param file output \code{.html}.
#' @param thermogis_folder optional ThermoGIS download folder: compares the reference power with ThermoGIS' own
#'   \code{<AQ>_MWTH.tif} where present.
#' @param n_trace number of projects whose cluster is worked out step by step.
#' @param title report title.
#' @param ... passed to \code{\link{couple_potential}} (\code{investor}, \code{sde}, \code{economics},
#'   \code{cluster_radius_m}, ...).
#' @return the \code{gx_coupling} (invisibly), with the report written to \code{file}.
#' @export
model_audit_report <- function(potential, clients, zones = NULL, file = "BasinmodlR_model_audit.html",
                               thermogis_folder = NULL, n_trace = 1, title = "BasinmodlR model audit", ...) {
  if (is.character(potential)) {
    potential <- read_potential(potential)
  }
  args <- list(...)
  fig_dir <- paste0(sub("\\.html?$", "", file), "_files")
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  t0 <- Sys.time()
  # pass 1: find the clusters to trace; pass 2: keep every candidate of those clusters
  x0 <- do.call(couple_potential, c(list(potential = potential, clients = clients, zones = zones, progress = FALSE), args))
  anchors <- character()
  if (!is.null(x0$projects)) {
    anchors <- utils::head(x0$projects$anchor, n_trace)
  } else if (!is.null(x0$options) && nrow(x0$options)) {
    anchors <- x0$options$anchor[which.max(x0$options$npv)]
  }
  x <- do.call(couple_potential, c(list(potential = potential, clients = clients, zones = zones, progress = FALSE,
                                        trace = anchors), args))
  run_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  P <- as.data.frame(potential)
  e <- x$economics
  inv <- x$investor
  cl <- x$clients
  html <- character()
  add <- function(...) {
    html <<- c(html, paste0(...))
  }
  warn <- character()
  flag <- function(level, text) {
    warn <<- c(warn, sprintf("<li class=\"%s\"><b>%s</b> %s</li>", level, toupper(level), text))
  }
  aqs <- sort(unique(P$aquifer))
  aq_col <- stats::setNames(rep_len(.au_cols, length(aqs)), aqs)

  # ---------------------------------------------------------------- 0. run
  add("<h2 id=\"s0\">0. Run and settings</h2>")
  st <- x$settings
  run <- data.frame(item = c("date", "BasinmodlR version", "subsurface sources", "grid spacing (m)", "cells x aquifers",
                             "clients", "client clusters", "cluster radius (m)", "max pipeline (m)",
                             "min doublet spacing (m)", "min power (MW)", "investor", "SDE++", "run time (s)"),
                    value = c(format(Sys.time(), "%Y-%m-%d %H:%M"), as.character(utils::packageVersion("BasinmodlR")),
                              paste(attr(potential, "sources"), collapse = ", "), attr(potential, "spacing_m"),
                              sprintf("%d cells, %d rows", length(unique(P$cell_id)), nrow(P)), nrow(cl), x$n_clusters,
                              st$cluster_radius_m, st$max_pipe_m, st$min_doublet_spacing_m, st$min_power_mw, inv$type,
                              if (is.null(x$sde)) { "not included" } else { "included" }, sprintf("%.0f", run_s)),
                    stringsAsFactors = FALSE)
  add(.au_table(run))
  ec <- data.frame(parameter = names(e), value = character(length(e)), stringsAsFactors = FALSE)
  for (i in seq_along(e)) {
    ec$value[i] <- paste(e[[i]], collapse = ", ")
  }
  iv <- data.frame(parameter = names(inv), value = character(length(inv)), stringsAsFactors = FALSE)
  for (i in seq_along(inv)) {
    iv$value[i] <- paste(inv[[i]], collapse = ", ")
  }
  add("<div class=\"two\"><div><h4>Technical and cost assumptions (project_economics)</h4>", .au_table(ec, max_rows = 80),
      "</div><div><h4>Investor (investor_profile)</h4>", .au_table(iv, max_rows = 80), "</div></div>")
  if (!is.null(x$sde)) {
    sd <- x$sde
    add("<h4>SDE++ (sde_scheme)</h4>", .au_table(data.frame(
      item = c("basisbedrag (EUR/kWh)", "correctiebedrag (EUR/kWh)", "basisenergieprijs (EUR/kWh)", "years",
               "max full-load hours", "share of max basisbedrag applied"),
      value = c(if (is.null(sd$basis)) { "by category (PBL 2026)" } else { as.character(sd$basis) },
                paste(unique(round(sd$correction, 4)), collapse = " / "), sd$floor, sd$years,
                if (is.null(sd$max_flh)) { "by category" } else { as.character(sd$max_flh) }, sd$share_applied))))
  }

  # ---------------------------------------------------------------- 1. part 1
  add("<h2 id=\"s1\">1. Part 1 - subsurface potential (no clients)</h2>",
      "<p>Every source is sampled at the grid cells; a cell counts for an aquifer only where depth, thickness, ",
      "permeability and temperature are all present. Flow follows from the closed-form screen ",
      "Q = dp 2 pi k H / (mu (ln(L/rw) + S)) with one effective overpressure dp; well cost from the depth polynomial; ",
      "the reference power uses a return temperature of ", attr(potential, "t_ref_return"), " degC.</p>")
  sa <- data.frame(aquifer = aqs, cells = 0, depth_p50 = 0, thick_p50 = 0, perm_p50_md = 0, perm_p90_md = 0,
                   temp_p50 = 0, kh_p50_dm = 0, flow_p50_m3h = 0, flow_p90_m3h = 0, ref_mw_p50 = 0, ref_mw_p90 = 0,
                   share_capped = 0, share_flow_below_10 = 0, stringsAsFactors = FALSE)
  for (i in seq_along(aqs)) {
    d <- P[P$aquifer == aqs[i], ]
    sa$cells[i] <- nrow(d)
    sa$depth_p50[i] <- .au_q(d$depth, 0.5)
    sa$thick_p50[i] <- .au_q(d$thickness, 0.5)
    sa$perm_p50_md[i] <- .au_q(d$perm_md, 0.5)
    sa$perm_p90_md[i] <- .au_q(d$perm_md, 0.9)
    sa$temp_p50[i] <- .au_q(d$temp_c, 0.5)
    sa$kh_p50_dm[i] <- .au_q(d$kh_dm, 0.5)
    sa$flow_p50_m3h[i] <- .au_q(d$q_m3h, 0.5)
    sa$flow_p90_m3h[i] <- .au_q(d$q_m3h, 0.9)
    sa$ref_mw_p50[i] <- .au_q(d$ref_mwth, 0.5)
    sa$ref_mw_p90[i] <- .au_q(d$ref_mwth, 0.9)
    sa$share_capped[i] <- mean(d$capped)
    sa$share_flow_below_10[i] <- mean(d$q_m3h < 10)
  }
  sa <- sa[order(-sa$ref_mw_p90), ]
  add("<h3>1.1 Per aquifer</h3>", .au_table(sa))
  cal <- attr(potential, "calibration")
  rule <- attr(potential, "pump_rule")
  if (is.null(rule)) {
    rule <- "design"
  }
  alpha <- if (!is.null(cal$alpha)) { cal$alpha } else { NA_real_ }
  if (identical(rule, "thermogis")) {
    txt_rule <- sprintf(paste0("Pump pressure per cell follows ThermoGIS: 30%% of the hydrostatic pressure at mid-aquifer depth ",
                               "(median %.0f bar). The screen uses an effective overpressure dp = alpha x pump pressure, ",
                               "alpha = <b>%.2f</b> (median dp %.1f bar)"), stats::median(P$pump_bar, na.rm = TRUE), alpha,
                        stats::median(P$dp_eff_bar, na.rm = TRUE))
  } else {
    txt_rule <- sprintf("Fixed pump pressure from the well design; effective overpressure <b>%.2f bar</b>", attr(potential, "dp_bar"))
  }
  add("<h3>1.2 Pump pressure and overpressure calibration</h3><p>", txt_rule,
      if (!is.null(cal) && is.finite(cal$spearman)) {
        sprintf(", fitted on %d full-engine runs (doublet engine) at each cell's own pump pressure, rank correlation %.2f, median engine/screen ratio %.2f.",
                cal$n, cal$spearman, cal$median_ratio)
      } else {
        " (not calibrated in this file, or the fallback value)."
      },
      sprintf(" Skin producer / injector: %s / %s.", .au_fmt(attr(potential, "design")$skin_prod), .au_fmt(attr(potential, "design")$skin_inj)),
      " The screen flow is proportional to dp: a dp that is too low lowers every flow and power in the model by ",
      "the same factor.</p>")
  if (is.null(cal) || !is.finite(cal$spearman)) {
    flag("warn", "The overpressure was not calibrated (or the calibration information was not stored). All flows scale with it.")
  } else if (cal$spearman < 0.8) {
    flag("warn", sprintf("Calibration rank correlation is only %.2f.", cal$spearman))
  }
  cp <- cal$points
  if (is.data.frame(cp) && nrow(cp)) {
    add("<details><summary>Calibration points (full engine against closed-form screen)</summary>", .au_table(cp), "</details>",
        .au_fig(function() {
          graphics::layout(matrix(1:2, 1))
          graphics::par(mar = c(4, 4, 2, 1))
          ok <- is.finite(cp$engine_q_m3h) & is.finite(cp$screen_q_m3h)
          lim <- range(c(cp$engine_q_m3h[ok], cp$screen_q_m3h[ok]), 1)
          graphics::plot(cp$engine_q_m3h[ok], cp$screen_q_m3h[ok], log = "xy", xlim = lim, ylim = lim, pch = 16,
                         col = aq_col[cp$aquifer[ok]], xlab = "full engine flow (m3/h)", ylab = "screen flow (m3/h)",
                         main = "Flow: screen against engine")
          graphics::abline(0, 1, lwd = 2)
          ok2 <- is.finite(cp$engine_mw) & is.finite(cp$screen_mw)
          lim2 <- range(c(cp$engine_mw[ok2], cp$screen_mw[ok2]), 0.1)
          graphics::plot(cp$engine_mw[ok2], cp$screen_mw[ok2], log = "xy", xlim = lim2, ylim = lim2, pch = 16,
                         col = aq_col[cp$aquifer[ok2]], xlab = "full engine power (MWth)", ylab = "screen power (MWth)",
                         main = "Power: screen against engine")
          graphics::abline(0, 1, lwd = 2)
        }, 1000, 480, fig_dir, "f1b_calibration", "Each point is one calibration cell; solid line: equal."))
  }
  dpm <- if (identical(rule, "thermogis")) { stats::median(P$dp_eff_bar, na.rm = TRUE) } else { attr(potential, "dp_bar") }
  admis <- admissible_overpressure_bar(stats::median(P$depth))
  add(sprintf("<p>For comparison: the admissible overpressure at the median depth (%.0f m) is %.0f bar; the effective value ",
              stats::median(P$depth), admis), sprintf("%.1f bar is %.0f%% of that.</p>", dpm, 100 * dpm / admis))
  add("<h3>1.3 Distributions</h3>", .au_fig(function() {
    graphics::layout(matrix(1:2, 1))
    graphics::par(mar = c(4, 7, 2, 1), las = 1)
    ord <- rev(sa$aquifer)
    fl <- list()
    pw <- list()
    for (i in seq_along(ord)) {
      fl[[i]] <- pmax(P$q_m3h[P$aquifer == ord[i]], 0.01)
      pw[[i]] <- pmax(P$ref_mwth[P$aquifer == ord[i]], 0.001)
    }
    graphics::boxplot(fl, names = ord, horizontal = TRUE, log = "x", col = aq_col[ord], outline = FALSE,
                      xlab = "flow (m3/h)", main = "Flow per aquifer", cex.axis = 0.7)
    graphics::abline(v = c(100, 200), lty = 3)
    graphics::boxplot(pw, names = ord, horizontal = TRUE, log = "x", col = aq_col[ord], outline = FALSE,
                      xlab = "reference power (MWth)", main = "Reference power", cex.axis = 0.7)
    graphics::abline(v = c(2, 5, 10), lty = 3)
  }, 1000, 620, fig_dir, "f1_distributions",
  "Flow and reference power per aquifer (box = p25-p75, whiskers p5-p95-ish). Dotted lines: 100 / 200 m3/h, typical of operating Dutch doublets; 2, 5, 10 MW."))
  s <- potential_summary(potential)
  add("<h3>1.4 Maps</h3>", .au_fig(function() {
    graphics::layout(matrix(1:2, 1))
    graphics::par(mar = c(2, 2, 2, 1))
    br <- c(0, 0.5, 1, 2, 4, 8, Inf)
    pal <- c("#FFFFCC", "#FED976", "#FD8D3C", "#E31A1C", "#800026", "#3F007D")
    k <- findInterval(s$best_ref_mwth, br, rightmost.closed = TRUE)
    graphics::plot(s$x, s$y, pch = 15, cex = 0.35, col = pal[k], asp = 1, axes = FALSE, xlab = "", ylab = "",
                   main = "Best reference power per cell (MWth)")
    graphics::legend("topleft", c("<0.5", "0.5-1", "1-2", "2-4", "4-8", ">8"), fill = pal, bty = "n", cex = 0.7)
    graphics::plot(s$x, s$y, pch = 15, cex = 0.35, col = aq_col[s$best_aquifer], asp = 1, axes = FALSE, xlab = "",
                   ylab = "", main = "Aquifer giving the best power")
    used <- names(sort(table(s$best_aquifer), decreasing = TRUE))
    used <- utils::head(used, 12)
    graphics::legend("topleft", used, fill = aq_col[used], bty = "n", cex = 0.6)
  }, 1100, 600, fig_dir, "f2_maps", "Part 1 result on the grid: power at the reference return temperature, and which aquifer gives it."))
  add("<h3>1.5 Temperature-depth check</h3>", .au_fig(function() {
    graphics::par(mar = c(4, 4, 2, 1))
    sm <- P[seq(1, nrow(P), length.out = min(nrow(P), 20000)), ]
    graphics::plot(sm$temp_c, -(sm$depth + sm$thickness / 2), pch = 16, cex = 0.3, col = aq_col[sm$aquifer],
                   xlab = "temperature (degC)", ylab = "- mid depth (m)", main = "Temperature against depth, all aquifers")
    z <- seq(0, 6000, by = 100)
    graphics::lines(10 + 0.031 * z, -z, lwd = 2)
    graphics::lines(10 + 0.025 * z, -z, lty = 2)
    graphics::lines(10 + 0.037 * z, -z, lty = 2)
    graphics::legend("bottomleft", c("10 degC + 31 degC/km", "25 / 37 degC/km"), lty = c(1, 2), lwd = c(2, 1), bty = "n")
  }, 800, 620, fig_dir, "f3_temp_depth", "Points far from the gradient band point to a mix-up of top/mid depth or a wrong temperature grid."))
  # comparison with ThermoGIS' own power map
  if (!is.null(thermogis_folder) && requireNamespace("terra", quietly = TRUE)) {
    cmp <- list()
    for (a in aqs) {
      f <- tryCatch(.tg_find(thermogis_folder, a, "power_mw"), error = function(err) NA_character_)
      if (is.na(f)) {
        next
      }
      d <- P[P$aquifer == a, ]
      r <- terra::rast(f)
      xy <- sf::st_coordinates(sf::st_transform(sf::st_as_sf(d[, c("x", "y")], coords = c("x", "y"), crs = attr(potential, "crs")),
                                                terra::crs(r)))
      tg <- terra::extract(r[[1]], xy)[, 1]
      cmp[[a]] <- data.frame(aquifer = a, ours = d$ref_mwth, thermogis = tg, stringsAsFactors = FALSE)
    }
    if (length(cmp)) {
      cm <- do.call(rbind, cmp)
      cm <- cm[is.finite(cm$thermogis) & cm$thermogis > 0, ]
      if (nrow(cm)) {
        rt <- data.frame(aquifer = unique(cm$aquifer), n = 0, thermogis_p50 = 0, ours_p50 = 0, ratio_p50 = 0, n_tg_1mw = 0,
                         ratio_p50_tg_1mw = NA_real_, stringsAsFactors = FALSE)
        for (i in seq_len(nrow(rt))) {
          d <- cm[cm$aquifer == rt$aquifer[i], ]
          rt$n[i] <- nrow(d)
          rt$thermogis_p50[i] <- stats::median(d$thermogis)
          rt$ours_p50[i] <- stats::median(d$ours)
          rt$ratio_p50[i] <- stats::median(d$ours / d$thermogis)
          d1 <- d[d$thermogis >= 1, ]
          rt$n_tg_1mw[i] <- nrow(d1)
          if (nrow(d1)) {
            rt$ratio_p50_tg_1mw[i] <- stats::median(d1$ours / d1$thermogis)
          }
        }
        add("<h3>1.6 Comparison with ThermoGIS' own power map</h3>",
            "<p>ThermoGIS' MWTH maps use their own doublet design and temperature drop, so a ratio below one is ",
            "expected; a ratio far below one means the effective overpressure or the well design is conservative.</p>",
            .au_table(rt), .au_fig(function() {
              graphics::par(mar = c(4, 4, 2, 1))
              graphics::plot(pmax(cm$thermogis, 0.01), pmax(cm$ours, 0.001), log = "xy", pch = 16, cex = 0.4,
                             col = aq_col[cm$aquifer], xlab = "ThermoGIS MWTH", ylab = "BasinmodlR reference MWth",
                             main = "Power per cell: BasinmodlR against ThermoGIS")
              graphics::abline(0, 1, lwd = 2)
              graphics::abline(log10(0.5), 1, lty = 2)
              graphics::legend("topleft", unique(cm$aquifer), col = aq_col[unique(cm$aquifer)], pch = 16, bty = "n", cex = 0.7)
            }, 760, 620, fig_dir, "f4_thermogis", "Solid: equal; dashed: half of ThermoGIS."))
        c1 <- cm[cm$thermogis >= 1, ]
        mr <- if (nrow(c1)) { stats::median(c1$ours / c1$thermogis) } else { stats::median(cm$ours / cm$thermogis) }
        add(sprintf("<p>Median ratio over all cells %.2f; over the cells where ThermoGIS gives at least 1 MW (the ones that matter for projects) %.2f (n = %d).</p>",
                    stats::median(cm$ours / cm$thermogis), mr, nrow(c1)))
        if (mr < 0.5) {
          flag("bad", sprintf("Where ThermoGIS gives at least 1 MW, BasinmodlR's reference power is a median %.2f x ThermoGIS' MWTH map. Flows are probably too low (check the effective overpressure %.1f bar, skin and well distance).",
                              mr, dpm))
        } else if (mr > 1.5) {
          flag("warn", sprintf("Where ThermoGIS gives at least 1 MW, BasinmodlR's reference power is a median %.2f x ThermoGIS' MWTH map: optimistic.", mr))
        } else {
          flag("info", sprintf("Where ThermoGIS gives at least 1 MW, BasinmodlR's reference power is a median %.2f x ThermoGIS' MWTH map.", mr))
        }
      }
    }
  }
  good <- is.finite(P$kh_dm) & P$kh_dm >= 10
  if (any(good)) {
    qg <- stats::median(P$q_m3h[good])
    if (qg < 100) {
      flag("warn", sprintf("Where the aquifer is good enough for a project (kh >= 10 Dm, %d cell-aquifer combinations) the median flow is only %.0f m3/h; operating Dutch doublets run at 100-300 m3/h. Check permeability units/maps, the pump pressure and the skin.",
                           sum(good), qg))
    } else {
      flag("info", sprintf("Where kh >= 10 Dm (%d cell-aquifer combinations) the median flow is %.0f m3/h, in the range of operating Dutch doublets (100-300 m3/h).",
                           sum(good), qg))
    }
  }

  # ---------------------------------------------------------------- 2. part 2 inputs
  add("<h2 id=\"s2\">2. Part 2 inputs - clients, clusters, constraints</h2>")
  gs <- unique(cl$group)
  gt <- data.frame(group = gs, clients = 0, demand_GWh = 0, peak_MW = 0, hours = "", needs_degC = "", returns_degC = "",
                   price_EUR_GJ = "", possible_site = "", stringsAsFactors = FALSE)
  for (i in seq_along(gs)) {
    d <- cl[cl$group == gs[i], ]
    gt$clients[i] <- nrow(d)
    gt$demand_GWh[i] <- sum(d$annual_MWh) / 1000
    gt$peak_MW[i] <- sum(d$peak_mw)
    gt$hours[i] <- paste(unique(d$hours), collapse = "/")
    gt$needs_degC[i] <- paste(unique(d$min_temp_c), collapse = "/")
    gt$returns_degC[i] <- paste(unique(d$return_temp_c), collapse = "/")
    gt$price_EUR_GJ[i] <- paste(unique(d$price_eur_gj), collapse = "/")
    gt$possible_site[i] <- paste(unique(d$site), collapse = "/")
  }
  add("<h3>2.1 Client groups</h3>", .au_table(gt),
      "<p>Demand in MW is the average over the full-load hours (annual MWh / hours). Each client's load-duration curve ",
      "is L(t) = peak (1 - t^p) with p = lf / (1 - lf), lf = hours / 8760.</p>")
  ce <- x$cells
  add("<h3>2.2 Constraint layers on the doublet location</h3>", .au_table(st$constraints),
      sprintf("<p>%d of %d grid cells are allowed for a doublet.</p>", sum(ce$allowed), nrow(ce)))
  add("<h3>2.3 Map</h3>", .au_fig(function() {
    graphics::par(mar = c(2, 2, 2, 1))
    pad <- st$max_pipe_m * 2
    xr <- range(cl$x) + c(-1, 1) * pad
    yr <- range(cl$y) + c(-1, 1) * pad
    inr <- ce$x >= xr[1] & ce$x <= xr[2] & ce$y >= yr[1] & ce$y <= yr[2]
    graphics::plot(ce$x[inr], ce$y[inr], pch = 15, cex = 0.4, col = ifelse(ce$allowed[inr], "#E8EEF4", "#F4C7C3"),
                   asp = 1, axes = FALSE, xlab = "", ylab = "", main = "Clients, allowed doublet cells and projects")
    gcol <- stats::setNames(rep_len(.au_cols, length(gs)), gs)
    graphics::points(cl$x, cl$y, pch = 16, cex = 0.5, col = gcol[cl$group])
    if (!is.null(x$projects)) {
      p <- x$projects
      for (i in seq_len(nrow(p))) {
        ids <- strsplit(p$clients[i], ", ", fixed = TRUE)[[1]]
        m <- cl[cl$id %in% ids, ]
        graphics::segments(p$x[i], p$y[i], m$x, m$y, col = "#0072B2")
      }
      graphics::points(p$x, p$y, pch = 8, cex = 1.4, lwd = 2, col = "#0072B2")
      graphics::text(p$x, p$y, p$project_id, pos = 3, cex = 0.8)
    }
    graphics::legend("topleft", c(gs, "allowed cell", "excluded cell", "doublet"), pch = c(rep(16, length(gs)), 15, 15, 8),
                     col = c(gcol, "#E8EEF4", "#F4C7C3", "#0072B2"), bty = "n", cex = 0.7)
  }, 1000, 760, fig_dir, "f5_clients_map", "Grey-blue squares: allowed doublet cells; red: excluded by a constraint layer. Stars: selected doublets with their links."))
  csz <- numeric(0)
  if (!is.null(x$options) && nrow(x$options)) {
    csz <- x$options$n_clients[!duplicated(x$options$cluster)]
  }
  add(sprintf("<h3>2.4 Clusters</h3><p>%d distinct clusters (every client with all clients within %g m; duplicates removed). ",
              x$n_clusters, st$cluster_radius_m),
      if (length(csz)) { sprintf("Clusters with at least one usable candidate: %d; clients per cluster p50 %g, max %g.</p>", length(csz), stats::median(csz), max(csz)) } else { "No cluster has a usable candidate.</p>" })

  # ---------------------------------------------------------------- 3. worked cluster
  add("<h2 id=\"s3\">3. One cluster worked out step by step</h2>")
  if (!length(x$trace)) {
    add("<p>No cluster could be evaluated (no allowed aquifer cell within reach of any client, or no layer above the minimum power). ",
        "See section 5.</p>")
  }
  for (an in names(x$trace)) {
    tr <- x$trace[[an]]
    add(sprintf("<h3>Cluster anchored at client %s</h3>", .au_esc(an)))
    if (!identical(tr$status, "evaluated")) {
      add("<p>Status: ", .au_esc(tr$status), "</p>")
      next
    }
    mem <- cl[cl$id %in% tr$member_ids, ]
    add(sprintf("<p><b>Step 1 - members.</b> %d clients within %g m of %s, %.1f GWh/yr, demand-weighted centre (%.0f, %.0f).</p>",
                nrow(mem), st$cluster_radius_m, .au_esc(an), sum(mem$annual_MWh) / 1000, tr$cx, tr$cy),
        .au_table(mem[, intersect(c("id", "group", "annual_MWh", "demand_mw", "peak_mw", "hours", "min_temp_c",
                                     "return_temp_c", "price_eur_gj"), names(mem))], max_rows = 25))
    cand <- tr$candidates
    nc <- length(unique(cand$cell_id))
    add(sprintf("<p><b>Step 2 - candidates.</b> %d allowed cells within %g m of the centre, %d cell-aquifer candidates that pass the temperature filter and the %.1f MW minimum. ",
                nc, st$max_pipe_m, nrow(cand), st$min_power_mw),
        "For each candidate: supply temperature = reservoir T - ", e$hx_approach_k, " K (heat exchanger) - ",
        e$pipe_loss_k_per_km, " K/km; a client takes part if its required temperature is met; ",
        "return temperature = demand-weighted mean of the participating clients; power = flow x ", e$rho_c,
        " MWh/m3/K x (T - T_return).</p>")
    ca <- data.frame(aquifer = unique(cand$aquifer), candidates = 0, best_npv_MEUR = 0, best_power_MW = 0,
                     best_pipe_m = 0, best_lcoh = 0, feasible = 0, stringsAsFactors = FALSE)
    for (i in seq_len(nrow(ca))) {
      d <- cand[cand$aquifer == ca$aquifer[i], ]
      b <- which.max(d$npv)
      ca$candidates[i] <- nrow(d)
      ca$best_npv_MEUR[i] <- d$npv[b] / 1e6
      ca$best_power_MW[i] <- d$power_mw[b]
      ca$best_pipe_m[i] <- d$pipe_m[b]
      ca$best_lcoh[i] <- d$lcoh_eur_gj[b]
      ca$feasible[i] <- sum(d$feasible)
    }
    ca <- ca[order(-ca$best_npv_MEUR), ]
    add(.au_table(ca))
    add(.au_fig(function() {
      graphics::layout(matrix(1:2, 1))
      graphics::par(mar = c(4, 4, 2, 1))
      npvm <- cand$npv / 1e6
      lim <- max(abs(npvm))
      k <- pmin(pmax(round((npvm / lim + 1) * 5) + 1, 1), 11)
      pal <- grDevices::colorRampPalette(c("#B2182B", "#F7F7F7", "#2166AC"))(11)
      b <- which.max(ifelse(cand$feasible, cand$npv, cand$npv - 1e15))
      graphics::plot(cand$x, cand$y, pch = 15, cex = 1.1, col = pal[k], asp = 1, xlab = "x (m)", ylab = "y (m)",
                     main = "Candidates: NPV of the best aquifer per cell")
      graphics::points(mem$x, mem$y, pch = 16, cex = 0.6)
      graphics::points(tr$cx, tr$cy, pch = 3, cex = 1.5, lwd = 2)
      graphics::points(cand$x[b], cand$y[b], pch = 8, cex = 2, lwd = 2, col = "#0072B2")
      graphics::plot(cand$pipe_m, npvm, pch = 16, cex = 0.6, col = aq_col[cand$aquifer], xlab = "pipeline length (m)",
                     ylab = "NPV (MEUR)", main = "NPV against distance, by aquifer")
      graphics::abline(h = 0, lty = 2)
      graphics::legend("topright", unique(cand$aquifer), col = aq_col[unique(cand$aquifer)], pch = 16, bty = "n", cex = 0.7)
    }, 1100, 520, fig_dir, paste0("f6_candidates_", an),
    "Left: candidate cells coloured by NPV (red negative, blue positive); dots = cluster members, + = centre, star = chosen. Right: the trade-off between better rock further away and pipeline cost."))
    top <- cand[order(-cand$npv), ]
    tc <- data.frame(cell = top$cell_id, aquifer = top$aquifer, depth_m = round(top$depth), T_C = round(top$temp_c, 1),
                     flow_m3h = round(top$q_m3h), T_supply = round(top$t_supply, 1), users = top$n_users,
                     T_return = round(top$t_return, 1), MW = round(top$power_mw, 2), pipe_m = round(top$pipe_m),
                     sold_GWh = round(top$heat_sold_mwh / 1000, 1), capex_MEUR = round(top$capex / 1e6, 2),
                     SDE_kEUR = round(top$sde_year1 / 1e3), NPV_MEUR = round(top$npv / 1e6, 2), DSCR = round(top$min_dscr, 2),
                     ok = top$feasible, stringsAsFactors = FALSE)
    add("<p>Top candidates (by decision NPV):</p>", .au_table(tc, max_rows = 12))
    b <- which.max(ifelse(cand$feasible, cand$npv, cand$npv - 1e15))
    bc <- cand[b, ]
    users <- tr$member_ids[tr$user_matrix[b, ] > 0]
    um <- cl[cl$id %in% users, ]
    # step 3: load-duration curve
    n <- if (is.null(x$ldc_n)) { 96 } else { x$ldc_n }
    Lm <- .ldc_matrix(um$annual_MWh / um$hours, um$hours, n)
    Lt <- colSums(Lm)
    cap <- bc$power_mw * e$availability
    add(sprintf("<p><b>Step 3 - the chosen candidate.</b> Cell %s, aquifer %s at %.0f m, %.1f degC, flow %.0f m3/h. Supply %.1f degC serves %d of %d members; return %.1f degC; power = %.0f x %g x (%.1f - %.1f) = <b>%.2f MW</b>.</p>",
                bc$cell_id, bc$aquifer, bc$depth, bc$temp_c, bc$q_m3h, bc$t_supply, length(users), nrow(mem), bc$t_return,
                bc$q_m3h, e$rho_c, bc$temp_c, bc$t_return, bc$power_mw))
    add(.au_fig(function() {
      graphics::par(mar = c(4, 4, 2, 1))
      tt <- ((seq_len(n) - 0.5) / n) * 8760
      graphics::plot(tt, Lt, type = "l", lwd = 2, xlab = "hours per year (sorted)", ylab = "MW", ylim = c(0, max(Lt, cap) * 1.05),
                     main = "Pooled load-duration curve and doublet capacity")
      graphics::polygon(c(tt, rev(tt)), c(pmin(Lt, cap), rep(0, n)), col = "#9ECAE1", border = NA)
      graphics::lines(tt, Lt, lwd = 2)
      graphics::abline(h = cap, col = "#D55E00", lwd = 2)
      graphics::legend("topright", c("demand of participating clients", "doublet capacity x availability", "heat sold"),
                       col = c("black", "#D55E00", "#9ECAE1"), lwd = c(2, 2, 8), bty = "n")
    }, 820, 480, fig_dir, paste0("f7_ldc_", an),
    sprintf("Heat sold = area under both curves = %.1f GWh/yr of %.1f GWh/yr demand (coverage %.0f%%, capacity factor %.0f%%).",
            bc$heat_sold_mwh / 1000, bc$demand_mwh / 1000, 100 * bc$coverage, 100 * bc$capacity_factor)))
    # step 4: capex and opex
    cxb <- data.frame(item = c("wells (2, depth polynomial)", "pump + surface plant", "transport pipeline", "distribution in cluster",
                               "connections", "total"),
                      EUR = c(bc$capex_wells, bc$capex_plant_pump, bc$capex_pipeline, bc$capex_distribution,
                              bc$capex_connections, bc$capex), stringsAsFactors = FALSE)
    cxb$EUR_per_kW <- cxb$EUR / (bc$power_mw * 1000)
    add("<p><b>Step 4 - investment and running costs.</b></p><div class=\"two\"><div>", .au_table(cxb), "</div><div>",
        .au_table(data.frame(item = c("fixed O&M (EUR/yr)", "pumping electricity (EUR/yr)", "heat price (EUR/GJ, demand-weighted)",
                                      "revenue year 1 (EUR)", "SDE++ year 1 (EUR)", "SDE++ category", "LCOH pre-subsidy (EUR/GJ)"),
                             value = c(.au_fmt(bc$opex_fixed), .au_fmt(bc$opex_pumping), .au_fmt(bc$price_eur_gj), .au_fmt(bc$revenue),
                                       .au_fmt(bc$sde_year1), ifelse(is.na(bc$sde_category), "-", bc$sde_category),
                                       .au_fmt(bc$lcoh_eur_gj)), stringsAsFactors = FALSE)),
        "</div></div><p>For reference, PBL's SDE++ 2026 reference for deep geothermal &lt; 12 MWth is 2463 EUR/kW investment and 117 EUR/kW/yr fixed O&amp;M.</p>")
    if (bc$capex / (bc$power_mw * 1000) > 6000) {
      flag("warn", sprintf("The chosen doublet of cluster %s costs %.0f EUR/kW, well above PBL's ~2500 EUR/kW: the doublet is small for its wells.",
                           .au_esc(an), bc$capex / (bc$power_mw * 1000)))
    }
    # step 5: cash flow
    fin <- tryCatch(.finance(bc$capex, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj, bc$power_mw, bc$depth, e, inv, x$sde,
                             keep_flows = TRUE), error = function(err) NULL)
    if (!is.null(fin$flows)) {
      fl <- fin$flows
      add(sprintf("<p><b>Step 5 - cash flow (%s).</b> Equity NPV %.2f MEUR at %.1f%%, project NPV %.2f MEUR at %.1f%%, minimum DSCR %.2f; decision on the %s NPV -> %s.</p>",
                  inv$type, fin$npv_equity / 1e6, 100 * inv$cost_of_equity, fin$npv_project / 1e6, 100 * inv$wacc,
                  fin$min_dscr, inv$decision, if (fin$feasible) { "feasible" } else { "not feasible" }))
      add(.au_fig(function() {
        graphics::par(mar = c(4, 5, 2, 4))
        yy <- fl$year
        m <- rbind(fl$revenue, fl$sde) / 1e6
        ng <- rbind(-fl$opex, -fl$debt_service, -pmax(fl$tax, 0)) / 1e6
        yl <- range(c(0, colSums(m), colSums(ng))) * 1.1
        mids <- graphics::barplot(m, names.arg = yy, col = c("#0072B2", "#56B4E9"), ylim = yl, border = NA,
                                  ylab = "MEUR per year", main = "Cash flow per year")
        graphics::barplot(ng, col = c("#D55E00", "#E69F00", "#999999"), add = TRUE, border = NA, axes = FALSE)
        cum_m <- (cumsum(fl$cash_to_equity) - bc$capex * (1 - inv$debt_share)) / 1e6
        sc <- max(abs(yl)) / max(abs(cum_m))
        graphics::lines(mids, cum_m * sc, lwd = 2)
        graphics::points(mids, cum_m * sc, pch = 16, cex = 0.5)
        graphics::axis(4, at = pretty(cum_m) * sc, labels = pretty(cum_m))
        graphics::mtext("cumulative cash to equity (MEUR)", 4, line = 2.5)
        graphics::abline(h = 0)
        graphics::legend("topright", c("heat sales", "SDE++ / subsidy", "opex", "debt service", "tax", "cumulative equity cash"),
                         fill = c("#0072B2", "#56B4E9", "#D55E00", "#E69F00", "#999999", NA), border = NA,
                         lwd = c(NA, NA, NA, NA, NA, 2), bty = "n", cex = 0.7, bg = "white")
      }, 1000, 520, fig_dir, paste0("f8_cashflow_", an), "Nominal euros; year 0 (not shown) is the equity share of the investment."))
      add("<details><summary>Year-by-year table</summary>", .au_table(fl, max_rows = 60), "</details>")
    } else {
      add("<p><b>Step 5 - cash flow.</b> The 'pretax' investor has no year-by-year table; NPV = ", .au_fmt(bc$npv), " EUR.</p>")
    }
    # step 6: sensitivity of this candidate
    base_npv <- .finance(bc$capex, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj, bc$power_mw, bc$depth, e, inv, x$sde)$npv
    sens <- data.frame(factor = c("heat price -20% / +20%", "investment +20% / -20%", "running costs +20% / -20%",
                                  "heat sold -20% / +20%", "cost of capital +2 / -2 points",
                                  "SDE++ correctiebedrag TTF 50 / 25 EUR/MWh", "aquifer flow -30% / +30%"), low = 0, high = 0,
                       stringsAsFactors = FALSE)
    f1 <- function(capex, opex, sold, price, inv2, sde2) {
      .finance(capex, opex, sold, price, bc$power_mw, bc$depth, e, inv2, sde2)$npv / 1e6
    }
    i_hi <- inv
    i_lo <- inv
    if (inv$decision == "equity") {
      i_hi$cost_of_equity <- inv$cost_of_equity + 0.02
      i_lo$cost_of_equity <- inv$cost_of_equity - 0.02
    } else {
      i_hi$wacc <- inv$wacc + 0.02
      i_lo$wacc <- inv$wacc - 0.02
    }
    sens$low[1] <- f1(bc$capex, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj * 0.8, inv, x$sde)
    sens$high[1] <- f1(bc$capex, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj * 1.2, inv, x$sde)
    sens$low[2] <- f1(bc$capex * 1.2, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj, inv, x$sde)
    sens$high[2] <- f1(bc$capex * 0.8, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj, inv, x$sde)
    sens$low[3] <- f1(bc$capex, bc$opex * 1.2, bc$heat_sold_mwh, bc$price_eur_gj, inv, x$sde)
    sens$high[3] <- f1(bc$capex, bc$opex * 0.8, bc$heat_sold_mwh, bc$price_eur_gj, inv, x$sde)
    sens$low[4] <- f1(bc$capex, bc$opex, bc$heat_sold_mwh * 0.8, bc$price_eur_gj, inv, x$sde)
    sens$high[4] <- f1(bc$capex, bc$opex, bc$heat_sold_mwh * 1.2, bc$price_eur_gj, inv, x$sde)
    if (inv$decision != "pretax") {
      sens$low[5] <- f1(bc$capex, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj, i_hi, x$sde)
      sens$high[5] <- f1(bc$capex, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj, i_lo, x$sde)
    } else {
      sens$low[5] <- NA
      sens$high[5] <- NA
    }
    if (!is.null(x$sde)) {
      s50 <- x$sde
      s25 <- x$sde
      s50$correction <- sde_correction_from_ttf(50)
      s25$correction <- sde_correction_from_ttf(25)
      sens$low[6] <- f1(bc$capex, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj, inv, s50)
      sens$high[6] <- f1(bc$capex, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj, inv, s25)
    } else {
      sens$low[6] <- NA
      sens$high[6] <- NA
    }
    # flow changes power; heat sold follows from the same load-duration curve; opex and capex kept
    sold0 <- sum(pmin(Lt, cap))
    for (k in 1:2) {
      fq <- c(0.7, 1.3)[k]
      sold_k <- if (sold0 > 0) { bc$heat_sold_mwh * sum(pmin(Lt, cap * fq)) / sold0 } else { 0 }
      v <- .finance(bc$capex, bc$opex, sold_k, bc$price_eur_gj, bc$power_mw * fq, bc$depth, e, inv, x$sde)$npv / 1e6
      if (k == 1) {
        sens$low[7] <- v
      } else {
        sens$high[7] <- v
      }
    }
    sens <- sens[is.finite(sens$low), ]
    itypes <- c("project_finance", "grower", "utility", "public_heat", "pretax")
    by_inv <- data.frame(investor = itypes, npv_MEUR_without_SDE = 0, npv_MEUR_with_SDE = 0, decision = "", stringsAsFactors = FALSE)
    for (i in seq_along(itypes)) {
      ii <- investor_profile(itypes[i])
      by_inv$decision[i] <- ii$decision
      by_inv$npv_MEUR_without_SDE[i] <- f1(bc$capex, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj, ii, NULL)
      by_inv$npv_MEUR_with_SDE[i] <- f1(bc$capex, bc$opex, bc$heat_sold_mwh, bc$price_eur_gj, ii, sde_scheme())
    }
    add(sprintf("<p><b>Step 6 - what moves the result.</b> Decision NPV of the chosen candidate %.2f MEUR; one factor changed at a time (heat sold is changed without changing the capacity; the flow changes the capacity and, through the load-duration curve, the heat sold).</p>", base_npv / 1e6),
        .au_fig(function() {
          graphics::par(mar = c(4, 15, 2, 1))
          o <- order(abs(sens$high - sens$low))
          lo <- sens$low[o]
          hi <- sens$high[o]
          b0 <- base_npv / 1e6
          graphics::plot(range(c(lo, hi, b0)), c(0.5, length(o) + 0.5), type = "n", yaxt = "n", ylab = "",
                         xlab = "decision NPV (MEUR)", main = "One-at-a-time sensitivity")
          graphics::rect(pmin(lo, b0), seq_along(o) - 0.35, b0, seq_along(o) + 0.35, col = "#D55E00", border = NA)
          graphics::rect(b0, seq_along(o) - 0.35, pmax(hi, b0), seq_along(o) + 0.35, col = "#0072B2", border = NA)
          graphics::rect(pmin(hi, b0), seq_along(o) - 0.35, b0, seq_along(o) + 0.35, col = "#0072B2", border = NA)
          graphics::rect(b0, seq_along(o) - 0.35, pmax(lo, b0), seq_along(o) + 0.35, col = "#D55E00", border = NA)
          graphics::axis(2, at = seq_along(o), labels = sens$factor[o], las = 1, cex.axis = 0.75)
          graphics::abline(v = c(0, b0), lty = c(2, 1))
        }, 900, 420, fig_dir, paste0("f9_tornado_", an), "Orange: first value of each pair; blue: second."),
        "<p>The same candidate for every investor type (all other inputs equal):</p>", .au_table(by_inv))
  }

  # ---------------------------------------------------------------- 4. portfolio
  add("<h2 id=\"s4\">4. Portfolio</h2><p>Projects are picked greedily: the feasible candidate with the highest decision NPV ",
      "over all clusters is built, the demand it supplies is subtracted from its clients, cells within ",
      st$min_doublet_spacing_m, " m of the doublet are blocked, the affected clusters are evaluated again, and so on.</p>")
  if (!is.null(x$projects)) {
    p <- x$projects
    add(.au_table(p[, intersect(c("project_id", "anchor", "aquifer", "cell_id", "depth", "temp_c", "q_m3h", "t_return", "power_mw",
                                  "heat_sold_mwh", "coverage", "n_clients", "group_mix", "pipe_m", "capex", "sde_year1", "npv",
                                  "irr", "min_dscr", "lcoh_eur_gj", "flagged_by"), names(p))]))
    if (any(p$coverage < 0.3)) {
      flag("info", sprintf("%d project(s) cover less than 30%% of their cluster's demand: the doublet is small next to the demand, so more doublets (or a bigger one) could be placed there.",
                           sum(p$coverage < 0.3)))
    }
    if (any(p$pipe_m > 0.8 * st$max_pipe_m)) {
      flag("info", sprintf("%d project(s) sit at more than 80%% of the maximum pipeline length: max_pipe_m (%g m) may be limiting.",
                           sum(p$pipe_m > 0.8 * st$max_pipe_m), st$max_pipe_m))
    }
  } else {
    add("<p><b>No project is feasible with these assumptions.</b></p>")
  }
  m <- coupling_matrix(x, 20)
  if (!is.null(m)) {
    md <- data.frame(cluster_anchor = rownames(m), stringsAsFactors = FALSE)
    for (j in seq_len(ncol(m))) {
      md[[colnames(m)[j]]] <- m[, j]
    }
    add("<h3>4.1 Which aquifer serves which demand (best decision NPV per pair, MEUR; first pass, before any project is chosen)</h3>",
        .au_table(md, digits = 2))
  }
  stt <- as.data.frame(table(status = cl$status), stringsAsFactors = FALSE)
  names(stt)[2] <- "clients"
  add("<h3>4.2 Why clients are (not) served</h3>", .au_table(stt[order(-stt$clients), ]))
  srv <- cl[cl$status == "served", ]
  if (nrow(srv) && !is.null(x$projects)) {
    br <- c(0, 0.3, 0.6, 0.9, 1.0001)
    lab <- c("< 30%", "30-60%", "60-90%", ">= 90%")
    k <- findInterval(srv$share_supplied, br, rightmost.closed = TRUE)
    cov_t <- data.frame(share_of_own_demand_supplied = lab, clients = 0, demand_GWh = 0, stringsAsFactors = FALSE)
    for (i in seq_along(lab)) {
      cov_t$clients[i] <- sum(k == i)
      cov_t$demand_GWh[i] <- sum(srv$annual_MWh[k == i]) / 1000
    }
    pp <- x$projects
    an_u <- unique(pp$anchor)
    per_cl <- data.frame(cluster_anchor = an_u, doublets = 0, power_MW = 0, sold_GWh = 0, stringsAsFactors = FALSE)
    for (i in seq_along(an_u)) {
      d <- pp[pp$anchor == an_u[i], ]
      per_cl$doublets[i] <- nrow(d)
      per_cl$power_MW[i] <- sum(d$power_mw)
      per_cl$sold_GWh[i] <- sum(d$heat_sold_mwh) / 1000
    }
    per_cl <- per_cl[order(-per_cl$sold_GWh), ]
    tot_cov <- sum(srv$annual_MWh * srv$share_supplied) / sum(srv$annual_MWh)
    add("<h3>4.3 How much of the served demand the portfolio covers</h3>",
        sprintf(paste0("<p>Served clients together get %.0f%% of their own annual demand from geothermal. A cluster can get ",
                       "more doublets: after each project its clients keep the residual demand, and a cluster stays in play ",
                       "while a client has more than %.0f%% of its demand left (<code>min_residual_share</code>).</p>"),
                100 * tot_cov, 100 * st$min_residual_share),
        "<div class=\"two\"><div>", .au_table(cov_t), "</div><div>", .au_table(per_cl, max_rows = 15), "</div></div>")
    if (tot_cov < 0.5) {
      flag("info", sprintf(paste0("Served clients get only %.0f%% of their demand from geothermal: doublets are small next to the ",
                                  "demand. More doublets per cluster need a lower min_doublet_spacing_m (now %g m) or a lower ",
                                  "min_residual_share; bigger doublets need better aquifers or a lower return temperature."),
                           100 * tot_cov, st$min_doublet_spacing_m))
    }
  }
  nolayer <- mean(cl$status == "no layer reaches the minimum power")
  if (nolayer > 0.3) {
    flag("warn", sprintf("%.0f%% of the clients have no aquifer within %g m that gives %.1f MW: the subsurface potential (section 1) is the bottleneck, not the economics.",
                         100 * nolayer, st$max_pipe_m, st$min_power_mw))
  }
  if (!is.null(x$sde) && length(unique(cl$price_eur_gj)) && TRUE) {
    flag("info", "Client heat prices are fixed in the run while the SDE++ correctiebedrag follows the gas price; in a gas-price scenario move the heat price with it.")
  }
  flag("info", "Not modelled: SDE++ banking and ranking by subsidy intensity, the Wcw tariff cap, EBN participation, thermal breakthrough, interference between doublets beyond the minimum spacing.")

  # ---------------------------------------------------------------- 5. warnings
  body <- paste(html, collapse = "\n")
  toc <- "<p><a href=\"#s0\">0 Run</a> | <a href=\"#s1\">1 Subsurface</a> | <a href=\"#s2\">2 Inputs</a> | <a href=\"#s3\">3 Worked cluster</a> | <a href=\"#s4\">4 Portfolio</a> | <a href=\"#s5\">5 Warnings</a></p>"
  summ <- sprintf("<p class=\"lead\">%d clients, %d projects, %.1f GWh/yr sold, total decision NPV %.1f MEUR (%s%s).</p>",
                  nrow(cl), if (is.null(x$projects)) { 0 } else { nrow(x$projects) },
                  if (is.null(x$projects)) { 0 } else { sum(x$projects$heat_sold_mwh) / 1000 },
                  if (is.null(x$projects)) { 0 } else { sum(x$projects$npv) / 1e6 }, inv$type,
                  if (is.null(x$sde)) { ", no SDE++" } else { ", with SDE++" })
  wl <- sprintf("<h2 id=\"s5\">5. Automatic warnings</h2><ul class=\"warn\">%s</ul>", paste(warn, collapse = ""))
  css <- "body{font:14px/1.5 system-ui,Segoe UI,Arial,sans-serif;max-width:76rem;margin:2rem auto;padding:0 1rem;color:#1f2328}h1{margin-bottom:.2rem}h2{border-top:1px solid #d0d7de;padding-top:1rem;margin-top:2rem}table{border-collapse:collapse;margin:.6rem 0;font-size:12px}td,th{border-bottom:1px solid #e1e4e8;padding:.2rem .5rem;text-align:left;vertical-align:top}th{background:#f3f5f7}td.num{text-align:right;font-variant-numeric:tabular-nums}.two{display:grid;grid-template-columns:1fr 1fr;gap:1rem}figure{margin:.8rem 0}figcaption{font-size:12px;color:#57606a}ul.warn li{margin:.3rem 0}li.bad b{color:#b42318}li.warn b{color:#9a6700}li.info b{color:#0969da}.lead{font-size:16px}details{margin:.5rem 0}"
  out <- paste0("<!doctype html><html><head><meta charset=\"utf-8\"><title>", .au_esc(title), "</title><style>", css,
                "</style></head><body><h1>", .au_esc(title), "</h1>", summ, toc, wl, body, "</body></html>")
  writeLines(out, file, useBytes = TRUE)
  invisible(x)
}
