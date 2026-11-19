# validate_thermogis.R -- the R doublet model against ThermoGIS v3.0
#
# ThermoGIS is TNO's national geothermal model; its power maps are produced
# by TNO's own doublet engine, a descendant of DoubletCalc. That makes it
# the closest available reference for this port -- closer than any
# published plant, because the inputs are known exactly, cell by cell.
#
# Method. For a random sample of grid cells in one aquifer:
# Read ThermoGIS depth, thickness, permeability, net-to-gross and
# temperature for the cell;
# Build the doublet with ThermoGIS's PUBLISHED assumptions
# (thermogis.nl/en/doublet-parameters): 30 degC return, pump at 500 m,
# 60 % pump efficiency, skin -1 on both wells, 8.5" wells, roughness
# 1.38 milli-inch, a well-trajectory curvature factor of 1.1;
# Drive the R model to ThermoGIS's own P50 flow rate for that cell;
# Compare the thermal power the R model then produces with ThermoGIS's
# P50 power for the same cell.
#
# What this does and does not test. Matching the flow first means the
# comparison exercises the thermal side -- brine properties, heat capacity,
# wellbore heat loss, the energy balance -- and not the hydraulics.
# ThermoGIS optimises well spacing and pump pressure and publishes neither,
# so the pump pressure the R model needs to reach ThermoGIS's flow is
# reported as a by-product, conditional on an assumed spacing.
#
# Run with:   Rscript doublet_validate_thermogis.R (outputs go to results/ in the working directory)
# ThermoGIS data: TNO-GDN (2025) ThermoGIS v3.0, CC-BY 4.0.

library(BasinmodlR)
ext_dir <- system.file("extdata", package = "BasinmodlR")

# Point this at your own layers to validate against them instead, e.g.
# THERMOGIS_DIR <- "D:/geothermal/thermogis_webmaps_TNO_RD_new"
THERMOGIS_DIR <- file.path(ext_dir, "thermogis")
AQUIFER  <- "SLDN_STACKED"
N_CELLS  <- 60
SALINITY <- 0.12              # NOT in ThermoGIS; see the sensitivity below
SPACING  <- 1300              # NOT in ThermoGIS; only affects pump pressure

OUT <- "results/validation"
FIG <- "results/figures/validation"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

tg <- read_thermogis_aquifer(THERMOGIS_DIR, AQUIFER)
say("ThermoGIS %s: %d layers read", AQUIFER, length(tg))

need <- c("power_p50", "flow_rate_p50", "permeability_p50", "thickness_p50",
          "net_to_gross", "temperature", "depth")
valid <- tg$power_p50$z > 0.5            # skip cells ThermoGIS rates as near-zero
for (.nm in need) {
  valid <- is.finite(tg[[.nm]]$z) & valid
}
idx <- which(valid, arr.ind = TRUE)
say("%d cells with complete data and power above 0.5 MW", nrow(idx))
set.seed(2026)
pick <- idx[sample(nrow(idx), min(N_CELLS, nrow(idx))), , drop = FALSE]
cells <- thermogis_at(tg, tg$power_p50$x[pick[, 1]], tg$power_p50$y[pick[, 2]])

# ThermoGIS's published doublet assumptions
mk_well <- function(nm, tvd, pump) {
  well_spec(nm, section_md = c(500, 1.1 * tvd), section_tvd = c(500, tvd),
            d_inner = inch_to_m(c(8.5, 8.5)),
            roughness = milliinch_to_m(c(1.38, 1.38)),
            d_outer = inch_to_m(8.5), segment_length_target = 100,
            skin = -1, pump_present = pump, pump_depth = 500,
            pump_efficiency = 0.60)
}

run_cell <- function(v, salinity) {
  a <- aquifer_from_thermogis(v, salinity = salinity, well_distance = SPACING,
                              surface_temp = 10)
  tvd <- v$depth + v$thickness_p50 / 2
  d <- doublet_spec(a$aquifer, mk_well("producer", tvd, TRUE),
                    mk_well("injector", tvd, FALSE), a$geotherm,
                    injection_temp = 30, pump_pressure = bar_to_pa(20))
  f <- function(pp) doublet_simulate(d, pump_pressure = pp)$q_vol_pump_m3h -
    v$flow_rate_p50
  hi <- bar_to_pa(200)
  if (f(hi) < 0) {
    return(NULL)
  }
  pp <- stats::uniroot(f, c(bar_to_pa(0.2), hi), tol = 1e3)$root
  r <- doublet_simulate(d, pump_pressure = pp)
  data.frame(x = v$x, y = v$y, depth = v$depth, thickness = v$thickness_p50,
             temperature = v$temperature,
             transmissivity_Dm = v$permeability_p50 * v$thickness_p50 *
               v$net_to_gross / 1000,
             flow_m3h = v$flow_rate_p50,
             power_thermogis = v$power_p50,
             power_r = r$thermal_power_mw,
             production_temp = r$production_temp,
             pump_bar = pa_to_bar(pp), cop = r$cop)
}

t0 <- Sys.time()
rows <- vector("list", nrow(cells))
for (.i_cell in seq_len(nrow(cells))) {
  rows[.i_cell] <- list(tryCatch(run_cell(cells[.i_cell, ], SALINITY), error = function(e) NULL))
}
V <- do.call(rbind, rows)
V$ratio <- V$power_r / V$power_thermogis
say("%d of %d cells solved in %.0f s", nrow(V), nrow(cells),
    as.numeric(difftime(Sys.time(), t0, units = "secs")))

q <- stats::quantile(V$ratio, c(0.05, 0.25, 0.5, 0.75, 0.95))
fit <- stats::lm(power_r ~ power_thermogis, data = V)
say("")
say("R power / ThermoGIS power, at ThermoGIS's own P50 flow:")
say("  median %.3f   interquartile %.3f-%.3f   5-95%% %.3f-%.3f",
    q[3], q[2], q[4], q[1], q[5])
say("  correlation %.5f   slope %.3f   intercept %.3f MW",
    stats::cor(V$power_r, V$power_thermogis), stats::coef(fit)[2],
    stats::coef(fit)[1])
say("  mean absolute difference %.2f MW on a mean of %.1f MW",
    mean(abs(V$power_r - V$power_thermogis)), mean(V$power_thermogis))
say("")
say("Implied pump pressure to reach ThermoGIS's flow at %d m spacing:", SPACING)
say("  median %.0f bar, range %.0f-%.0f bar",
    stats::median(V$pump_bar), min(V$pump_bar), max(V$pump_bar))
utils::write.csv(V, file.path(OUT, "thermogis_comparison.csv"), row.names = FALSE)

# Salinity sensitivity: what effective salinity matches ThermoGIS? ####
say("")
say("Salinity sensitivity on 15 of the cells (ThermoGIS's salinity rule is")
say("depth-dependent and unpublished, so this brackets it):")
sal <- c(0.00, 0.04, 0.08, 0.12, 0.16, 0.20)
sub <- cells[seq_len(min(15, nrow(cells))), ]
S_rows <- vector("list", length(sal))
for (.i_sal in seq_along(sal)) {
  r_rows <- vector("list", nrow(sub))
  for (.i_cell in seq_len(nrow(sub))) {
    r_rows[.i_cell] <- list(tryCatch(run_cell(sub[.i_cell, ], sal[.i_sal]), error = function(e) NULL))
  }
  r <- do.call(rbind, r_rows)
  S_rows[.i_sal] <- list(data.frame(salinity = sal[.i_sal], median_ratio = stats::median(r$power_r / r$power_thermogis),
                                    mean_ratio = mean(r$power_r / r$power_thermogis)))
}
S <- do.call(rbind, S_rows)
print(round(S, 4), row.names = FALSE)
best <- S$salinity[which.min(abs(S$median_ratio - 1))]
say("closest match at an effective salinity of about %.2f kg/kg", best)
utils::write.csv(S, file.path(OUT, "salinity_sensitivity.csv"), row.names = FALSE)

# Figures ####
gd_png(file.path(FIG, "fig_v1_scatter.png"), 1700, 1600)
graphics::par(mar = c(4.4, 4.6, 2.8, 1.2))
lim <- range(c(V$power_r, V$power_thermogis))
graphics::plot(V$power_thermogis, V$power_r, pch = 16, col = "#2166AC",
               xlim = lim, ylim = lim, asp = 1,
               xlab = "ThermoGIS v3.0 P50 power (MW)",
               ylab = "R model power at the same flow (MW)",
               main = sprintf("%s: R port against ThermoGIS, %d cells",
                              AQUIFER, nrow(V)))
graphics::abline(0, 1, lty = 2, col = "grey40")
graphics::legend("topleft", bty = "n", cex = 0.85,
                 legend = c(sprintf("median ratio %.3f", q[3]),
                            sprintf("correlation %.4f",
                                    stats::cor(V$power_r, V$power_thermogis)),
                            "dashed: 1:1"))
grDevices::dev.off()

gd_png(file.path(FIG, "fig_v2_map.png"), 1700, 1700)
G <- tg$power_p50
graphics::par(mar = c(4.4, 4.6, 2.8, 1.2))
graphics::image(G$x / 1000, G$y / 1000, G$z, asp = 1,
                col = grDevices::hcl.colors(30, "YlOrRd", rev = TRUE),
                xlab = "RD x (km)", ylab = "RD y (km)",
                main = sprintf("%s ThermoGIS P50 power, with validation cells",
                               AQUIFER))
cl <- ifelse(abs(V$ratio - 1) < 0.02, "#1A9850",
             ifelse(abs(V$ratio - 1) < 0.05, "#2166AC", "black"))
graphics::points(V$x / 1000, V$y / 1000, pch = 21, bg = cl, col = "white",
                 cex = 1.3, lwd = 0.8)
graphics::legend("bottomright", bty = "n", cex = 0.8, pt.cex = 1.2,
                 pch = 21, pt.bg = c("#1A9850", "#2166AC", "black"),
                 col = "white",
                 legend = c("within 2 %", "within 5 %", "more than 5 % off"))
grDevices::dev.off()

gd_png(file.path(FIG, "fig_v3_salinity.png"), 1700, 1200)
graphics::par(mar = c(4.4, 4.6, 2.8, 1.2))
graphics::plot(S$salinity, S$median_ratio, type = "b", pch = 16, lwd = 2,
               col = "#B2182B", xlab = "assumed brine salinity (kg/kg)",
               ylab = "median R / ThermoGIS power",
               main = "Effect of the unpublished salinity assumption")
graphics::abline(h = 1, lty = 2, col = "grey40")
grDevices::dev.off()

say("")
say("written: %s/*.csv and %s/*.png", OUT, FIG)
