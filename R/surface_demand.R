# 08-demand.R -- client identification and heat demand estimation
#
# Turns a building stock (from OSM or any other source) into a list of
# prospective district-heating clients with annual demand, peak load and an
# hourly load profile.
#
# NO COUNTRY DEFAULTS. Specific demand per square metre, storey counts,
# climate and take-up rates are all user-supplied, because they differ by
# building code vintage, climate zone and market. The demo ships an
# explicitly labelled example table for a German small town; treat it as an
# illustration, not a recommendation.

#' Define building use classes and their demand coefficients
#'
#' One row per use class. The three coefficients that matter are the specific
#' heat demand, the assumed number of storeys where OSM does not state one,
#' and the share of demand that is domestic hot water (which is roughly
#' constant through the year and therefore improves the load factor).
#'
#' @param class character vector of use-class names.
#' @param specific_demand annual useful heat demand per square metre of heated
#'   floor area (kWh/m2/yr). Varies by a factor of five between a passive house
#'   and an unrenovated pre-1919 building; use local building-stock statistics.
#' @param levels assumed storeys when \code{building:levels} is missing.
#' @param dhw_fraction share of annual demand that is hot water (0-1).
#' @param heated_fraction share of gross floor area that is heated (0-1),
#'   accounting for circulation, voids and unheated cellars.
#' @param connect_probability prior probability that a building of this class
#'   connects to the network, used to weight the demand actually contracted.
#' @return a data frame of class \code{gd_demand_table}.
#' @examples
#' demand_table(
#'   class = c("residential", "apartment", "commercial", "public"),
#'   specific_demand = c(140, 110, 120, 130),
#'   levels = c(2, 4, 2, 3),
#'   dhw_fraction = c(0.18, 0.22, 0.08, 0.10),
#'   heated_fraction = c(0.85, 0.85, 0.80, 0.85),
#'   connect_probability = c(0.55, 0.75, 0.60, 0.85))
#' @export
demand_table <- function(class, specific_demand, levels,
                         dhw_fraction, heated_fraction = 0.85,
                         connect_probability = 1) {
  n <- length(class)
  d <- data.frame(
    class = class,
    specific_demand = rep_len(specific_demand, n),
    levels = rep_len(levels, n),
    dhw_fraction = rep_len(dhw_fraction, n),
    heated_fraction = rep_len(heated_fraction, n),
    connect_probability = rep_len(connect_probability, n),
    stringsAsFactors = FALSE)
  stopifnot(all(d$specific_demand > 0), all(d$levels > 0),
            all(d$dhw_fraction >= 0), all(d$dhw_fraction < 1),
            all(d$heated_fraction > 0), all(d$heated_fraction <= 1),
            all(d$connect_probability >= 0), all(d$connect_probability <= 1))
  structure(d, class = c("gd_demand_table", "data.frame"))
}

#' Assign a use class to each building from its OSM tags
#'
#' @param buildings data frame with \code{building}, and optionally
#'   \code{amenity} and \code{shop}, from \code{\link{read_osm_buildings}}.
#' @param rules named list mapping a use class to the OSM \code{building}
#'   values that belong to it, e.g.
#'   \code{list(apartment = c("apartments", "residential"), house = "house")}.
#' @param amenity_rules optional named list mapping a use class to
#'   \code{amenity} values, applied with higher priority than \code{rules}
#'   (a building tagged \code{amenity=school} is a school whatever its
#'   \code{building} value).
#' @param shop_class optional class assigned to anything carrying a
#'   \code{shop} tag, applied between the amenity and building rules.
#' @param default class used when nothing matches.
#' @param exclude OSM \code{building} values to drop entirely (garages, sheds,
#'   barns and the like, which carry no heat demand).
#' @return \code{buildings} with an added \code{class} column, excluded rows
#'   removed.
#' @export
classify_buildings <- function(buildings, rules, amenity_rules = NULL,
                               shop_class = NULL, default = "other",
                               exclude = character()) {
  b <- buildings
  if (length(exclude)) {
    b <- b[!(b$building %in% exclude), , drop = FALSE]
  }
  cls <- rep(default, nrow(b))
  for (nm in names(rules)) {
    cls[b$building %in% rules[[nm]]] <- nm
  }
  if (!is.null(shop_class) && !is.null(b$shop)) {
    cls[nzchar(b$shop)] <- shop_class
  }
  if (!is.null(amenity_rules) && !is.null(b$amenity)) {
    for (nm in names(amenity_rules)) {
      cls[b$amenity %in% amenity_rules[[nm]]] <- nm
    }
  }
  b$class <- cls
  b
}

#' Refine untyped buildings from their footprint size
#'
#' Most OSM buildings in a European town carry only \code{building=yes}. In
#' the Neustadt-Glewe extract that is over 95 percent of them. Treating them
#' all as one class throws away the single most informative attribute that
#' remains -- footprint area, which separates a detached house from an
#' apartment block from a hall with reasonable reliability.
#'
#' This is a heuristic, and it is the largest single source of uncertainty in
#' the demand estimate. Where a municipal building register or a national
#' address-and-building dataset exists, use it instead and skip this step.
#'
#' @param buildings output of \code{\link{classify_buildings}}.
#' @param from the class to refine, normally the untyped fallback.
#' @param breaks footprint-area breakpoints (m2), increasing.
#' @param classes class names, one more than \code{breaks}.
#' @return \code{buildings} with \code{class} refined and a logical
#'   \code{class_inferred} column marking the rows that were guessed.
#' @examples
#' \dontrun{
#'   b <- infer_class_by_size(b, from = "unknown",
#'                            breaks  = c(60, 250, 900),
#'                            classes = c("house", "house", "apartment",
#'                                        "commercial"))
#' }
#' @export
infer_class_by_size <- function(buildings, from, breaks, classes) {
  stopifnot(length(classes) == length(breaks) + 1, !is.unsorted(breaks))
  b <- buildings
  if (is.null(b$class_inferred)) {
    b$class_inferred <- FALSE
  }
  i <- which(b$class == from)
  if (length(i)) {
    k <- findInterval(b$footprint_m2[i], breaks) + 1L
    b$class[i] <- classes[k]
    b$class_inferred[i] <- TRUE
  }
  b
}

#' Peak load of an individual client
#'
#' An individual building peaks harder than the system does: its own
#' full-load hours are shorter than the aggregate's, because its peak is not
#' smeared by diversity. Dividing a single client's annual demand by the
#' SYSTEM full-load hours therefore understates its connection capacity, and
#' then applying a diversity factor on top double-counts the smoothing.
#'
#' Use individual full-load hours here, and let
#' \code{\link{diversified_peak}} bring the aggregate back down. As a sanity
#' check, the diversified sum should land near the system design peak from
#' \code{\link{heat_load_profile}}.
#'
#' @param annual_MWh annual demand of each client.
#' @param individual_full_load_hours full-load hours of a single connection;
#'   commonly 1600-2000 h for dwellings, more for continuous commercial loads.
#' @return peak load per client (kW).
#' @export
client_peak_load <- function(annual_MWh, individual_full_load_hours) {
  annual_MWh * 1000 / individual_full_load_hours
}

#' Estimate heated floor area and annual heat demand per building
#'
#' Floor area is footprint times storeys times the heated fraction; annual
#' demand is floor area times the class specific demand. Where OSM gives
#' \code{building:levels} or \code{height} that is used in preference to the
#' class assumption; height is converted at \code{storey_height} metres.
#'
#' @param buildings output of \code{\link{classify_buildings}}.
#' @param table a \code{gd_demand_table}.
#' @param storey_height metres per storey, used to convert a tagged height.
#' @param max_levels cap on inferred storeys, to stop a mis-tagged mast or
#'   chimney from dominating the study.
#' @return \code{buildings} with \code{levels_used}, \code{floor_area_m2},
#'   \code{demand_MWh_yr} and \code{dhw_fraction} columns.
#' @export
estimate_demand <- function(buildings, table, storey_height = 3.0,
                            max_levels = 12) {
  stopifnot(inherits(table, "gd_demand_table"))
  b <- buildings
  idx <- match(b$class, table$class)
  if (anyNA(idx)) {
    stop("No demand-table row for class(es): ",
       paste(unique(b$class[is.na(idx)]), collapse = ", "))
  }

  lev <- suppressWarnings(as.numeric(b$levels))
  if (!is.null(b$height)) {
    h <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", b$height)))
    from_h <- round(h / storey_height)
    lev[is.na(lev) & is.finite(from_h) & from_h >= 1] <-
      from_h[is.na(lev) & is.finite(from_h) & from_h >= 1]
  }
  lev[is.na(lev) | lev < 1] <- table$levels[idx][is.na(lev) | lev < 1]
  lev <- pmin(lev, max_levels)

  b$levels_used   <- lev
  b$floor_area_m2 <- b$footprint_m2 * lev * table$heated_fraction[idx]
  b$demand_MWh_yr <- b$floor_area_m2 * table$specific_demand[idx] / 1000
  b$dhw_fraction  <- table$dhw_fraction[idx]
  b$connect_probability <- table$connect_probability[idx]
  b
}

#' Describe the local climate for load-profile construction
#'
#' A deliberately small parameterisation: the hourly ambient temperature is
#' approximated by an annual sinusoid. This is enough to generate a realistic
#' load-duration curve, which is what sizes the plant and sets the geothermal
#' coverage. Supply a measured hourly series instead with
#' \code{\link{heat_load_profile}}'s \code{temperature} argument when you have
#' one; nothing else changes.
#'
#' @param t_mean annual mean ambient temperature (degC).
#' @param t_amplitude half the peak-to-peak annual swing (degC), so the coldest
#'   mean day is \code{t_mean - t_amplitude}.
#' @param t_heating_limit ambient temperature above which no space heating is
#'   required (degC); commonly 15 degC in central Europe.
#' @param t_design design (coldest) temperature for plant sizing (degC); the
#'   local standard value, e.g. about -12 degC in north-east Germany.
#' @param coldest_day day of year at which the annual cycle bottoms out.
#' @param t_daily_amplitude half the mean diurnal temperature range (K).
#' @param synoptic_sd standard deviation of weather (synoptic) variability
#'   about the smooth cycle (K). This matters more than it looks: an annual
#'   sinusoid alone never gets near the design temperature, so a model built
#'   on it produces a load-duration curve with no peak, concludes that the
#'   base-load plant covers everything, and silently sizes away the peak
#'   boiler. Cold snaps are what the peak plant exists for.
#' @param synoptic_persistence lag-1 autocorrelation of the weather noise;
#'   around 0.95 at hourly resolution gives realistic multi-day cold spells.
#' @return an object of class \code{gd_climate}.
#' @export
climate_spec <- function(t_mean, t_amplitude, t_heating_limit, t_design,
                         coldest_day = 20, t_daily_amplitude = 3,
                         synoptic_sd = 3.5, synoptic_persistence = 0.95) {
  stopifnot(t_amplitude > 0, t_design < t_heating_limit,
            synoptic_sd >= 0, abs(synoptic_persistence) < 1)
  structure(list(t_mean = t_mean, t_amplitude = t_amplitude,
                 t_heating_limit = t_heating_limit, t_design = t_design,
                 coldest_day = coldest_day,
                 t_daily_amplitude = t_daily_amplitude,
                 synoptic_sd = synoptic_sd,
                 synoptic_persistence = synoptic_persistence),
            class = "gd_climate")
}

#' @rdname climate_spec
#' @param x a \code{gd_climate}.
#' @param n number of hours (8760 for a non-leap year).
#' @param seed random seed for the synoptic term, so that a design is
#'   reproducible. Set \code{synoptic_sd = 0} for a purely deterministic
#'   series.
#' @return \code{hourly_temperature} returns an hourly ambient series (degC):
#'   an annual cycle, a diurnal cycle and a persistent weather anomaly.
#' @export
hourly_temperature <- function(x, n = 8760, seed = 42) {
  stopifnot(inherits(x, "gd_climate"))
  h <- seq_len(n)
  annual <- x$t_mean - x$t_amplitude * cos(2 * pi * (h - x$coldest_day * 24) / n)
  diurnal <- -x$t_daily_amplitude * cos(2 * pi * (h - 4) / 24)
  noise <- numeric(n)
  if (x$synoptic_sd > 0) {
    old <- if (exists(".Random.seed", .GlobalEnv))
    { get(".Random.seed", .GlobalEnv) } else { NULL }
    set.seed(seed)
    phi <- x$synoptic_persistence
    e <- stats::rnorm(n, 0, x$synoptic_sd * sqrt(1 - phi^2))
    noise <- stats::filter(e, phi, method = "recursive")
    noise <- as.numeric(noise)
    if (!is.null(old)) {
      assign(".Random.seed", old, .GlobalEnv)
    }
  }
  annual + diurnal + noise
}

#' Build an hourly heat load profile
#'
#' Space heating is taken proportional to the heating-degree excess
#' \code{max(0, t_heating_limit - t_ambient)}; hot water is a constant base
#' load. The profile is scaled so that its annual sum equals the stated annual
#' demand. The peak is then whatever the design temperature implies, which is
#' the physically correct way round: you do not get to choose both the annual
#' energy and the peak independently.
#'
#' @param annual_MWh total annual heat demand (MWh/yr).
#' @param dhw_fraction share of annual demand that is hot water.
#' @param climate a \code{gd_climate}.
#' @param temperature optional measured hourly ambient series (degC),
#'   overriding the sinusoid.
#' @param network_loss_fraction heat losses in the distribution network as a
#'   fraction of delivered heat; added as a further near-constant base load.
#'   Pass the value computed by \code{\link{network_heat_loss}} divided by
#'   delivered heat, or leave at 0 and account for losses separately.
#' @return an object of class \code{gd_load}: hourly load (kW), the implied
#'   peak, the load-duration curve and the full-load hours.
#' @examples
#' cl <- climate_spec(t_mean = 9.5, t_amplitude = 9.0,
#'                    t_heating_limit = 15, t_design = -12)
#' lp <- heat_load_profile(annual_MWh = 20000, dhw_fraction = 0.2, climate = cl)
#' round(c(peak_kW = lp$peak_kW, flh = lp$full_load_hours))
#' @export
heat_load_profile <- function(annual_MWh, dhw_fraction, climate,
                              temperature = NULL,
                              network_loss_fraction = 0) {
  ta <- if (is.null(temperature)) { hourly_temperature(climate) } else { temperature }
  n  <- length(ta)

  hdd_h <- pmax(0, climate$t_heating_limit - ta)      # degree-hours per hour
  sh_shape <- hdd_h / sum(hdd_h)

  annual_total <- annual_MWh * (1 + network_loss_fraction)
  e_dhw <- annual_total * dhw_fraction
  e_sh  <- annual_total - e_dhw

  load_kw <- (e_dhw / n) * 1000 + e_sh * 1000 * sh_shape

  # load at the design temperature, i.e. the capacity the plant must cover
  design_excess <- max(0, climate$t_heating_limit - climate$t_design)
  peak_kw <- (e_dhw / n) * 1000 +
    e_sh * 1000 * design_excess / sum(hdd_h)

  ldc <- sort(load_kw, decreasing = TRUE)
  structure(list(
    load_kW = load_kw,
    ldc_kW = ldc,
    temperature = ta,
    peak_kW = peak_kw,
    max_hourly_kW = max(load_kw),
    min_temperature = min(ta),
    annual_MWh = annual_total,
    full_load_hours = annual_total * 1000 / peak_kw,
    climate = climate
  ), class = "gd_load")
}

#' @export
print.gd_load <- function(x, ...) {
  cat(sprintf("<gd_load> %.0f MWh/yr | design peak %.0f kW (%.0f full-load hours)\n",
              x$annual_MWh, x$peak_kW, x$full_load_hours))
  cat(sprintf("          coldest modelled hour %.1f degC, peak in the series %.0f kW\n",
              x$min_temperature, x$max_hourly_kW))
  invisible(x)
}

#' Energy covered by a base-load plant of a given capacity
#'
#' Integrates the load-duration curve up to \code{capacity_kW}. This is the
#' calculation that decides how much of the year a geothermal doublet can
#' carry and how much must come from the peak boiler -- and why a doublet
#' sized at 30-50 percent of peak typically still delivers 70-90 percent of
#' annual energy.
#'
#' @param load a \code{gd_load}.
#' @param capacity_kW base-load capacity (kW).
#' @return a named vector: energy from base load and peak plant (MWh/yr), the
#'   base-load share, its full-load hours, and the hours per year the peak
#'   plant runs.
#' @examples
#' cl <- climate_spec(9.5, 9, 15, -12)
#' lp <- heat_load_profile(20000, 0.2, cl)
#' round(base_load_coverage(lp, 3000), 2)
#' @export
base_load_coverage <- function(load, capacity_kW) {
  stopifnot(inherits(load, "gd_load"))
  base <- pmin(load$load_kW, capacity_kW)
  peak <- load$load_kW - base
  c(base_MWh = sum(base) / 1000,
    peak_MWh = sum(peak) / 1000,
    base_share = sum(base) / sum(load$load_kW),
    base_full_load_hours = sum(base) / capacity_kW,
    peak_operating_hours = sum(peak > 0))
}

#' Screen prospective clients
#'
#' Applies the filters a developer actually uses: minimum annual demand per
#' connection, allowed use classes, and distance from the plant.
#'
#' @param buildings output of \code{\link{estimate_demand}}.
#' @param min_demand_MWh drop buildings below this annual demand.
#' @param classes optional character vector of use classes to keep.
#' @param plant_xy optional length-2 vector \code{c(x, y)}; with
#'   \code{max_distance_m}, drops buildings beyond that straight-line radius.
#' @param max_distance_m radius filter (m).
#' @param apply_take_up if \code{TRUE}, multiply each building's demand by its
#'   \code{connect_probability} to give expected contracted demand rather than
#'   technical potential. Keeping both is useful: the first sizes the network,
#'   the second sizes the revenue.
#' @return the filtered buildings, with \code{demand_contracted_MWh_yr} added.
#' @export
select_clients <- function(buildings, min_demand_MWh = 0, classes = NULL,
                           plant_xy = NULL, max_distance_m = NULL,
                           apply_take_up = TRUE) {
  b <- buildings
  if (!is.null(classes)) {
    b <- b[b$class %in% classes, , drop = FALSE]
  }
  b <- b[b$demand_MWh_yr >= min_demand_MWh, , drop = FALSE]
  if (!is.null(plant_xy) && !is.null(max_distance_m)) {
    d <- sqrt((b$x - plant_xy[1])^2 + (b$y - plant_xy[2])^2)
    b <- b[d <= max_distance_m, , drop = FALSE]
  }
  b$demand_contracted_MWh_yr <- if (apply_take_up)
  { b$demand_MWh_yr * b$connect_probability } else { b$demand_MWh_yr }
  b
}

#' Linear heat density
#'
#' Annual heat sold per metre of trench. The single most used screening number
#' in district-heating planning: schemes below roughly 1.5 MWh/(m yr) rarely
#' pay for their pipes, and above about 3 they are usually comfortable. Those
#' thresholds are market- and cost-specific, so they are not enforced here.
#'
#' @param annual_MWh heat delivered per year (MWh).
#' @param trench_length_m total route length of the network (m).
#' @return MWh per metre per year.
#' @export
linear_heat_density <- function(annual_MWh, trench_length_m) {
  annual_MWh / trench_length_m
}

#' Peak load of a group of clients, allowing for diversity
#'
#' Individual peaks never coincide. The simultaneity (diversity) factor
#' reduces the aggregate peak and is what stops a network being sized for the
#' arithmetic sum of all connections. A common engineering form is used:
#' \deqn{f = f_\infty + (1 - f_\infty) / n^{a}}
#' falling from 1 for a single client towards \code{f_inf} for many.
#'
#' @param peaks_kW vector of individual peak loads.
#' @param f_inf asymptotic simultaneity factor for a large number of clients.
#' @param a exponent controlling how fast the factor falls.
#' @return a named vector with the summed and diversified peak, and the factor.
#' @export
diversified_peak <- function(peaks_kW, f_inf = 0.62, a = 0.6) {
  n <- length(peaks_kW)
  f <- if (n <= 1) { 1 } else { f_inf + (1 - f_inf) / n^a }
  c(sum_kW = sum(peaks_kW), factor = f, diversified_kW = sum(peaks_kW) * f)
}


#' Scale demand by construction period
#'
#' Specific heat demand depends far more on when a building was built (and
#' whether it has since been insulated) than on what it is used for. Where the
#' data carry a construction year -- in the Netherlands nearly every OSM
#' building does, via the BAG import, as \code{start_date} -- this multiplies
#' each building's demand by a factor for its construction period.
#'
#' @param buildings output of \code{\link{estimate_demand}}.
#' @param breaks construction-year breakpoints, increasing, e.g.
#'   \code{c(1945, 1975, 1992, 2006, 2015)}.
#' @param factors multipliers, one more than \code{breaks}; 1 means "as the
#'   demand table says". Buildings without a usable year get factor 1.
#' @param year_col column holding the year (first four digits are used, so
#'   OSM values such as "1966-05" work).
#' @return \code{buildings} with \code{year}, \code{age_factor} and an
#'   adjusted \code{demand_MWh_yr}.
#' @export
adjust_demand_by_age <- function(buildings, breaks, factors,
                                 year_col = "start_date") {
  stopifnot(length(factors) == length(breaks) + 1, !is.unsorted(breaks))
  b <- buildings
  yr <- suppressWarnings(as.integer(substr(as.character(b[[year_col]]), 1, 4)))
  yr[!is.finite(yr) | yr < 1200 | yr > 2100] <- NA
  f <- rep(1, nrow(b))
  ok <- !is.na(yr)
  f[ok] <- factors[findInterval(yr[ok], breaks) + 1L]
  b$year <- yr
  b$age_factor <- f
  b$demand_MWh_yr <- b$demand_MWh_yr * f
  b
}
