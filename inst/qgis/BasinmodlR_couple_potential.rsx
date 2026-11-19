##BasinmodlR=group
##Geothermal 2 - couple potential to clients (find paying projects)=name
##Potential_GeoPackage=file
##Client_layers=multiple vector
##Client_group_names=optional string
##Demand_fields=string
##Demand_units=string MWh
##Full_load_hours=string 6000
##Required_supply_temp_C=string 60
##Return_temp_C=string 35
##Heat_price_EUR_GJ=string 12
##Client_id_fields=optional string
##Exclude_layers=optional multiple vector
##Exclude_names=optional string
##Exclude_buffers_m=optional string
##Flag_layers=optional multiple vector
##Flag_names=optional string
##Require_layers=optional multiple vector
##Require_names=optional string
##Require_mode=enum literal any;all
##Cluster_radius_m=number 1000
##Max_pipeline_m=number 3000
##Min_doublet_spacing_m=number 1500
##Investor=enum literal project_finance;grower;utility;public_heat;pretax
##SDE_plus_plus=boolean TRUE
##SDE_correction_EUR_kWh=number 0.0273
##SDE_basisbedrag_EUR_kWh_0_auto=number 0
##Cost_of_capital_0_default=number 0
##Lifetime_years_0_default=number 0
##Electricity_EUR_MWh=number 80
##Pipeline_EUR_per_m=number 1000
##Output_projects=output vector
##Output_gpkg=output file gpkg
##Output_report=output html

# PART 2 of the two-part model: couple the subsurface potential (from tool 1) to any client groups and find which
# aquifer, location and demand together make a project with a positive NPV. Constraint layers act on the DOUBLET
# location. Per-layer settings are comma-separated in layer order (one value = all layers).
library(BasinmodlR)
library(sf)
has <- function(x) !is.null(x) && length(x) > 0 && !(is.character(x) && (is.na(x[1]) || !nzchar(trimws(x[1]))))
split_n <- function(s, n, default, what) {
  v <- if (has(s)) { trimws(strsplit(s, ",")[[1]]) } else { character() }
  v <- v[nzchar(v)]
  if (!length(v)) {
    v <- default
  }
  if (length(v) == 1) {
    v <- rep(v, n)
  }
  if (length(v) != n) {
    stop(sprintf("%s: give one value, or one per layer (%d layers, %d values).", what, n, length(v)))
  }
  v
}
pot <- read_potential(Potential_GeoPackage)
n <- length(Client_layers)
if (!n) {
  stop("Select at least one client layer.")
}
nm <- split_n(Client_group_names, n, sprintf("group_%d", seq_len(n)), "Client group names")
dem <- split_n(Demand_fields, n, NA, "Demand fields")
un <- split_n(Demand_units, n, "MWh", "Demand units")
hrs <- as.numeric(split_n(Full_load_hours, n, "6000", "Full-load hours"))
tmp <- as.numeric(split_n(Required_supply_temp_C, n, "60", "Required supply temperature"))
ret <- as.numeric(split_n(Return_temp_C, n, "35", "Return temperature"))
prc <- as.numeric(split_n(Heat_price_EUR_GJ, n, "12", "Heat price"))
idf <- if (has(Client_id_fields)) { split_n(Client_id_fields, n, "", "Client id fields") } else { rep("", n) }
groups <- vector("list", n)
for (i in seq_len(n)) {
  d <- dem[i]
  dn <- suppressWarnings(as.numeric(d))
  groups[i] <- list(client_layer(Client_layers[[i]], if (is.na(dn)) { d } else { dn }, un[i], group = nm[i],
                                 id_field = if (nzchar(idf[i])) { idf[i] } else { NULL },
                                 hours = hrs[i], min_temp_c = tmp[i], return_temp_c = ret[i], price_eur_gj = prc[i]))
}
cons <- list()
add <- function(layers, names, bufs, action, prefix) {
  k <- length(layers)
  if (!k) {
    return(invisible())
  }
  nn <- split_n(names, k, sprintf("%s_%d", prefix, seq_len(k)), paste(prefix, "names"))
  bb <- as.numeric(split_n(bufs, k, "0", paste(prefix, "buffers")))
  for (i in seq_len(k)) {
    cons[[length(cons) + 1]] <<- constraint_layer(layers[[i]], nn[i], action, bb[i])
  }
}
if (has(Exclude_layers)) {
  add(Exclude_layers, Exclude_names, Exclude_buffers_m, "exclude", "exclude")
}
if (has(Flag_layers)) {
  add(Flag_layers, Flag_names, NULL, "flag", "flag")
}
if (has(Require_layers)) {
  add(Require_layers, Require_names, NULL, "require", "require")
}
e <- do.call(project_economics, utils::modifyList(unclass(attr(pot, "economics")),
       list(elec_price = Electricity_EUR_MWh, pipe_eur_m = Pipeline_EUR_per_m)))
inv <- investor_profile(Investor)
if (Cost_of_capital_0_default > 0) {
  if (inv$decision == "equity") {
    inv$cost_of_equity <- Cost_of_capital_0_default
  } else {
    inv$wacc <- Cost_of_capital_0_default
  }
  e$discount_rate <- Cost_of_capital_0_default
}
if (Lifetime_years_0_default > 0) {
  inv$lifetime <- Lifetime_years_0_default
  e$lifetime <- Lifetime_years_0_default
}
sde <- if (isTRUE(SDE_plus_plus)) {
  sde_scheme(basis_eur_kwh = if (SDE_basisbedrag_EUR_kWh_0_auto > 0) { SDE_basisbedrag_EUR_kWh_0_auto } else { NULL },
                                             correction_eur_kwh = SDE_correction_EUR_kWh)
} else { NULL }
print(inv)
x <- couple_potential(pot, groups, zones = if (length(cons)) { cons } else { NULL }, require_mode = Require_mode, economics = e,
                      investor = inv, sde = sde,
                      cluster_radius_m = Cluster_radius_m, max_pipe_m = Max_pipeline_m,
                      min_doublet_spacing_m = Min_doublet_spacing_m, progress = TRUE)
print(x)
write_coupling_gis(x, Output_gpkg)
render_coupling_report(x, Output_report)
Output_projects <- if (!is.null(x$projects)) { st_read(Output_gpkg, layer = "projects", quiet = TRUE) } else
  { st_read(Output_gpkg, layer = "clients", quiet = TRUE) }
