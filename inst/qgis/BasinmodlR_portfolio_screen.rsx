##BasinmodlR=group
##Geothermal portfolio screening (nationwide)=name
##Client_layers=multiple vector
##Client_group_names=optional string
##Demand_fields=string
##Demand_units=string MWh
##Full_load_hours=string 6000
##Required_supply_temp_C=string 60
##Possible_doublet_site=string yes
##Client_id_fields=optional string
##ThermoGIS_folder=folder
##Aquifers_comma_separated=optional string
##Exclude_layers=optional multiple vector
##Exclude_names=optional string
##Exclude_buffers_m=optional string
##Flag_layers=optional multiple vector
##Flag_names=optional string
##Flag_buffers_m=optional string
##Require_layers=optional multiple vector
##Require_names=optional string
##Require_mode=enum literal any;all
##Min_power_MWth=number 3
##Max_cost_EUR_per_GJ=number 30
##Min_permeability_mD=number 100
##Min_share_of_doublet=number 0.25
##Group_radius_m=number 500
##Min_pooled_demand_MW=number 0
##Best_geology_search_radius_m=number 0
##Require_all_criteria_in_one_layer=boolean FALSE
##Injection_temp_C=number 30
##Output_clients=output vector
##Output_gpkg=output file gpkg
##Output_report=output html

# Portfolio screening after Arts (2018), made generic: any number of client groups (any sector) pooled together,
# any number of constraint layers that exclude, flag or require. Comma-separated settings are given one per layer
# in the order of the layers; a single value applies to all. Requires the R packages BasinmodlR, sf, terra.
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
# client groups
n <- length(Client_layers)
if (!n) {
  stop("Select at least one client layer.")
}
nm  <- split_n(Client_group_names, n, sprintf("group_%d", seq_len(n)), "Client group names")
dem <- split_n(Demand_fields, n, NA, "Demand fields")
un  <- split_n(Demand_units, n, "MWh", "Demand units")
hrs <- as.numeric(split_n(Full_load_hours, n, "6000", "Full-load hours"))
tmp <- as.numeric(split_n(Required_supply_temp_C, n, "60", "Required supply temperature"))
sit <- tolower(split_n(Possible_doublet_site, n, "yes", "Possible doublet site")) %in% c("yes", "y", "true", "1", "ja")
idf <- if (has(Client_id_fields)) { split_n(Client_id_fields, n, "", "Client id fields") } else { rep("", n) }
groups <- vector("list", n)
for (i in seq_len(n)) {
  d <- dem[i]
  dn <- suppressWarnings(as.numeric(d))
  groups[i] <- list(client_layer(Client_layers[[i]], if (is.na(dn)) { d } else { dn }, un[i], group = nm[i],
                                 id_field = if (nzchar(idf[i])) { idf[i] } else { NULL }, hours = hrs[i], min_temp_c = tmp[i], site = sit[i]))
}
# constraint layers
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
  add(Flag_layers, Flag_names, Flag_buffers_m, "flag", "flag")
}
if (has(Require_layers)) {
  add(Require_layers, Require_names, NULL, "require", "require")
}
zones <- if (length(cons)) { exclusion_zones(cons, crs = "EPSG:28992") } else { list() }
aq <- if (has(Aquifers_comma_separated)) { trimws(strsplit(Aquifers_comma_separated, ",")[[1]]) } else { NULL }
x <- screen_clients_gis(groups, ThermoGIS_folder, zones = zones, require_mode = Require_mode, sector = "custom",
        min_temp_c = min(tmp), min_mwth = Min_power_MWth, max_utc = Max_cost_EUR_per_GJ,
        min_perm_md = Min_permeability_mD, min_share = Min_share_of_doublet, group_radius_m = Group_radius_m,
        min_group_mw = Min_pooled_demand_MW, same_layer = Require_all_criteria_in_one_layer,
        search_radius_m = Best_geology_search_radius_m, t_inj = Injection_temp_C, aquifers = aq,
        file = Output_gpkg)
print(x)
Output_clients <- st_read(Output_gpkg, layer = "clients", quiet = TRUE)
render_client_screen_report(x, Output_report)
