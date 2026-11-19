# Portfolio screen of REAL open greenhouse data: Top10NL "kas, warenhuis" polygons (PDOK, open) merged to holdings.
# Usage: Rscript national_screen_greenhouses.R <thermogis_folder> <restriction_folder> <outdir> [holdings.rds]
args <- commandArgs(TRUE)
tg <- args[1]
rl <- args[2]
out <- args[3]
dir.create(out, FALSE, TRUE)
suppressMessages({
  library(BasinmodlR)
  library(sf)
})
if (length(args) >= 4 && file.exists(args[4])) {
  h <- readRDS(args[4])
} else {
  areas <- list(Westland = c(4.10, 51.93, 4.36, 52.05), Oostland = c(4.45, 51.96, 4.62, 52.07), Aalsmeer = c(4.68, 52.19, 4.82, 52.30),
                Bollenstreek = c(4.40, 52.18, 4.58, 52.32))
  gh <- vector("list", length(areas))
  names(gh) <- names(areas)
  for (i in seq_along(areas)) {
    gh[i] <- list(read_top10nl_greenhouses(areas[[i]]))
  }
  gh <- do.call(rbind, gh)
  h <- greenhouse_holdings(gh)
}
zones <- list(
  induced_quakes = file.path(rl, "aardbevingen/aarbevingen_induced_RD_New.shp"),
  licence_existing = file.path(rl, "Exploratie vergunningen - nlog/vergunningen_bestaand_Mei_2018_RD_new.shp"),
  licence_applied = file.path(rl, "Exploratie vergunningen - nlog/vergunningen_aangevraagd_Mei_2018_RD_new.shp"),
  natura2000 = file.path(rl, "Nederland beschermde gebieden/natuur_shp/natura 2000.shp"),
  national_park = file.path(rl, "Nederland beschermde gebieden/natuur_shp/nationale_parken.shp"))
run <- function(...) screen_clients_gis(h, tg, demand_field = "annual_MWh", id_field = "id", zones = zones,
                                        sector = "greenhouse", ...)
res <- list(`licences excluded` = run(licence_mode = "exclude"),
            `licences allowed (partners)` = run(licence_mode = "include"),
            `+ best geology within 1 km` = run(licence_mode = "exclude", search_radius_m = 1000),
            `all criteria in one layer` = run(licence_mode = "exclude", same_layer = TRUE))
res_names <- names(res)
summ <- vector("list", length(res_names))
for (i in seq_along(res_names)) {
  n <- res_names[i]
  summ[[i]] <- data.frame(variant = n, pass = sum(res[[n]]$passes),
                          demand_mw = round(sum(res[[n]]$demand_mw[res[[n]]$passes]), 1),
                          glass_ha = round(sum(h$area_m2[match(res[[n]]$id[res[[n]]$passes], h$id)]) / 1e4))
}
summ <- do.call(rbind, summ)
print(summ)
print(res[[1]])
saveRDS(list(res = res, summ = summ, holdings = h), file.path(out, "greenhouse_screen.rds"))
write_client_screen_gis(res[[1]], file.path(out, "greenhouse_screen.gpkg"))
render_client_screen_report(res[[1]], file.path(out, "greenhouse_screen_report.html"))
