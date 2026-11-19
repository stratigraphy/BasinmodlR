# rank.R -- client-specific scoring

#' Rank screened prospects according to the client's own criteria
#'
#' \itemize{
#' \item \strong{Heat client:} requires the supply temperature to be met;
#'   ranks by saving against the client's alternative heat (per GJ) weighted
#'   by coverage; reports pass/fail on temperature and breakthrough.
#' \item \strong{Network client:} ranks by NPV at the client's heat price, with
#'   pass/fail on the geothermal share and thermal breakthrough.
#' \item \strong{Investor:} ranks by risk-adjusted NPV
#'   (\eqn{E[NPV] - \lambda (E[NPV]-P90_{NPV})}) when Monte Carlo exists, else
#'   by deterministic NPV; flags pass/fail against \code{min_p_success},
#'   \code{min_power_p90_mw} and \code{max_utc_p50}.
#' \item \strong{Report client:} ranks by (P50) unit technical cost.
#' }
#' @param screen a \code{gx_screen}.
#' @param client optional client override (defaults to the screen's own).
#' @return the screen with \code{results} sorted, plus \code{score},
#'   \code{rank} and \code{meets_criteria} columns.
#' @export
rank_prospects <- function(screen, client = screen$client) {
  r <- screen$results
  need <- c("breakthrough_ok", "npv_total", "utc_per_gj", "saving_per_gj", "coverage",
            "utc_per_gj_delivered")
  for (nm in setdiff(need, names(r))) {
    r[[nm]] <- NA
  }
  r$score <- NA_real_
  r$meets_criteria <- FALSE
  ok <- r$status == "ok"
  if (client$type == "network") {
    r$score <- ifelse(ok, r$npv_total, NA)
    r$meets_criteria <- ok & r$breakthrough_ok %in% TRUE & !is.na(r$geothermal_share) &
      r$geothermal_share >= client$min_geo_share
  } else if (client$type == "heat") {
    r$score <- ifelse(ok, r$saving_per_gj * r$coverage, NA)
    r$meets_criteria <- ok & r$breakthrough_ok %in% TRUE & !is.na(r$npv_total) & r$npv_total > 0
  } else if (client$type == "investor") {
    has_mc <- "mc_npv_mean" %in% names(r)
    det <- r$npv_total
    r$score <- if (has_mc) {
      ifelse(is.finite(r$mc_npv_mean),
                                  r$mc_npv_mean - client$risk_aversion *
                                    (r$mc_npv_mean - r$mc_npv_p90), det)
    } else { det }
    r$score[!ok] <- NA
    if (has_mc) {
      r$meets_criteria <- ok & r$breakthrough_ok &
      r$mc_p_success >= client$min_p_success &
      r$mc_power_p90 >= client$min_power_p90_mw & r$mc_utc_p50 <= client$max_utc_p50
    }
    r$meets_criteria[is.na(r$meets_criteria)] <- FALSE
  } else {
    key <- if ("mc_utc_p50" %in% names(r)) {
      ifelse(is.finite(r$mc_utc_p50), r$mc_utc_p50, r$utc_per_gj)
           } else { r$utc_per_gj }
    r$score <- ifelse(ok, -key, NA)
    r$meets_criteria <- ok & r$breakthrough_ok
  }
  o <- order(-r$score, na.last = TRUE)
  r <- r[o, , drop = FALSE]
  r$rank <- ifelse(is.na(r$score), NA, seq_len(nrow(r)))
  rownames(r) <- NULL
  screen$results <- r
  screen
}
