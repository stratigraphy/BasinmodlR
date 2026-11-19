#' Launch the Shiny application
#' @param ... passed to \code{shiny::runApp}.
#' @export
run_app <- function(...) {
  for (p in c("shiny", "bslib", "DT", "plotly")) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop("Package '", p, "' is required for the app.")
    }
  }
  dir <- system.file("app", package = "BasinmodlR")
  if (!nzchar(dir)) {
    dir <- "inst/app"
  }
  shiny::runApp(dir, ...)
}
