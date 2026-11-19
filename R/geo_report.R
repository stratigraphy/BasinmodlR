# report.R -- client deliverables

#' Render a client report
#'
#' Produces an HTML (or Word / PDF via pandoc) report for the screened client:
#' client brief, method and assumptions, ranked table, maps/plots, detail of
#' the top prospects (with Monte Carlo when available) and limitations.
#'
#' @param screen a \code{gx_screen}, ideally passed through \code{\link{rank_prospects}}.
#' @param file output file path.
#' @param format \code{"html"}, \code{"docx"} or \code{"pdf"}.
#' @param top_n number of prospects described in detail.
#' @param title,author override report title / author.
#' @return the output file path, invisibly.
#' @export
render_client_report <- function(screen, file = "BasinmodlR_report.html",
                                 format = c("html", "docx", "pdf"), top_n = 3,
                                 title = NULL, author = NULL) {
  stopifnot(inherits(screen, "gx_screen"))
  if (!requireNamespace("rmarkdown", quietly = TRUE)) {
    stop("Package 'rmarkdown' is required.")
  }
  format <- match.arg(format)
  if (is.null(screen$results$rank) || !"rank" %in% names(screen$results)) {
    screen <- rank_prospects(screen)
  }
  tmpl <- system.file("report", "client_report.Rmd", package = "BasinmodlR")
  if (!nzchar(tmpl)) {
    tmpl <- file.path("inst", "report", "client_report.Rmd")
  }
  cl <- screen$client
  if (is.null(title)) {
    title <- if (!is.null(cl$project)) { cl$project } else
    { paste("Geothermal exploration screening for", cl$name) }
  }
  if (is.null(author)) {
    author <- if (!is.null(cl$author)) { cl$author } else { "BasinmodlR" }
  }
  work <- tempfile("gxrep")
  dir.create(work)
  file.copy(tmpl, file.path(work, "report.Rmd"))
  out_fmt <- switch(format, html = rmarkdown::html_document(toc = TRUE, theme = "flatly",
                                                            self_contained = TRUE),
                    docx = rmarkdown::word_document(toc = TRUE),
                    pdf = rmarkdown::pdf_document(toc = TRUE))
  env <- new.env(parent = globalenv())
  env$screen <- screen
  env$top_n <- top_n
  env$rep_title <- title
  env$rep_author <- author
  out <- rmarkdown::render(file.path(work, "report.Rmd"), output_format = out_fmt,
                           output_file = basename(file), envir = env, quiet = TRUE,
                           intermediates_dir = work)
  dir.create(dirname(normalizePath(file, mustWork = FALSE)), showWarnings = FALSE, recursive = TRUE)
  file.copy(out, file, overwrite = TRUE)
  invisible(normalizePath(file))
}
