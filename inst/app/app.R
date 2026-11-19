library(shiny)
library(bslib)
library(DT)
library(plotly)
library(BasinmodlR)

num <- function(id, lab, val, ...) numericInput(id, lab, val, ...)

ui <- page_navbar(
  title = "BasinmodlR", theme = bs_theme(bootswatch = "flatly"),
  nav_panel("1 Client",
    layout_columns(col_widths = c(4, 8),
      card(card_header("Client type"),
        radioButtons("ctype", NULL, c("Heat-demand client" = "heat",
                                      "Heat-network client (buildings + streets from GIS files)" = "network",
                                      "Licence / investment client" = "investor",
                                      "Consultancy report" = "report")),
        textInput("cname", "Client name", "Client")),
      card(card_header("Client parameters"), uiOutput("client_ui")))),
  nav_panel("2 Prospects",
    layout_columns(col_widths = c(4, 8),
      card(card_header("Input"),
        radioButtons("pmode", NULL, c("Demo basin (synthetic)" = "demo",
                                      "Single site" = "site",
                                      "Gridded map (CSV)" = "grid",
                                      "Boreholes (CSV) -> interpolated grid" = "bh",
                                      "Prospect points (GeoPackage / GeoJSON, projected CRS)" = "gis")),
        conditionalPanel("input.pmode == 'gis'", fileInput("pgis", "Prospect layer"),
          helpText("Needs top_depth, thickness, permeability_md; missing ntg, salinity_ppm, surface_temp, gradient_c_km are filled with defaults (1, 100000, 10, 31).")),
        conditionalPanel("input.pmode == 'site'", uiOutput("site_ui")),
        conditionalPanel("input.pmode == 'grid' || input.pmode == 'bh'",
          fileInput("pfile", "CSV file"),
          helpText("Columns: x, y, top_depth, thickness, permeability_md, ntg, salinity_ppm, surface_temp, gradient_c_km. ",
                   "Boreholes may give bht_temp + bht_depth instead of gradient_c_km."),
          conditionalPanel("input.pmode == 'bh'",
            num("bh_n", "Interpolation grid cells per side", 10, min = 3, max = 40),
            num("bh_maxd", "Max distance to nearest borehole (m)", 15000)))),
      card(card_header("Prospects"), plotlyOutput("pmap", height = 320), DTOutput("ptab")))),
  nav_panel("3 Design & economics",
    layout_columns(col_widths = c(6, 6),
      card(card_header("Wells & operation"),
        selectInput("op", "Operation", c("Fixed pump pressure" = "pressure", "Target COP" = "cop")),
        conditionalPanel("input.op == 'pressure'", num("pbar", "Pump pressure (bar)", 20)),
        conditionalPanel("input.op == 'cop'", num("cop", "Target COP", 20),
                         num("pmin", "Min pressure (bar)", 2), num("pmax", "Max pressure (bar)", 60)),
        num("skp", "Skin, producer", 2), num("ski", "Skin, injector", 0.5),
        num("pdepth", "Pump depth (m)", 500), num("peff", "Pump efficiency", 0.6, min = 0.1, max = 1),
        num("dist", "Initial well spacing (m)", 1500),
        checkboxInput("autosp", "Increase spacing to avoid thermal breakthrough", TRUE),
        num("life_sp", "Breakthrough lifetime (yr)", 30)),
      card(card_header("Economics (illustrative defaults - replace with local values)"),
        num("wc2", "Well cost c2 (per m^2, M)", 2.2e-7), num("wc1", "c1 (per m, M)", 7e-4),
        num("wc0", "c0 (M)", 2.5e-2), num("wsc", "Cost scaling", 1.5),
        num("hxf", "Heat exchanger fixed (M)", 0.3), num("hxm", "Heat exchanger per MW (M)", 0.1),
        num("cpump", "Pump capex (M)", 0.5), num("coth", "Other capex (M)", 1.0),
        num("opexf", "Fixed OPEX (fraction of capex)", 0.05), num("elec", "Electricity price (per kWh)", 0.10),
        num("tax", "Tax rate", 0.25), num("disc", "Discount rate", 0.07),
        num("life", "Project lifetime (yr)", 30), num("drill", "Drilling years", 2)))),
  nav_panel("4 Run",
    card(card_header("Screening run"),
      layout_columns(col_widths = c(3, 3, 3, 3),
        num("mcn", "Monte Carlo realisations (0 = off)", 0, min = 0, max = 1000),
        num("mctop", "MC for top N prospects", 5, min = 1),
        num("cores", "CPU cores", 1, min = 1, max = 16),
        div(style = "margin-top:28px", actionButton("run", "Run screening", class = "btn-primary btn-lg"))),
      verbatimTextOutput("runlog"))),
  nav_panel("5 Results",
    layout_columns(col_widths = c(7, 5),
      card(card_header("Map"), plotlyOutput("rmap", height = 420)),
      card(card_header("Selected prospect"), uiOutput("sel_ui"), plotOutput("mcplot", height = 260))),
    card(card_header("Ranked prospects"), DTOutput("rtab"),
      div(downloadButton("dl_csv", "Results CSV"),
          selectInput("repfmt", NULL, c("html", "docx", "pdf"), width = "100px"),
          downloadButton("dl_rep", "Client report"),
          downloadButton("dl_gpkg", "Network layers for QGIS (GPKG)")))),
  nav_panel("6 Layers",
    layout_columns(col_widths = c(4, 8),
      card(card_header("A layer at depth"),
        radioButtons("lmode", NULL, c("Layer table (1-D, CSV or example)" = "tab", "Raster maps (GeoTIFF)" = "ras")),
        conditionalPanel("input.lmode == 'tab'",
          fileInput("lfile", "CSV with columns top_depth and thickness or base_depth (+ optional lithology, porosity, permeability_md, temperature, uplift_m)"),
          actionButton("lex", "Load example column")),
        conditionalPanel("input.lmode == 'ras'",
          fileInput("r_depth", "Depth to top (m) *required*"), fileInput("r_base", "Depth to base (m): thickness = base - top"), fileInput("r_thk", "Thickness (m), takes precedence"),
          num("thk_const", "Thickness if no raster (m)", 80),
          fileInput("r_lith", "Lithology codes raster"),
          layout_columns(textInput("c1", "Code 1", "sandstone"), textInput("c2", "Code 2", "shaly_sandstone"), textInput("c3", "Code 3", "shale")),
          fileInput("r_phi", "Porosity (fraction)"), fileInput("r_perm", "Permeability (mD)"),
          fileInput("r_temp", "Temperature (degC)"), fileInput("r_upl", "Uplift (m)")),
        hr(),
        selectInput("llith", "Default lithology (when none given)", c("sandstone", "shaly_sandstone", "shale", "chalk")),
        num("lgrad", "Temperature gradient (degC/km)", 31), num("lts", "Surface temp (degC)", 10),
        num("lsal", "Salinity (ppm)", 1e5), num("linj", "Injection temp (degC)", 40),
        num("lpump", "Pump pressure (bar)", 20),
        selectInput("leng", "Engine (maps)", c("calibrated", "fast", "full")),
        actionButton("lrun", "Calculate potential", class = "btn-primary")),
      navset_card_tab(
        nav_panel("Summary", verbatimTextOutput("lsum"), plotOutput("lcol", height = 300)),
        nav_panel("Map", selectInput("lfield", NULL, c("power_mw", "power_low_mw", "power_high_mw"), width = "200px"),
                  plotOutput("lmap", height = 420), downloadButton("ldl", "GeoTIFFs (zip)")),
        nav_panel("Table", DTOutput("ltab"))))),
  nav_panel("7 Portfolio",
    layout_columns(col_widths = c(4, 8),
      card(card_header("Portfolio screening: any client groups, any constraint layers"),
        fileInput("pf_clients", "Client layers, one file per group (GeoPackage, GeoJSON, or CSV with x,y in RD New)", multiple = TRUE),
        uiOutput("pf_groups"),
        textInput("pf_folder", "ThermoGIS download folder (on this computer)", ""),
        textInput("pf_aq", "Aquifers (comma separated, empty = all)", ""),
        fileInput("pf_zones", "Constraint layers (any number; set what each does below)", multiple = TRUE),
        uiOutput("pf_zone_ui"),
        selectInput("pf_req", "With several 'require' layers, inside", c("any of them" = "any", "all of them" = "all")),
        layout_columns(num("pf_p", "Min power (MWth)", 3), num("pf_mg", "Min pooled demand (MW)", 0)),
        layout_columns(num("pf_u", "Max cost (EUR/GJ)", 30), num("pf_k", "Min perm (mD)", 100)),
        layout_columns(num("pf_s", "Min share of doublet", 0.25), num("pf_g", "Group radius (m)", 500)),
        num("pf_search", "Best-geology search radius (m, 0 = off)", 0),
        checkboxInput("pf_same", "All criteria in one layer (stricter)", FALSE),
        num("pf_inj", "Injection temp (degC)", 30),
        actionButton("pf_run", "Screen portfolio", class = "btn-primary")),
      navset_card_tab(
        nav_panel("Funnel", verbatimTextOutput("pf_sum"), plotOutput("pf_map", height = 420)),
        nav_panel("Clients", DTOutput("pf_tab")),
        nav_panel("Download", downloadButton("pf_gpkg", "GeoPackage for QGIS"), downloadButton("pf_html", "HTML summary"))))))

server <- function(input, output, session) {
  sc <- reactiveVal(NULL)

  output$client_ui <- renderUI({
    switch(input$ctype,
      heat = tagList(layout_columns(col_widths = c(4, 4, 4),
        num("hx", "Client x (m)", 12000), num("hy", "Client y (m)", 20000),
        num("peak", "Peak demand (MW)", 12), num("gwh", "Annual demand (GWh)", 50),
        num("tsup", "Supply temp (C)", 65), num("tret", "Return temp (C)", 35),
        num("appr", "HX approach (K)", 3), num("maxd", "Max doublets", 3, min = 1),
        num("cov", "Target coverage (0-1)", 0.8, min = 0.1, max = 1),
        num("pcost", "Pipeline cost (M/km)", 1.0), num("ploss", "Pipe temp loss (K/km)", 0.2),
        num("plossf", "Pipe heat loss (fraction/km)", 0.005),
        num("hprice", "Heat price paid (per GJ)", 14), num("alt", "Alternative heat cost (per GJ)", 30))),
      network = tagList(
        helpText("Heat demand at the surface is coupled to the subsurface: demand per building, a network routed on the streets, a transmission main from every prospect, sizing, cost. Buildings, streets and prospects must share one projected CRS."),
        layout_columns(col_widths = c(6, 6), fileInput("nb", "Buildings (GeoPackage / GeoJSON)"), fileInput("ns", "Streets (GeoPackage / GeoJSON)")),
        layout_columns(col_widths = c(3, 3, 3, 3), num("nplx", "Energy centre x (blank = automatic)", NA), num("nply", "Energy centre y", NA),
          num("ntsup", "Supply temp (C)", 75), num("ntret", "Return temp (C) -> injection = return + approach", 40),
          num("nappr", "HX approach (K)", 4), num("ncap", "Doublet capacity that limits the market (kW, 0 = off)", 7000),
          num("ngeo", "Geothermal share of peak", 0.55), num("nmax", "Max distance from centre (m)", 2000),
          num("nhp", "Heat price (per GJ)", 30), num("nfuel", "Fuel price (per GJ)", 45))),
      investor = layout_columns(col_widths = c(4, 4, 4),
        num("hurdle", "Hurdle rate", 0.08), num("psucc", "Min P(NPV>0)", 0.5),
        num("pw90", "Min P90 power (MW)", 1), num("utc50", "Max P50 UTC (per GJ)", 35),
        num("hprice", "Heat price (per GJ)", 14), num("tinj", "Injection temp (C)", 35),
        num("hrs", "Full-load hours", 6000), num("risk", "Risk aversion", 0.5)),
      report = layout_columns(col_widths = c(4, 4, 4),
        textInput("proj", "Project title", "Geothermal screening"), textInput("auth", "Author", ""),
        num("hprice", "Reference heat price (per GJ)", 14), num("tinj", "Injection temp (C)", 35),
        num("hrs", "Full-load hours", 6000), textInput("cur", "Currency", "EUR")))
  })

  output$site_ui <- renderUI(tagList(
    num("s_x", "x (m)", 0), num("s_y", "y (m)", 0), num("s_top", "Aquifer top (m)", 2000),
    num("s_h", "Thickness (m)", 100), num("s_k", "Permeability (mD)", 200),
    num("s_ntg", "NTG", 0.9), num("s_sal", "Salinity (ppm)", 140000),
    num("s_ts", "Surface temp (C)", 9), num("s_g", "Gradient (C/km)", 33)))

  prospects <- reactive({
    tryCatch(switch(input$pmode,
      demo = demo_prospects(),
      site = prospect_site("Site", input$s_x, input$s_y, input$s_top, input$s_h, input$s_k,
                           input$s_ntg, input$s_sal, input$s_ts, input$s_g),
      grid = {
        req(input$pfile)
        prospect_table(read.csv(input$pfile$datapath))
      },
      gis = {
        req(input$pgis)
        read_prospects_gis(input$pgis$datapath,
                constants = list(ntg = 1, salinity_ppm = 1e5, surface_temp = 10, gradient_c_km = 31))
      },
      bh = {
        req(input$pfile)
        bh <- read.csv(input$pfile$datapath)
             prospects_from_boreholes(bh, list(xlim = range(bh$x), ylim = range(bh$y), n = input$bh_n),
                                      max_dist = input$bh_maxd)
      }),
      error = function(e) {
        showNotification(conditionMessage(e), type = "error")
        NULL
      })
  })

  output$pmap <- renderPlotly({
    p <- req(prospects())
    plot_ly(p, x = ~x, y = ~y, type = "scatter", mode = "markers", color = ~top_depth,
            text = ~paste0(id, "<br>top ", top_depth, " m<br>k ", permeability_md, " mD"), hoverinfo = "text")
  })
  output$ptab <- renderDT(datatable(as.data.frame(req(prospects())), options = list(pageLength = 6, scrollX = TRUE)))

  client <- reactive({
    tryCatch(switch(input$ctype,
      heat = client_heat_demand(input$cname, input$hx, input$hy, peak_mw = input$peak, annual_gwh = input$gwh,
               supply_temp = input$tsup, return_temp = input$tret, hx_approach = input$appr,
               max_doublets = input$maxd, target_coverage = input$cov, pipeline_cost_per_km = input$pcost,
               pipeline_loss_k_per_km = input$ploss, pipeline_loss_frac_per_km = input$plossf,
               heat_price = input$hprice, alt_heat_cost = input$alt),
      network = {
        req(input$nb, input$ns, prospects())
        crs <- attr(prospects(), "crs")
        validate(need(!is.null(crs), "Network clients need prospects read from a GIS layer (they carry the CRS)."))
        pl <- if (is.finite(input$nplx) && is.finite(input$nply)) { c(input$nplx, input$nply) } else { NULL }
        network_client_gis(input$nb$datapath, input$ns$datapath, crs, plant = pl, name = input$cname,
          t_supply = input$ntsup, t_return = input$ntret, hx_approach = input$nappr,
          design_capacity_kW = if (input$ncap > 0) { input$ncap } else { NULL }, geo_fraction = input$ngeo,
          max_distance_m = input$nmax, finance = list(heat_price = input$nhp, fuel_price = input$nfuel))
      },
      investor = client_investor(input$cname, input$hurdle, input$psucc, input$pw90, input$utc50,
               input$hprice, input$tinj, input$hrs, input$risk),
      report = client_report(input$cname, input$proj, input$auth, input$hprice, input$tinj, input$hrs, input$cur)),
      error = function(e) {
        showNotification(conditionMessage(e), type = "error")
        NULL
      })
  })

  observeEvent(input$run, {
    cl <- client()
    pr <- prospects()
    req(cl, pr)
    design <- well_design(operation = input$op, pump_pressure_bar = input$pbar, cop_target = input$cop,
              p_min_bar = input$pmin, p_max_bar = input$pmax, skin_prod = input$skp, skin_inj = input$ski,
              pump_depth = input$pdepth, pump_efficiency = input$peff, well_distance_m = input$dist,
              auto_spacing = input$autosp, lifetime_years = input$life_sp)
    asm <- econ_assumptions(c(input$wc2, input$wc1, input$wc0), input$wsc, input$hxf, input$hxm,
              input$cpump, input$coth, 1, 0.25, 5, input$opexf, 0, input$elec, input$tax, input$disc,
              10, 0, 0, 0, input$life, input$drill, 0)
    withProgress(message = "Screening prospects", value = 0, {
      out <- tryCatch(screen_prospects(pr, cl, design, asm, mc_n = input$mcn, mc_top = input$mctop,
                       cores = input$cores, progress = function(i, n) setProgress(i / n)),
                      error = function(e) {
                        showNotification(conditionMessage(e), type = "error")
                        NULL
                      })
    })
    if (!is.null(out)) {
      sc(rank_prospects(out))
      output$runlog <- renderText(paste(capture.output(print(sc())), collapse = "\n"))
    }
  })

  output$runlog <- renderText("Not run yet.")
  res <- reactive(req(sc())$results)
  output$rtab <- renderDT({
    r <- res()
    num <- logical(length(r))
    names(num) <- names(r)
    for (k in seq_along(r)) {
      num[k] <- is.numeric(r[[k]])
    }
    for (k in which(num)) {
      r[[k]] <- round(r[[k]], 2)
    }
    datatable(r, selection = "single", options = list(pageLength = 10, scrollX = TRUE))
  })
  output$rmap <- renderPlotly({
    r <- res()
    r <- r[r$status == "ok", ]
    plot_ly(r, x = ~x, y = ~y, type = "scatter", mode = "markers", color = ~score, key = ~id,
            text = ~paste0(id, "<br>rank ", rank, "<br>", round(power_mw, 2), " MW per doublet<br>",
                           round(production_temp), " C"), hoverinfo = "text",
            marker = list(size = 11))
  })
  sel_id <- reactive({
    i <- input$rtab_rows_selected
    if (length(i)) {
      res()$id[i]
    } else {
      res()$id[1]
    }
  })
  output$sel_ui <- renderUI({
    r <- res()
    r <- r[r$id == sel_id(), ]
    keys <- c("id", "status", "rank", "power_mw", "production_temp", "cop", "spacing_m", "utc_per_gj", "npv_total")
    rows <- vector("list", length(keys))
    for (j in seq_along(keys)) {
      k <- keys[j]
      if (k %in% names(r)) {
        rows[[j]] <- tags$tr(tags$td(k), tags$td(format(if (is.numeric(r[[k]])) { round(r[[k]], 2) } else { r[[k]] })))
      }
    }
    tags$table(class = "table table-sm", rows)
  })
  output$mcplot <- renderPlot({
    mc <- sc()$details[[sel_id()]]$mc
    validate(need(!is.null(mc), "No Monte Carlo for this prospect (set realisations > 0)."))
    ex <- exceedance_curve(mc, "npv")
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(oldpar))
    par(mfrow = c(1, 2))
    hist(mc$realisations$power_MW, col = "grey80", border = "white", main = "Power (MW)", xlab = "")
    plot(ex$value, ex$exceedance, type = "s", xlab = "NPV/doublet", ylab = "P(exceed)", main = "NPV")
    abline(v = 0, lty = 3)
  })

  # Layers tab
  lex <- reactiveVal(NULL)
  observeEvent(input$lex, lex(data.frame(top_depth = c(1800, 2300, 2900), thickness = c(120, 60, 150),
                                         lithology = c("sandstone", "shaly_sandstone", "sandstone"))))
  lres <- reactiveVal(NULL)
  observeEvent(input$lrun, {
    withProgress(message = "Calculating layer potential", {
      out <- tryCatch({
        opt <- list(gradient_c_km = input$lgrad, surface_temp = input$lts, salinity_ppm = input$lsal,
                    default_lithology = input$llith)
        des <- well_design(pump_pressure_bar = input$lpump)
        if (input$lmode == "tab") {
          L <- if (!is.null(input$lfile)) { read.csv(input$lfile$datapath) } else { lex() }
          validate(need(!is.null(L), "Upload a CSV or load the example column."))
          list(kind = "col", layers = L, res = do.call(column_potential, c(list(L, t_inj = input$linj, design = des), opt)))
        } else {
          validate(need(!is.null(input$r_depth), "A depth raster is required."))
          f <- function(i) if (is.null(i)) { NULL } else { i$datapath }
          st <- layer_stack(f(input$r_depth), if (!is.null(input$r_thk)) { f(input$r_thk) } else if (!is.null(input$r_base)) { NULL } else { input$thk_const },
                            base_depth = f(input$r_base),
                            lithology = f(input$r_lith), lith_codes = c("1" = input$c1, "2" = input$c2, "3" = input$c3),
                            porosity = f(input$r_phi), perm_md = f(input$r_perm), temp_c = f(input$r_temp),
                            uplift_m = f(input$r_upl))
          list(kind = "map", res = do.call(potential_map, c(list(st, t_inj = input$linj, engine = input$leng, design = des), opt)))
        }
      }, error = function(e) list(kind = "err", msg = conditionMessage(e)))
      lres(out)
    })
  })
  output$lsum <- renderPrint({
    r <- lres()
    validate(need(!is.null(r), "Press 'Calculate potential'."))
    if (r$kind == "err") {
      cat("Error:", r$msg)
    } else {
      print(r$res)
    }
  })
  output$lcol <- renderPlot({
    r <- lres()
    req(!is.null(r), r$kind == "col")
    plot(r$res)
  })
  output$lmap <- renderPlot({
    r <- lres()
    validate(need(!is.null(r) && r$kind == "map", "Run in raster mode."))
    terra::plot(potential_raster(r$res, input$lfield), main = input$lfield)
  })
  output$ltab <- renderDT({
    r <- lres()
    req(!is.null(r), r$kind != "err")
    datatable(as.data.frame(r$res), options = list(scrollX = TRUE, pageLength = 15))
  })
  output$ldl <- downloadHandler("BasinmodlR_layer_potential.zip", function(f) {
    r <- lres()
    req(!is.null(r), r$kind == "map")
    d <- file.path(tempdir(), "gxl")
    unlink(d, TRUE)
    dir.create(d)
    write_potential_rasters(r$res, d)
    old <- setwd(d)
    on.exit(setwd(old))
    utils::zip(f, list.files(d), flags = "-q")
  })


  # Portfolio tab
  rd_any <- function(name, path) if (grepl("\\.csv$", name, TRUE)) {
    d <- read.csv(path)
    sf::st_as_sf(d, coords = c("x", "y"), crs = 28992, remove = FALSE)
  } else { sf::st_read(path, quiet = TRUE) }
  pf_layers <- reactive({
    req(input$pf_clients)
    f <- input$pf_clients
    lays <- vector("list", nrow(f))
    for (i in seq_len(nrow(f))) {
      lays[i] <- list(rd_any(f$name[i], f$datapath[i]))
    }
    stats::setNames(lays, sub("\\.[^.]*$", "", f$name))
  })
  output$pf_groups <- renderUI({
    L <- pf_layers()
    cards <- vector("list", length(L))
    for (i in seq_along(L)) {
      nm <- setdiff(names(L[[i]]), attr(L[[i]], "sf_column"))
      cards[[i]] <- card(card_header(names(L)[i]),
        layout_columns(textInput(paste0("pf_gn", i), "Group", names(L)[i]),
                       selectInput(paste0("pf_gd", i), "Demand field", c("(constant)", nm)),
                       num(paste0("pf_gc", i), "or constant", 240)),
        layout_columns(selectInput(paste0("pf_gu", i), "Unit", c("MWh", "GJ", "MW", "kWh_m2")),
                       num(paste0("pf_gh", i), "Full-load h", 6000), num(paste0("pf_gt", i), "Needs degC", 60)),
        layout_columns(selectInput(paste0("pf_gi", i), "Id field", c("(none)", nm)),
                       checkboxInput(paste0("pf_gs", i), "Possible doublet site", TRUE)))
    }
    tagList(cards)
  })
  output$pf_zone_ui <- renderUI({
    req(input$pf_zones)
    f <- input$pf_zones
    zone_rows <- vector("list", nrow(f))
    for (i in seq_len(nrow(f))) {
      zone_rows[[i]] <- layout_columns(
        textInput(paste0("pf_zn", i), NULL, sub("\\.[^.]*$", "", f$name[i])),
        selectInput(paste0("pf_za", i), NULL, c("exclude", "flag", "require")),
        num(paste0("pf_zb", i), "buffer m", 0))
    }
    tagList(zone_rows)
  })
  pf_res <- reactiveVal(NULL)
  observeEvent(input$pf_run, {
    withProgress(message = "Screening portfolio", {
      out <- tryCatch({
        L <- pf_layers()
        groups <- vector("list", length(L))
        for (i in seq_along(L)) {
          d <- input[[paste0("pf_gd", i)]]
          id <- input[[paste0("pf_gi", i)]]
          groups[i] <- list(client_layer(L[[i]], if (identical(d, "(constant)")) { input[[paste0("pf_gc", i)]] } else { d },
                                         input[[paste0("pf_gu", i)]], group = input[[paste0("pf_gn", i)]],
                                         id_field = if (!identical(id, "(none)")) { id } else { NULL }, hours = input[[paste0("pf_gh", i)]],
                                         min_temp_c = input[[paste0("pf_gt", i)]], site = isTRUE(input[[paste0("pf_gs", i)]])))
        }
        z <- list()
        f <- input$pf_zones
        if (!is.null(f)) {
          for (i in seq_len(nrow(f))) {
            z[[i]] <- constraint_layer(rd_any(f$name[i], f$datapath[i]), input[[paste0("pf_zn", i)]],
                                     input[[paste0("pf_za", i)]], input[[paste0("pf_zb", i)]])
          }
        }
        aq <- if (nzchar(trimws(input$pf_aq))) { trimws(strsplit(input$pf_aq, ",")[[1]]) } else { NULL }
        gt <- numeric(length(L))
        for (i in seq_along(L)) {
          gt[i] <- input[[paste0("pf_gt", i)]]
        }
        tmin <- min(gt)
        screen_clients_gis(groups, input$pf_folder, zones = z, require_mode = input$pf_req, sector = "custom",
          min_temp_c = tmin, min_mwth = input$pf_p, max_utc = input$pf_u, min_group_mw = input$pf_mg,
          min_perm_md = input$pf_k, min_share = input$pf_s, group_radius_m = input$pf_g,
          same_layer = input$pf_same, search_radius_m = input$pf_search, t_inj = input$pf_inj, aquifers = aq)
      }, error = function(e) structure(list(msg = conditionMessage(e)), class = "pf_err"))
      pf_res(out)
    })
  })
  output$pf_sum <- renderPrint({
    r <- pf_res()
    validate(need(!is.null(r), "Press 'Screen portfolio'."))
    if (inherits(r, "pf_err")) {
      cat("Error:", r$msg)
    } else {
      print(r)
    }
  })
  output$pf_map <- renderPlot({
    r <- pf_res()
    req(!is.null(r), !inherits(r, "pf_err"))
    pool <- attr(r, "demand_pool")
    plot(pool$x, pool$y, pch = 1, cex = 0.5, col = "grey60", asp = 1, xlab = "RD x", ylab = "RD y")
    points(r$x, r$y, pch = 16, cex = 0.5, col = "grey60")
    p <- r[r$passes, ]
    points(p$x, p$y, pch = 16, cex = 0.9, col = "firebrick")
    legend("topleft", c("demand only", "site fails", "site passes"), pch = c(1, 16, 16), col = c("grey60", "grey60", "firebrick"), bty = "n")
  })
  output$pf_tab <- renderDT({
    r <- pf_res()
    req(!is.null(r), !inherits(r, "pf_err"))
    datatable(as.data.frame(r)[, intersect(c("id", "group", "passes", "fail", "demand_mw", "group_mw", "group_mix", "best_mwth", "best_mwth_aquifer", "min_utc", "max_temp_c", "min_temp_c", "max_perm_md", "demand_basis", "geology_basis", "excluded_by", "flagged_by"), names(r))],
      options = list(scrollX = TRUE, pageLength = 15))
  })
  output$pf_gpkg <- downloadHandler("BasinmodlR_portfolio.gpkg", function(f) {
    r <- req(pf_res())
    write_client_screen_gis(r, f)
  })
  output$pf_html <- downloadHandler("BasinmodlR_portfolio.html", function(f) {
    r <- req(pf_res())
    render_client_screen_report(r, f)
  })

  output$dl_gpkg <- downloadHandler("BasinmodlR_network_results.gpkg", function(f) {
    s <- req(sc())
    validate(need(inherits(s$client, "gx_client_network"), "Only for heat-network clients."))
    write_network_results_gis(s, f)
  })
  output$dl_csv <- downloadHandler("BasinmodlR_results.csv", function(f) write.csv(res(), f, row.names = FALSE))
  output$dl_rep <- downloadHandler(function() paste0("BasinmodlR_report.", input$repfmt),
    function(f) { withProgress(message = "Rendering report", { render_client_report(sc(), f, input$repfmt) }) })
}

shinyApp(ui, server)
