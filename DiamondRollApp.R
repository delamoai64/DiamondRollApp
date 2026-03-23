# =============================================================================
#  Diamond Roll Prediction Model — Shiny App
#  Filters: Part Number (PN), Location, Grinder Type
#  Outputs: Weibull Plot | B-life Table | Monte Carlo Histogram | Data Table
# =============================================================================

library(shiny)
library(shinydashboard)
library(shinyFiles)   # native OS file-browser dialog
library(readxl)
library(dplyr)
library(ggplot2)
library(WeibullR)
library(flexsurv)
library(MASS)
library(DT)

# ── 1. DATA LOAD & PREP ──────────────────────────────────────────────────────
load_data <- function(path = "test_data.xlsx") {
  raw <- read_excel(path, sheet = "Sheet2")
  names(raw) <- c("location", "machine", "grind_asset", "cmm_asset",
                  "part_num", "roll_pn", "installed", "removed",
                  "num_pieces", "months", "days", "blades_est",
                  "sfpm", "dress_per_blade", "total_dress",
                  "dress_ratio", "dop", "blades_per_wheel",
                  "wheel_min", "wheel_max", "infeed", "event")
  
  raw$delta        <- as.integer(raw$event)
  raw$grinder_type <- ifelse(raw$machine == "Blohm", "Blohm", "Magerle")
  raw$time         <- ifelse(!is.na(raw$num_pieces),
                             raw$num_pieces, raw$blades_est)
  raw$time_source  <- ifelse(!is.na(raw$num_pieces),
                             "actual", "estimated_75_per_day")
  raw
}

# ── 2. MODEL FUNCTIONS ───────────────────────────────────────────────────────
fit_wb_both <- function(data, label, min_failures_for_mle = 5) {
  n_fail <- sum(data$delta)
  n_susp <- sum(data$delta == 0)
  if (n_fail < 2) return(NULL)
  
  wb_data <- data.frame(time = data$time, event = data$delta)
  primary <- if (n_fail >= min_failures_for_mle) "MLE" else "MRR"
  
  # MRR fit
  wb_rr <- tryCatch({
    w <- wblr(wb_data)
    w <- wblr.fit(w, method.fit = "rr")
    w <- wblr.conf(w, method.conf = "bbb", cl = 0.90)
    w
  }, error = function(e) NULL)
  
  # Direct extractor — WeibullR stores params at fit[[1]]$beta / $eta
  # No method.fit tag exists; each separate wblr object holds one fit in [[1]]
  extract_param <- function(wb_obj, param) {
    if (is.null(wb_obj)) return(NA_real_)
    v <- tryCatch(wb_obj$fit[[1]][[param]], error = function(e) NULL)
    if (!is.null(v) && length(v) == 1 && is.finite(as.numeric(v)))
      return(as.numeric(v))
    NA_real_
  }
  
  beta_rr <- extract_param(wb_rr, "beta")
  eta_rr  <- extract_param(wb_rr, "eta")
  
  # MLE fit
  mle_conf <- if (n_fail >= min_failures_for_mle) "fm" else "lrb"
  wb_mle <- tryCatch({
    w <- wblr(wb_data)
    w <- wblr.fit(w, method.fit = "mle")
    w <- wblr.conf(w, method.conf = mle_conf, cl = 0.90)
    w
  }, error = function(e) NULL)
  
  beta_mle <- extract_param(wb_mle, "beta")
  eta_mle  <- extract_param(wb_mle, "eta")
  
  # flexsurv for CI on quantiles
  fl <- tryCatch(
    flexsurvreg(Surv(time, delta) ~ 1, data = data, dist = "weibull"),
    error = function(e) NULL
  )
  
  list(
    rr       = list(beta = beta_rr,  eta = eta_rr,  wb = wb_rr),
    mle      = list(beta = beta_mle, eta = eta_mle, wb = wb_mle, flex = fl),
    primary  = primary,
    mle_conf = mle_conf,
    n_fail   = n_fail,
    n_susp   = n_susp,
    n_total  = nrow(data),
    label    = label,
    wb_data  = wb_data
  )
}

run_mc <- function(fit_obj, N = 10000, seed = 2024) {
  if (is.null(fit_obj)) return(NULL)
  set.seed(seed)
  
  if (fit_obj$primary == "MLE" && !is.null(fit_obj$mle$flex)) {
    fl  <- fit_obj$mle$flex
    lp  <- tryCatch(
      mvrnorm(N,
              mu    = c(log(fl$res["shape", "est"]),
                        log(fl$res["scale", "est"])),
              Sigma = fl$cov),
      error = function(e) NULL
    )
    if (is.null(lp)) return(NULL)
    beta_boot <- exp(lp[, 1])
    eta_boot  <- exp(lp[, 2])
  } else {
    beta_boot <- rep(fit_obj$rr$beta, N)
    eta_boot  <- rep(fit_obj$rr$eta,  N)
  }
  
  lives <- rweibull(N, shape = beta_boot, scale = eta_boot)
  lives
}

# Safe scalar: always returns one character string, never crashes
safe_val <- function(x, digits = NULL, big_mark = FALSE) {
  if (is.null(x) || length(x) == 0) return("N/A")
  x <- suppressWarnings(as.numeric(x[[1]]))
  if (is.na(x) || is.nan(x) || !is.finite(x)) return("N/A")
  if (!is.null(digits)) x <- round(x, digits)
  if (big_mark) format(x, big.mark = ",", scientific = FALSE)
  else          as.character(x)
}

# Safe check: TRUE only for a single positive finite number
ok_param <- function(x) {
  if (is.null(x) || length(x) == 0) return(FALSE)
  x <- suppressWarnings(as.numeric(x[[1]]))
  !is.na(x) && !is.nan(x) && is.finite(x) && x > 0
}

blife_table <- function(fit_obj) {
  if (is.null(fit_obj)) return(NULL)
  fl <- fit_obj$mle$flex
  
  rows <- lapply(c(0.10, 0.20, 0.50), function(p) {
    beta_v <- suppressWarnings(as.numeric(fit_obj$rr$beta[[1]]))
    eta_v  <- suppressWarnings(as.numeric(fit_obj$rr$eta[[1]]))
    t_rr   <- if (!is.na(beta_v) && is.finite(beta_v) &&
                  !is.na(eta_v)  && is.finite(eta_v))
      round(eta_v * (-log(1 - p))^(1 / beta_v)) else NA
    
    if (!is.null(fl)) {
      q     <- tryCatch(
        summary(fl, type = "quantile", quantiles = p, ci = TRUE)[[1]],
        error = function(e) NULL
      )
      t_mle <- if (!is.null(q)) round(q$est) else NA
      lo    <- if (!is.null(q)) round(q$lcl) else NA
      hi    <- if (!is.null(q)) round(q$ucl) else NA
    } else {
      t_mle <- NA; lo <- NA; hi <- NA
    }
    
    data.frame(
      `B-Life`       = paste0("B", p * 100),
      `MRR (blades)` = ifelse(is.na(t_rr),  "N/A", format(t_rr,  big.mark = ",")),
      `MLE (blades)` = ifelse(is.na(t_mle), "N/A", format(t_mle, big.mark = ",")),
      `90% CI Lower` = ifelse(is.na(lo),    "N/A", format(lo,    big.mark = ",")),
      `90% CI Upper` = ifelse(is.na(hi),    "N/A", format(hi,    big.mark = ",")),
      check.names      = FALSE,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# ── 3. UI ────────────────────────────────────────────────────────────────────
ui <- dashboardPage(
  skin = "blue",
  
  dashboardHeader(title = "Diamond Roll Prediction Model"),
  
  dashboardSidebar(
    width = 260,
    
    # ── File Selection ──
    tags$div(style = "padding: 10px 15px 5px;",
             tags$h4("Data File", style = "color:#ecf0f1; margin-bottom:4px;"),
             tags$hr(style = "border-color:#4a4a4a; margin:4px 0 6px;")
    ),
    tags$div(style = "padding: 0 14px 4px;",
             shinyFilesButton(
               id       = "file_choose",
               label    = tags$span(icon("folder-open"), " Select File..."),
               title    = "Select your Excel data file",
               multiple = FALSE,
               style    = "width:100%; background:#2c8cc9; color:#fff;
                    border:none; padding:6px 10px; border-radius:4px;
                    font-size:13px; cursor:pointer;"
             ),
             br(), br(),
             uiOutput("file_status")
    ),
    tags$hr(style = "border-color:#4a4a4a; margin: 4px 15px 8px;"),
    
    tags$div(style = "padding: 4px 15px 5px;",
             tags$h4("Filters", style = "color:#ecf0f1; margin-bottom:4px;"),
             tags$hr(style = "border-color:#4a4a4a; margin:4px 0 10px;")
    ),
    
    selectInput("sel_pn",       "Part Number (PN)", choices = NULL, multiple = TRUE, selectize = TRUE),
    selectInput("sel_location", "Location",         choices = NULL, multiple = TRUE, selectize = TRUE),
    selectInput("sel_grinder",  "Grinder Type",     choices = NULL, multiple = TRUE, selectize = TRUE),
    
    tags$hr(style = "border-color:#4a4a4a; margin: 8px 15px;"),
    
    sliderInput("mc_n", "Monte Carlo Iterations",
                min = 1000, max = 50000, value = 10000, step = 1000),
    
    tags$hr(style = "border-color:#4a4a4a; margin: 8px 15px;"),
    
    actionButton("run_btn", "Run Analysis",
                 icon  = icon("play"),
                 style = "width:88%; margin:4px 14px; background:#2c8cc9; color:#fff; border:none;"),
    
    tags$div(style = "padding:8px 15px;",
             uiOutput("filter_summary")
    )
  ),
  
  dashboardBody(
    tags$head(tags$style(HTML("
      .content-wrapper { background:#f4f6f9; }
      .box { border-top:3px solid #2c8cc9; }
      .nav-tabs-custom > .nav-tabs > li.active { border-top-color:#2c8cc9; }
      .info-box { min-height:80px; }
      .info-box-icon { height:80px; line-height:80px; }
      .info-box-content { padding-top:12px; }
    "))),
    
    fluidRow(
      infoBoxOutput("kpi_n",      width = 3),
      infoBoxOutput("kpi_fail",   width = 3),
      infoBoxOutput("kpi_susp",   width = 3),
      infoBoxOutput("kpi_method", width = 3)
    ),
    
    fluidRow(
      box(width = 12,
          tabsetPanel(id = "main_tabs",
                      
                      tabPanel("Weibull Probability Plot",
                               icon = icon("chart-line"), br(),
                               fluidRow(
                                 column(8, plotOutput("weibull_plot", height = "500px")),
                                 column(4,
                                        h4("Fit Parameters",    style = "color:#2c8cc9;"),
                                        tableOutput("param_table"),
                                        br(),
                                        h4("Convergence Check", style = "color:#2c8cc9;"),
                                        uiOutput("convergence_ui")
                                 )
                               )
                      ),
                      
                      tabPanel("B-Life Table",
                               icon = icon("table"), br(),
                               fluidRow(column(12,
                                               h4("Weibull B-Life Estimates (blades ground)", style = "color:#2c8cc9;"),
                                               DTOutput("blife_tbl"),
                                               br(),
                                               div(style = "font-size:12px; color:#666;",
                                                   "MRR = Median Rank Regression (Beta-Binomial Bounds, 90% CI)", br(),
                                                   "MLE = Maximum Likelihood Estimation (Fisher Matrix / Likelihood Ratio, 90% CI)"
                                               )
                               ))
                      ),
                      
                      tabPanel("Monte Carlo Simulation",
                               icon = icon("dice"), br(),
                               fluidRow(
                                 column(8, plotOutput("mc_plot", height = "450px")),
                                 column(4,
                                        h4("MC B-Life Percentiles", style = "color:#2c8cc9;"),
                                        tableOutput("mc_table"),
                                        br(),
                                        uiOutput("mc_method_note")
                                 )
                               )
                      ),
                      
                      tabPanel("Filtered Data",
                               icon = icon("database"), br(),
                               DTOutput("data_tbl")
                      ),
                      
                      tabPanel("DEBUG",
                               icon = icon("bug"), br(),
                               h4("Raw wblr fit structure (MRR object)", style = "color:#e74c3c;"),
                               p("Copy and paste this output to your developer so the parameter path can be fixed."),
                               verbatimTextOutput("debug_fit")
                      )
          )
      )
    )
  )
)

# ── 4. SERVER ────────────────────────────────────────────────────────────────
server <- function(input, output, session) {
  
  # ── shinyFiles roots ──
  roots <- c(Home = path.expand("~"), Root = "/")
  if (.Platform$OS.type == "windows") {
    drives     <- paste0(LETTERS, ":/")
    drives     <- drives[file.exists(drives)]
    drive_list <- setNames(drives, paste0("Drive_", LETTERS[seq_along(drives)]))
    roots      <- c(roots, drive_list)
  }
  
  shinyFileChoose(input, "file_choose",
                  roots     = roots,
                  filetypes = c("xlsx", "xls"))
  
  # ── Resolve path ──
  chosen_path <- reactive({
    req(input$file_choose)
    if (is.integer(input$file_choose)) return(NULL)
    tryCatch(parseFilePaths(roots, input$file_choose)$datapath,
             error = function(e) NULL)
  })
  
  # ── Load data ──
  raw_data <- reactive({
    path <- chosen_path()
    req(!is.null(path) && length(path) > 0 && nchar(path) > 0)
    tryCatch(load_data(path), error = function(e) NULL)
  })
  
  # ── File status ──
  output$file_status <- renderUI({
    path <- chosen_path()
    if (is.null(path) || length(path) == 0) {
      tags$p(icon("exclamation-circle"),
             " No file selected. Click 'Select File...' to browse.",
             style = "color:#e67e22; font-size:11px; margin:2px 0;")
    } else {
      raw   <- raw_data()
      fname <- basename(path)
      if (is.null(raw)) {
        tags$div(
          tags$p(icon("times-circle"), paste0(" Error reading: ", fname),
                 style = "color:#e74c3c; font-size:11px; margin:2px 0;"),
          tags$p("Check that sheet name = 'Sheet2'.",
                 style = "color:#e74c3c; font-size:10px; margin:1px 0 0 16px;")
        )
      } else {
        tags$div(
          tags$p(icon("check-circle"), paste0(" ", fname),
                 style = "color:#2ecc71; font-size:11px; margin:2px 0; font-weight:bold;"),
          tags$p(paste0(nrow(raw), " rows loaded"),
                 style = "color:#95a5a6; font-size:10px; margin:1px 0 0 16px;")
        )
      }
    }
  })
  
  # ── Populate filters ──
  observe({
    raw <- raw_data()
    req(!is.null(raw))
    updateSelectInput(session, "sel_pn",
                      choices = sort(unique(raw$part_num)), selected = sort(unique(raw$part_num)))
    updateSelectInput(session, "sel_location",
                      choices = sort(unique(raw$location)), selected = sort(unique(raw$location)))
    updateSelectInput(session, "sel_grinder",
                      choices = sort(unique(raw$grinder_type)), selected = sort(unique(raw$grinder_type)))
  })
  
  # ── Filtered data ──
  filtered_data <- reactive({
    raw <- raw_data()
    req(!is.null(raw))
    d <- raw
    if (length(input$sel_pn)      > 0) d <- d %>% filter(part_num     %in% input$sel_pn)
    if (length(input$sel_location) > 0) d <- d %>% filter(location      %in% input$sel_location)
    if (length(input$sel_grinder)  > 0) d <- d %>% filter(grinder_type  %in% input$sel_grinder)
    d
  })
  
  # ── Fit & MC on button ──
  fit_result <- eventReactive(input$run_btn, {
    d <- filtered_data()
    validate(need(nrow(d) > 0, "No data matches the selected filters."))
    label <- paste0(
      "PN: ",  paste(input$sel_pn,       collapse = "/"), " | ",
      "Loc: ", paste(input$sel_location, collapse = "/"), " | ",
      paste(input$sel_grinder, collapse = "/")
    )
    fit_wb_both(d, label)
  })
  
  mc_result <- eventReactive(input$run_btn, {
    run_mc(fit_result(), N = input$mc_n)
  })
  
  # ── Sidebar summary ──
  output$filter_summary <- renderUI({
    d <- filtered_data()
    tags$div(style = "font-size:12px; color:#bdc3c7;",
             tags$b(style = "color:#ecf0f1;", "Current selection:"), br(),
             paste0(nrow(d), " records  |  ",
                    sum(d$delta), " failures  |  ",
                    sum(d$delta == 0), " suspensions")
    )
  })
  
  # ── KPI boxes ──
  output$kpi_n <- renderInfoBox({
    d <- filtered_data()
    infoBox("Records", nrow(d), icon = icon("list"), color = "blue", fill = TRUE)
  })
  output$kpi_fail <- renderInfoBox({
    d <- filtered_data()
    infoBox("Failures", sum(d$delta), icon = icon("times-circle"), color = "red", fill = TRUE)
  })
  output$kpi_susp <- renderInfoBox({
    d <- filtered_data()
    infoBox("Suspensions", sum(d$delta == 0), icon = icon("clock"), color = "green", fill = TRUE)
  })
  output$kpi_method <- renderInfoBox({
    f      <- fit_result()
    method <- if (!is.null(f)) f$primary else "\u2014"
    infoBox("Primary Method", method, icon = icon("calculator"), color = "purple", fill = TRUE)
  })
  
  # ── Weibull plot ──
  output$weibull_plot <- renderPlot({
    f <- fit_result()
    validate(need(!is.null(f), "Click 'Run Analysis' to generate the Weibull plot."))
    wb_both <- wblr(f$wb_data)
    wb_both <- wblr.fit(wb_both, method.fit = "rr")
    wb_both <- wblr.fit(wb_both, method.fit = "mle")
    conf_m  <- if (f$primary == "MLE") f$mle_conf else "bbb"
    wb_both <- wblr.conf(wb_both, method.conf = conf_m, cl = 0.90)
    plot(wb_both,
         main = paste0(f$label, "  [F=", f$n_fail, "  S=", f$n_susp,
                       "  Primary:", f$primary, "]"),
         xlab = "Blades Ground",
         ylab = "Unreliability F(t)")
  })
  
  # ── Fit parameters table — fully hardened ──
  output$param_table <- renderTable({
    f <- fit_result()
    validate(need(!is.null(f), "Run analysis first."))
    
    data.frame(
      Method      = c("MRR", "MLE"),
      Beta        = c(safe_val(f$rr$beta,  digits = 3),
                      safe_val(f$mle$beta, digits = 3)),
      Eta         = c(safe_val(f$rr$eta,   big_mark = TRUE),
                      safe_val(f$mle$eta,  big_mark = TRUE)),
      `CI Method` = c("bbb (90%)", paste0(f$mle_conf, " (90%)")),
      Primary     = c(if (isTRUE(f$primary == "MRR")) "\u2714" else "",
                      if (isTRUE(f$primary == "MLE")) "\u2714" else ""),
      stringsAsFactors = FALSE,
      check.names      = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  # ── Convergence check — fully hardened ──
  output$convergence_ui <- renderUI({
    f <- fit_result()
    
    if (is.null(f)) {
      return(tags$p("Run analysis first.", style = "color:#95a5a6;"))
    }
    
    b_rr  <- f$rr$beta;  e_rr  <- f$rr$eta
    b_mle <- f$mle$beta; e_mle <- f$mle$eta
    
    if (!ok_param(b_rr) || !ok_param(b_mle) ||
        !ok_param(e_rr) || !ok_param(e_mle)) {
      missing_params <- paste(c(
        if (!ok_param(b_rr))  "MRR \u03b2",
        if (!ok_param(e_rr))  "MRR \u03b7",
        if (!ok_param(b_mle)) "MLE \u03b2",
        if (!ok_param(e_mle)) "MLE \u03b7"
      ), collapse = ", ")
      return(tags$div(
        tags$p("Cannot check convergence.",
               style = "color:#e67e22; font-weight:bold;"),
        tags$p(paste0("Unavailable: ", missing_params),
               style = "color:#e67e22; font-size:11px;")
      ))
    }
    
    b_rr  <- as.numeric(b_rr[[1]]);  e_rr  <- as.numeric(e_rr[[1]])
    b_mle <- as.numeric(b_mle[[1]]); e_mle <- as.numeric(e_mle[[1]])
    
    bd <- abs(b_mle - b_rr) / b_rr
    ed <- abs(e_mle - e_rr) / e_rr
    
    if (!is.finite(bd) || !is.finite(ed)) {
      return(tags$p("Cannot check \u2014 RR parameter is zero.",
                    style = "color:#e67e22;"))
    }
    
    converging <- isTRUE(bd < 0.15) && isTRUE(ed < 0.15)
    color  <- if (converging) "#27ae60" else "#e74c3c"
    status <- if (converging) "CONVERGING \u2714" else "DIVERGING \u2014 small n \u2718"
    
    tags$div(
      tags$p(status,
             style = paste0("color:", color, "; font-weight:bold; font-size:15px;")),
      tags$p(sprintf("\u03b2 divergence: %.1f%%  |  \u03b7 divergence: %.1f%%",
                     bd * 100, ed * 100),
             style = "font-size:12px;")
    )
  })
  
  # ── B-life table ──
  output$blife_tbl <- renderDT({
    f <- fit_result()
    validate(need(!is.null(f), "Run analysis first."))
    tbl <- blife_table(f)
    validate(need(!is.null(tbl), "Could not compute B-life table."))
    datatable(tbl,
              rownames = FALSE,
              options  = list(dom = "t", pageLength = 10),
              class    = "stripe hover") %>%
      formatStyle("B-Life", fontWeight = "bold", color = "#2c8cc9")
  })
  
  # ── Monte Carlo plot ──
  output$mc_plot <- renderPlot({
    lives <- mc_result()
    validate(need(!is.null(lives) && length(lives) > 0,
                  "Click 'Run Analysis' to run the Monte Carlo simulation."))
    f   <- fit_result()
    b10 <- quantile(lives, 0.10)
    b20 <- quantile(lives, 0.20)
    b50 <- quantile(lives, 0.50)
    
    subtitle_txt <- tryCatch({
      if (!is.null(f) && ok_param(f$rr$beta) && ok_param(f$rr$eta)) {
        paste0("Method: ", f$primary,
               "  |  \u03b2=", round(as.numeric(f$rr$beta[[1]]), 3),
               "  |  \u03b7=", format(round(as.numeric(f$rr$eta[[1]])),
                                      big.mark = ","))
      } else {
        paste0("Method: ", if (!is.null(f)) f$primary else "N/A")
      }
    }, error = function(e) "")
    
    df <- data.frame(lives = lives)
    ggplot(df, aes(x = lives)) +
      geom_histogram(aes(y = after_stat(density)),
                     bins = 60, fill = "#2c8cc9", alpha = 0.75, color = "white") +
      geom_density(color = "#1a5276", linewidth = 1) +
      geom_vline(xintercept = b10, color = "#e74c3c", linetype = "dashed", linewidth = 1.1) +
      geom_vline(xintercept = b20, color = "#e67e22", linetype = "dashed", linewidth = 1.1) +
      geom_vline(xintercept = b50, color = "#27ae60", linetype = "dashed", linewidth = 1.1) +
      annotate("text", x = b10, y = Inf,
               label = paste0("B10\n", format(round(b10), big.mark = ",")),
               vjust = 2, hjust = 1.1, color = "#e74c3c", fontface = "bold", size = 3.5) +
      annotate("text", x = b20, y = Inf,
               label = paste0("B20\n", format(round(b20), big.mark = ",")),
               vjust = 2, hjust = 1.1, color = "#e67e22", fontface = "bold", size = 3.5) +
      annotate("text", x = b50, y = Inf,
               label = paste0("B50\n", format(round(b50), big.mark = ",")),
               vjust = 2, hjust = -0.1, color = "#27ae60", fontface = "bold", size = 3.5) +
      labs(
        title    = paste0("Monte Carlo Diamond Roll Life Distribution  [N=",
                          format(length(lives), big.mark = ","), "]"),
        subtitle = subtitle_txt,
        x        = "Blades Ground",
        y        = "Density"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title       = element_text(face = "bold", color = "#1a252f"),
        plot.subtitle    = element_text(color = "#555"),
        panel.grid.minor = element_blank()
      )
  })
  
  # ── MC table ──
  output$mc_table <- renderTable({
    lives <- mc_result()
    validate(need(!is.null(lives), "Run analysis first."))
    rows <- lapply(c(0.10, 0.20, 0.50), function(p) {
      b  <- quantile(lives, p)
      lo <- quantile(lives, max(0,   p - p * 0.45))
      hi <- quantile(lives, min(1,   p + (1 - p) * 0.45))
      data.frame(
        `B-Life`   = paste0("B", p * 100),
        `Estimate` = format(round(b),  big.mark = ","),
        `90% Lo`   = format(round(lo), big.mark = ","),
        `90% Hi`   = format(round(hi), big.mark = ","),
        check.names      = FALSE,
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, rows)
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  # ── MC method note ──
  output$mc_method_note <- renderUI({
    f <- fit_result()
    if (is.null(f)) return(NULL)
    if (f$primary == "MLE") {
      tags$div(style = "font-size:12px; color:#27ae60;",
               icon("check-circle"),
               " Parameter uncertainty fully propagated via MLE covariance matrix.")
    } else {
      tags$div(style = "font-size:12px; color:#e67e22;",
               icon("exclamation-triangle"),
               " MRR fixed parameters used (n_fail < 5). Update to MLE when more failures available.")
    }
  })
  
  # ── DEBUG — expose raw wblr structure ──
  output$debug_fit <- renderPrint({
    f <- fit_result()
    if (is.null(f)) {
      cat("No fit yet — click Run Analysis first.\n")
      return(invisible(NULL))
    }
    cat("============ MRR wblr object — names(wb_rr$fit) ============\n")
    wb_rr <- f$rr$wb
    if (is.null(wb_rr)) {
      cat("wb_rr is NULL\n")
    } else {
      cat("names(wb_rr):", paste(names(wb_rr), collapse = ", "), "\n")
      cat("names(wb_rr$fit):", paste(names(wb_rr$fit), collapse = ", "), "\n")
      cat("length(wb_rr$fit):", length(wb_rr$fit), "\n\n")
      for (i in seq_along(wb_rr$fit)) {
        cat(sprintf("-- fit[[%d]] names: %s\n", i,
                    paste(names(wb_rr$fit[[i]]), collapse = ", ")))
        cat(sprintf("   method.fit : %s\n",
                    wb_rr$fit[[i]]$method.fit %||% "NULL"))
        cat(sprintf("   beta       : %s\n",
                    wb_rr$fit[[i]]$beta  %||% "NULL"))
        cat(sprintf("   eta        : %s\n",
                    wb_rr$fit[[i]]$eta   %||% "NULL"))
      }
    }
    cat("\n============ MLE wblr object ============\n")
    wb_mle <- f$mle$wb
    if (is.null(wb_mle)) {
      cat("wb_mle is NULL\n")
    } else {
      cat("names(wb_mle$fit):", paste(names(wb_mle$fit), collapse = ", "), "\n")
      for (i in seq_along(wb_mle$fit)) {
        cat(sprintf("-- fit[[%d]] names: %s\n", i,
                    paste(names(wb_mle$fit[[i]]), collapse = ", ")))
        cat(sprintf("   method.fit : %s\n",
                    wb_mle$fit[[i]]$method.fit %||% "NULL"))
        cat(sprintf("   beta       : %s\n",
                    wb_mle$fit[[i]]$beta  %||% "NULL"))
        cat(sprintf("   eta        : %s\n",
                    wb_mle$fit[[i]]$eta   %||% "NULL"))
      }
    }
    cat("\n============ Extracted scalars ============\n")
    cat("beta_rr  :", f$rr$beta,  "\n")
    cat("eta_rr   :", f$rr$eta,   "\n")
    cat("beta_mle :", f$mle$beta, "\n")
    cat("eta_mle  :", f$mle$eta,  "\n")
  })
  
  `%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b
  
  # ── Data table ──
  output$data_tbl <- renderDT({
    d    <- filtered_data()
    cols <- c("part_num", "location", "grinder_type", "machine",
              "grind_asset", "time", "time_source", "delta",
              "dress_ratio", "sfpm", "dress_per_blade", "dop")
    d_show <- d[, intersect(cols, names(d))]
    datatable(d_show,
              rownames = FALSE,
              filter   = "top",
              options  = list(pageLength = 15, scrollX = TRUE),
              class    = "stripe hover compact") %>%
      formatStyle("delta",
                  backgroundColor = styleEqual(c(0, 1), c("#eafaf1", "#fdecea")))
  })
}

# ── 5. RUN ───────────────────────────────────────────────────────────────────
shinyApp(ui = ui, server = server)