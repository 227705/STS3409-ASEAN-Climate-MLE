library(shiny)
library(ggplot2)
library(dplyr)

# --- UI MODULE FOR TAB 1 ---
tab1_ui <- function(id) {
  ns <- NS(id)
  sidebarLayout(
    sidebarPanel(
      h4("Data Explorer Controls"),
      selectInput(ns("var"), "Select Climate Variable:",
                  choices = c("Precipitation (mm/day)" = "Precipitation",
                              "Max Temperature (°C)" = "Max_Temp",
                              "Wind Speed (m/s)" = "Wind_Speed")),
      selectInput(ns("season"), "Filter by Monsoon Season:",
                  choices = c("All Seasons",
                              "Northeast Monsoon (Wet)",
                              "Southwest Monsoon (Dry)",
                              "Inter-Monsoon")),
      checkboxInput(ns("wet_only"), "Filter Wet Days Only (> 1 mm, for Rainfall)", value = FALSE),
      sliderInput(ns("year_range"), "Select Year Range:",
                  min = 1975, max = 2024, value = c(1975, 2024), sep = ""),
      hr(),
      helpText("Location: Shah Alam, Selangor, Malaysia (3.0851° N, 101.5328° E)"),
      helpText("Source: ERA5 Historical Reanalysis (1975–2024, n = 18,263 daily records).")
    ),
    mainPanel(
      tabsetPanel(
        tabPanel("Time Series & Trend", plotOutput(ns("ts_plot"), height = "350px")),
        tabPanel("Empirical Histogram", plotOutput(ns("hist_plot"), height = "350px")),
        tabPanel("Seasonal Comparison", plotOutput(ns("box_plot"), height = "350px"))
      ),
      br(),
      h5("Summary Statistics (Filtered Subset)"),
      tableOutput(ns("summary_table"))
    )
  )
}

# --- SERVER MODULE FOR TAB 1 ---
tab1_server <- function(id, data) {
  moduleServer(id, function(input, output, session) {
    
    filtered_data <- reactive({
      df <- data %>% filter(Year >= input$year_range[1], Year <= input$year_range[2])
      if (input$season != "All Seasons") {
        df <- df %>% filter(Season == input$season)
      }
      if (input$var == "Precipitation" && input$wet_only) {
        df <- df %>% filter(Precipitation > 1.0)
      }
      df
    })
    
    output$ts_plot <- renderPlot({
      df <- filtered_data()
      ggplot(df, aes(x = Date, y = .data[[input$var]])) +
        geom_line(color = "#2b5c8f", alpha = 0.6) +
        geom_smooth(method = "loess", color = "#d95f02", se = FALSE) +
        labs(title = paste("50-Year Daily Time Series (Selangor):", input$var),
             x = "Date", y = input$var) +
        theme_minimal(base_size = 13)
    })
    
    output$hist_plot <- renderPlot({
      df <- filtered_data()
      ggplot(df, aes(x = .data[[input$var]])) +
        geom_histogram(aes(y = after_stat(density)), bins = 40, fill = "#4daf4a", color = "white", alpha = 0.8) +
        geom_density(color = "#1b4332", linewidth = 1) +
        labs(title = paste("Empirical Distribution (Selangor):", input$var),
             x = input$var, y = "Density") +
        theme_minimal(base_size = 13)
    })
    
    output$box_plot <- renderPlot({
      df <- data %>% filter(Year >= input$year_range[1], Year <= input$year_range[2])
      ggplot(df, aes(x = Season, y = .data[[input$var]], fill = Season)) +
        geom_boxplot(alpha = 0.8, outlier.alpha = 0.2) +
        labs(title = paste("Seasonal Shift Across Monsoons (Selangor):", input$var),
             x = "", y = input$var) +
        theme_minimal(base_size = 13) +
        theme(legend.position = "none")
    })
    
    output$summary_table <- renderTable({
      vals <- filtered_data()[[input$var]]
      data.frame(
        N = length(vals),
        Mean = round(mean(vals, na.rm = TRUE), 3),
        SD = round(sd(vals, na.rm = TRUE), 3),
        Median = round(median(vals, na.rm = TRUE), 3),
        IQR = round(IQR(vals, na.rm = TRUE), 3),
        Min = round(min(vals, na.rm = TRUE), 3),
        Max = round(max(vals, na.rm = TRUE), 3)
      )
    })
  })
}

# --- TEST RUNNER (Preview your tab standalone) ---
#climate_df <- readRDS("malaysia_climate_50yr.rds")
#shinyApp(
#  ui = fluidPage(titlePanel("Member 1: Tab 1 Data Explorer (Selangor, Malaysia)"), tab1_ui("tab1")),
#  server = function(input, output, session) { tab1_server("tab1", climate_df) }
# )