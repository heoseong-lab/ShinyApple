options(shiny.maxRequestSize = 30 * 1024^2)

trait_choices <- stats::setNames(
  traits$key,
  paste0(traits$label, unit_suffix(traits$unit))
)
ssp_choices <- stats::setNames(ssp_codes, unname(ssp_labels[ssp_codes]))

ssp_input <- function(id) {
  selectInput(id, "SSP scenario", choices = ssp_choices, selected = "SSP585")
}

keep_alive_js <- HTML("
var socket_timeout_interval;
var n = 0;
$(document).on('shiny:connected', function(event) {
  socket_timeout_interval = setInterval(function(){
    Shiny.onInputChange('count', n++);
  }, 15000);
});
$(document).on('shiny:disconnected', function(event) {
  clearInterval(socket_timeout_interval);
});
")

paper_figure <- function(src, alt) {
  tags$div(
    style = "overflow-x:auto; padding-bottom:12px;",
    tags$img(
      src = src,
      alt = alt,
      width = "100%",
      style = "max-width:1200px; height:auto; border:1px solid #ddd; background:#fff;"
    )
  )
}

ui <- navbarPage(
  title = "ShinyApple",
  header = tags$head(
    keep_alive_js,
    tags$style(type = "text/css", HTML("
      body { font-size: 14px; }
      .shiny-output-error { visibility: hidden; }
      .shiny-output-error:before { visibility: hidden; }
      h4 { margin-top: 1.2em; }
    "))
  ),

  tabPanel(
    "About",
    fluidPage(
      titlePanel("ShinyApple"),
      p(strong("Climate-driven phenology shift cascades into apple-quality change.")),
      p("Interactive companion to the paper figures. Open Fig 1–6 or SFig to see the manuscript image, then use Interactive for filters. The Data tab is a DT viewer (search, filter, download)."),
      h4("Orchards (n = 8)"),
      DT::dataTableOutput("regions_table", height = "280px"),
      h4("How to run"),
      tags$pre("install.packages(c('shiny','DT','ggplot2','dplyr','tidyr','readr','patchwork','scales','ggrepel','maps'))
shiny::runApp('.')"),
      h4("Deploy to shinyapps.io"),
      tags$pre("rsconnect::deployApp('.', appName = 'ShinyApple')"),
      p(
        "Source: ",
        tags$a(href = "https://github.com/heoseong-lab/ShinyApple", "github.com/heoseong-lab/ShinyApple")
      ),
      h4("Notes"),
      tags$ul(
        tags$li("Harvest date uses Bloom + GDL (harvest_bloomGDL), matching Fig 1–2."),
        tags$li("Each figure tab shows the manuscript image from www/Fig1 … www/SFig. Interactive panels recreate selected plots from CSV."),
        tags$li("Paper R scripts with original D:/ paths are in paper-scripts/ for reference.")
      ),
      span(textOutput("keepAlive"), style = "color:#ffffff; font-size:1px;")
    )
  ),

  tabPanel(
    "Fig 1 Phenology cascade",
    tabsetPanel(
      tabPanel("Paper figure", paper_figure("Fig1/Fig1_phenology_cascade.jpg", "Figure 1")),
      tabPanel(
        "Interactive",
        sidebarLayout(
          sidebarPanel(
            width = 3,
            ssp_input("fig1_ssp"),
            helpText("Panel b uses the selected SSP. Panel c shows all four SSPs.")
          ),
          mainPanel(width = 9, plotOutput("fig1", height = "820px"))
        )
      )
    )
  ),

  tabPanel(
    "Fig 2 National timeseries",
    tabsetPanel(
      tabPanel("Paper figure", paper_figure("Fig2/Fig2_national_timeseries.jpg", "Figure 2")),
      tabPanel(
        "Interactive",
        sidebarLayout(
          sidebarPanel(
            width = 3,
            checkboxGroupInput(
              "fig2_traits", "Traits",
              choices = trait_choices, selected = traits$key
            )
          ),
          mainPanel(width = 9, plotOutput("fig2", height = "640px"))
        )
      )
    )
  ),

  tabPanel(
    "Fig 3 Composite",
    tabsetPanel(
      tabPanel("Paper figure", paper_figure("Fig3/Fig3_composite.jpg", "Figure 3")),
      tabPanel(
        "Interactive",
        sidebarLayout(
          sidebarPanel(
            width = 3,
            selectInput("fig3_trait", "Trait", choices = trait_choices, selected = "CIRG"),
            helpText("Site series faceted by orchard elevation. Panel b–c of the paper figure are in Fig 4 response surface and the composite image.")
          ),
          mainPanel(width = 9, plotOutput("fig3", height = "640px"))
        )
      )
    )
  ),

  tabPanel(
    "Fig 4 Spatial color",
    tabsetPanel(
      tabPanel("Paper figure", paper_figure("Fig4/Fig4_spatial_color_labeled.jpg", "Figure 4")),
      tabPanel(
        "Interactive",
        sidebarLayout(
          sidebarPanel(
            width = 3,
            ssp_input("fig4_ssp"),
            selectInput("fig4_period", "Period", choices = period_levels, selected = "2081-2100"),
            helpText("Response surface and orchard CIRG. National rasters are shown in the Paper figure tab.")
          ),
          mainPanel(width = 9, plotOutput("fig4", height = "980px"))
        )
      )
    )
  ),

  tabPanel(
    "Fig 5 Area trends",
    tabsetPanel(
      tabPanel("Paper figure", paper_figure("Fig5/Fig5_area_trends.png", "Figure 5")),
      tabPanel(
        "Interactive",
        sidebarLayout(
          sidebarPanel(
            width = 3,
            helpText("Land-area statistics computed from the CIRG rasters (CSV in data/fig4_area).")
          ),
          mainPanel(width = 9, plotOutput("fig5_area", height = "720px"))
        )
      )
    )
  ),

  tabPanel(
    "Fig 6 Delta maps",
    tabsetPanel(
      tabPanel("Paper figure", paper_figure("Fig6/Fig6_delta_6panel_SSP585.jpg", "Figure 6")),
      tabPanel(
        "Interactive",
        sidebarLayout(
          sidebarPanel(
            width = 3,
            ssp_input("fig6_ssp"),
            helpText("Orchard-level change, 2081–2100 minus 2021–2040. National rasters are in the Paper figure tab.")
          ),
          mainPanel(width = 9, plotOutput("fig6", height = "720px"))
        )
      )
    )
  ),

  tabPanel(
    "SFig Observed vs predicted",
    paper_figure("SFig/SFig_obs_vs_pred.jpg", "Supplementary observed vs predicted")
  ),

  tabPanel(
    "Data",
    sidebarLayout(
      sidebarPanel(
        width = 3,
        selectInput("dataset", "Dataset", choices = dataset_choices, selected = "national"),
        checkboxGroupInput(
          "dt_traits", "Traits (national / site)",
          choices = trait_choices, selected = traits$key
        ),
        downloadButton("download_csv", "Download CSV")
      ),
      mainPanel(
        width = 9,
        DT::dataTableOutput("data_table")
      )
    )
  )
)

server <- function(input, output, session) {

  output$keepAlive <- renderText({
    req(input$count)
    paste("keep alive", input$count)
  })

  output$regions_table <- DT::renderDataTable({
    DT::datatable(
      regions,
      rownames = FALSE,
      options = list(dom = "t", paging = FALSE)
    )
  })

  output$fig1 <- renderPlot({
    req(input$fig1_ssp)
    plot_fig1(input$fig1_ssp)
  }, res = 110)

  output$fig2 <- renderPlot({
    keys <- input$fig2_traits
    if (is.null(keys) || !length(keys)) keys <- traits$key
    suppressMessages(plot_fig2(keys))
  }, res = 110)

  output$fig3 <- renderPlot({
    req(input$fig3_trait)
    plot_fig3(input$fig3_trait)
  }, res = 110)

  output$fig4 <- renderPlot({
    req(input$fig4_ssp, input$fig4_period)
    plot_fig4(input$fig4_ssp, input$fig4_period)
  }, res = 110)

  output$fig5_area <- renderPlot({
    plot_fig4_area()
  }, res = 110)

  output$fig6 <- renderPlot({
    req(input$fig6_ssp)
    plot_fig5(input$fig6_ssp)
  }, res = 110)

  current_table <- reactive({
    keys <- input$dt_traits
    if (is.null(keys) || !length(keys)) keys <- traits$key
    get_dataset(input$dataset, keys)
  })

  output$data_table <- DT::renderDataTable({
    DT::datatable(
      current_table(),
      filter = "top",
      rownames = FALSE,
      options = list(
        pageLength = 15,
        scrollX = TRUE,
        searchHighlight = TRUE
      )
    )
  })

  output$download_csv <- downloadHandler(
    filename = function() {
      sprintf("ShinyApple_%s.csv", input$dataset)
    },
    content = function(file) {
      readr::write_csv(current_table(), file)
    }
  )
}

shinyApp(ui, server)
