#
# This is a Shiny web application. You can run the application by clicking
# the 'Run App' button above.
#
# Find out more about building applications with Shiny here:
#
#    http://shiny.rstudio.com/
#

# ---------------- Required Packages ----------------- #
# install.packages(c(
#  "shiny",
#  "phyloseq",
#  "vegan",
#  "picante",
#  "ape",
#  "ggplot2",
#  "dplyr",
#  "tidyr",
#  "readr",
#  "tibble",
#  "ragg"
# ))




# ---------------- 1. Load Packages ----------------- #

library(readr)
library(phyloseq)
library(vegan)
library(picante)
library(ape)
library(ragg)
library(shiny)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)

# ---------------- 2. Define helper functions ----------------- #

source("read_data.R")
source("filtering.R")
source("create_phyloseq.R")
source("alpha_diversity.R")
source("beta_diversity.R")
source("plotting.R")
source("permanova.R")

# ---------------- 3. Define Shiny UI ----------------- #
ui <- fluidPage(

    # Application title
    titlePanel("Alpha and Beta Diversity"),

    # Sidebar layout
    sidebarPanel(
      fileInput("otu_file", "Upload abundance/feature table"),
      fileInput("metadata_file", "Upload metadata table"),
      fileInput("taxonomy_file", "Upload taxonomy table, optional"),
      fileInput("tree_file", "Upload phylogenetic tree, CURRENTLY NOT SUPPORTED"),
      
      selectInput(
        "delimiter",
        "File delimiter",
        choices = c("Comma" = ",", "Tab" = "\t", "Semicolon" = ";")
      ),
      
      uiOutput("group_var_ui"),
      uiOutput("color_var_ui"),
      
      checkboxInput(
        "apply_low_read_filter",
        "Apply low-read FeatureID filter",
        value = FALSE
      ),
      
      conditionalPanel(
        condition = "input.apply_low_read_filter == true",
        
        numericInput(
          "read_cutoff",
          "Read cutoff: X or fewer reads",
          value = 10,
          min = 0,
          step = 1
        ),
        
        numericInput(
          "low_sample_cutoff",
          "Remove FeatureID if this many samples have X or fewer reads",
          value = 1,
          min = 1,
          step = 1
        ),
        
        helpText(
          "Example: read cutoff = 10 and sample cutoff = 1 removes a FeatureID if any sample has 10 or fewer reads for that FeatureID. ",
          "Read cutoff = 10 and sample cutoff = 3 removes a FeatureID only if 3 or more samples have 10 or fewer reads."
        )
      ),
      
      hr(),
      
      selectInput(
        "alpha_metric",
        "Alpha-diversity metric",
        choices = c("Richness", "Shannon", "Simpson"),
        selected = "Shannon"
      ),
      
      uiOutput("alpha_metric_help"),
      
      selectInput(
        "beta_metric",
        "Beta-diversity metric",
        choices = c("Bray-Curtis" = "bray",
                    "Weighted UniFrac" = "wunifrac",
                    "Unweighted UniFrac" = "uunifrac")
      ),
      
      downloadButton("download_alpha_png", "Download alpha PNG"),
      downloadButton("download_pcoa_png", "Download PCoA PNG"),
      downloadButton("download_heatmap_png", "Download heatmap PNG")
    ),
        # Show a plot of the generated distribution
    mainPanel(
      tabsetPanel(
        
        tabPanel(
          "Alpha diversity",
          textInput(
            "alpha_title",
            "Alpha-diversity plot title",
            "Alpha diversity"
          ),
          plotOutput("alpha_plot", height = "600px"),
          downloadButton("download_alpha_png", "Download alpha PNG")
        ),
        
        tabPanel(
          "PCoA",
          textInput(
            "pcoa_title",
            "PCoA plot title",
            "Beta-diversity PCoA"
          ),
          plotOutput("pcoa_plot", height = "600px"),
          downloadButton("download_pcoa_png", "Download PCoA PNG")
        ),
        
        tabPanel(
          "Heatmap",
          textInput(
            "heatmap_title",
            "Heatmap title",
            "Beta-diversity distance heatmap"
          ),
          
          tags$div(
            style = "margin-bottom: 15px;",
            tags$p(
              tags$strong("How to interpret this heatmap: "),
              "Each tile shows the pairwise beta-diversity distance between two samples. ",
              "Lower distance values indicate that two samples are more similar in community composition. ",
              "Higher distance values indicate that two samples are more different."
            ),
            tags$p(
              "With the default color scale, darker purple colors represent lower distances, ",
              "so those samples are more similar. Brighter yellow colors represent higher distances, ",
              "so those samples are more dissimilar. The diagonal represents each sample compared with itself, ",
              "so those values should be zero or near zero."
            )
          ),
          
          plotOutput("heatmap_plot", height = "600px"),
          downloadButton("download_heatmap_png", "Download heatmap PNG")
        ),
        
        tabPanel(
          "PERMANOVA",
          selectInput(
            "permanova_analysis",
            "Analysis",
            choices = c(
              "SFM vs. FB" = "site",
              "SFM vertical profile: depth association" = "depth"
            )
          ),
          uiOutput("permanova_sample_selector"),
          conditionalPanel(
            condition = "input.permanova_analysis == 'depth'",
            uiOutput("permanova_profile_selector")
          ),
          helpText(
            "Both tests use Bray–Curtis distances between locations, calculated ",
            "after averaging the relative-abundance profiles of the selected soil ",
            "collections at each location. Leave all collections selected to use ",
            "every available replicate in the chosen analysis."
          ),
          verbatimTextOutput("permanova_result"),
          conditionalPanel(
            condition = "input.permanova_analysis == 'depth'",
            plotOutput("vertical_dissimilarity_plot", height = "450px")
          )
        )
      )
    )
)


# ---------------- 4. Define Shiny Server ----------------- #
server <- function(input, output, session) {
  
  uploaded_data_reactive <- reactive({
    req(input$otu_file, input$metadata_file)
    
    otu <- read_abundance_table(input$otu_file$datapath, input$delimiter)
    metadata <- read_metadata(input$metadata_file$datapath, input$delimiter)
    
    taxonomy <- NULL
    if (!is.null(input$taxonomy_file)) {
      taxonomy <- read_taxonomy(input$taxonomy_file$datapath, input$delimiter)
    }
    
    tree <- NULL
    if (!is.null(input$tree_file)) {
      tree <- ape::read.tree(input$tree_file$datapath)
    }
    
    filter_summary <- NULL
    filter_feature_report <- NULL
    
    if (isTRUE(input$apply_low_read_filter)) {
      
      filter_result <- filter_features_by_low_reads(
        otu_mat = otu,
        read_cutoff = input$read_cutoff,
        low_sample_cutoff = input$low_sample_cutoff
      )
      
      otu <- filter_result$otu_mat
      filter_summary <- filter_result$summary
      filter_feature_report <- filter_result$feature_report
    }
    
    list(
      otu = otu,
      metadata = metadata,
      taxonomy = taxonomy,
      tree = tree,
      filter_summary = filter_summary,
      filter_feature_report = filter_feature_report
    )
  })
  
  ps_reactive <- reactive({
    
    dat <- uploaded_data_reactive()
    
    create_phyloseq_object(
      otu_mat = dat$otu,
      metadata = dat$metadata,
      taxonomy = dat$taxonomy,
      tree = dat$tree
    )
  })
  
  metadata_vars <- reactive({
    ps <- ps_reactive()
    colnames(as.data.frame(phyloseq::sample_data(ps)))
  })
  
  output$group_var_ui <- renderUI({
    req(metadata_vars())
    selectInput("group_var", "Group by", choices = metadata_vars())
  })
  
  # will ask user to select metadata column to use for color scheme, default is "context"
  # if "context" doesnt exist, will default to "none"
  output$color_var_ui <- renderUI({
    req(metadata_vars())
    
    choices <- metadata_vars()
    
    default_color <- if ("context" %in% choices) {
      "context"
    } else {
      "None"
    }
    
    selectInput(
      "color_var",
      "Color samples by metadata column",
      choices = c("None", choices),
      selected = default_color
    )
  })
  
  alpha_df_reactive <- reactive({
    ps <- ps_reactive()
    alpha <- calculate_alpha(ps)
    
    if (!is.null(phyloseq::phy_tree(ps, errorIfNULL = FALSE))) {
      faith <- calculate_faith_pd(ps)
      alpha <- dplyr::left_join(alpha, faith[, c("SampleID", "FaithPD")], by = "SampleID")
    }
    
    alpha
  })
  
  output$alpha_metric_help <- renderUI({
    
    req(input$alpha_metric)
    
    description <- switch(
      input$alpha_metric,
      
      "Richness" = paste0(
        "Richness is the number of different FeatureIDs observed in a sample. ",
        "It measures how many distinct features are present, but it does not account for their relative abundances. ",
        "In this app, richness is calculated using vegan::specnumber(), which counts the number of FeatureIDs with nonzero abundance in each sample. ",
        "Higher richness means more unique observed features."
      ),
      
      "Observed" = paste0(
        "Richness is the number of different FeatureIDs observed in a sample. ",
        "It measures how many distinct features are present, but it does not account for their relative abundances. ",
        "In this app, richness is calculated using vegan::specnumber(), which counts the number of FeatureIDs with nonzero abundance in each sample. ",
        "Higher richness means more unique observed features."
      ),
      
      "Shannon" = paste0(
        "Shannon diversity accounts for both richness and evenness. ",
        "It increases when a sample contains more FeatureIDs and when abundances are more evenly distributed. ",
        "In this app, Shannon diversity is calculated using vegan::diversity(index = 'shannon'), which computes the Shannon entropy from the FeatureID abundance table. ",
        "Higher Shannon values generally indicate a more diverse community."
      ),
      
      "Simpson" = paste0(
        "Simpson diversity emphasizes evenness and the dominance structure of the community. ",
        "In this app, Simpson is calculated using vegan::diversity(index = 'simpson'), which returns 1 - D. ",
        "Higher values indicate greater diversity, while lower values indicate dominance by fewer FeatureIDs."
      ),
      
      "FaithPD" = paste0(
        "Faith's phylogenetic diversity measures the total phylogenetic branch length represented by the FeatureIDs in a sample. ",
        "It requires a phylogenetic tree with tip labels matching the FeatureIDs in the abundance table. ",
        "In this app, Faith's PD is calculated using picante::pd(), with include.root = FALSE, after matching the abundance table FeatureIDs to the phylogenetic tree tip labels. ",
        "Higher Faith's PD indicates that the sample contains features spanning more phylogenetic diversity."
      ),
      
      "No description available for this metric."
    )
    
    tags$div(
      style = "
      background-color: #f8f9fa;
      border-left: 4px solid #2c7fb8;
      padding: 10px;
      margin-bottom: 15px;
      font-size: 14px;
    ",
      tags$strong(paste0(input$alpha_metric, ": ")),
      description
    )
  })
  
  output$permanova_sample_selector <- renderUI({
    ids <- phyloseq::sample_names(ps_reactive())
    
    previous <- isolate(input$permanova_sample_ids)
    selected <- if (is.null(previous)) ids else intersect(previous, ids)
    
    selectizeInput(
      "permanova_sample_ids",
      "Samples to include",
      choices = ids,
      selected = selected,
      multiple = TRUE
    )  # closes selectizeInput()
  })   # closes renderUI({ ... })
    
    output$permanova_profile_selector <- renderUI({
      md <- methods::as(phyloseq::sample_data(ps_reactive()), "data.frame")
      validate(need(
        all(c("site", "profile_id") %in% names(md)),
        "Metadata must contain site and profile_id."
      ))
      
      site <- trimws(as.character(md[["site"]]))
      profiles <- trimws(as.character(md[["profile_id"]][site %in% "SFM"]))
      profiles <- sort(unique(profiles[!is.na(profiles) & nzchar(profiles)]))
      
      validate(need(length(profiles) > 0L, "No SFM profile IDs were found."))
      
      selectInput("permanova_profile", "SFM profile to analyze", choices = profiles)
    })
      
    permanova_result_reactive <- reactive({
      ps <- ps_reactive()
      req(input$permanova_analysis)
      
      validate(need(
        length(input$permanova_sample_ids) > 0L,
        "Select soil collections to include."
      ))
      
      profile <- NULL
      if (identical(input$permanova_analysis, "depth")) {
        validate(need(
          input$permanova_profile,
          "Choose an SFM profile from the dropdown above. If no dropdown appears, check that the SFM rows have a nonblank profile_id."
        ))
        profile <- input$permanova_profile
      }
      
      result <- tryCatch(
        run_location_permanova(
          ps = ps,
          sample_ids = input$permanova_sample_ids,
          analysis = input$permanova_analysis,
          profile_id = profile
        ),
        error = function(e) e
      )
      
      if (inherits(result, "error")) {
        validate(need(FALSE, conditionMessage(result)))
      }
      
      result
    })  # Closes permanova_result_reactive
    
    output$permanova_result <- renderPrint({
      result <- permanova_result_reactive()
      
      cat("Soil collections used:", result$n_collections, "\n")
      cat("Locations used:", nrow(result$locations), "\n\n")
      print(result$locations)
      
      cat("\nPERMANOVA: location-level Bray–Curtis\n")
      print(result$fit)
      
      if (identical(input$permanova_analysis, "depth")) {
        cat("\nExploratory: the permutation p-value does not account for",
            "spatial dependence along this single profile.\n")
      } else {
        cat("\nThis compares the sampled locations at SFM and FB.",
            "The permutation p-value assumes locations are exchangeable",
            "under the null; it does not adjust for spatial dependence.\n")
      }
    })  # Closes renderPrint
    
    output$vertical_dissimilarity_plot <- renderPlot({
      req(identical(input$permanova_analysis, "depth"))
      plot_vertical_dissimilarity(permanova_result_reactive())
    })
  
  alpha_plot_reactive <- reactive({
    alpha_df <- alpha_df_reactive()
    
    color_var <- input$color_var
    if (is.null(color_var) || color_var == "None") {
      color_var <- NULL
    }
    
    plot_alpha(
      alpha_df = alpha_df,
      metric = input$alpha_metric,
      group_var = input$group_var,
      color_var = color_var,
      title = input$alpha_title
    )
  })
  
  dist_reactive <- reactive({
    req(input$beta_metric)
    ps <- ps_reactive()
    
    switch(
      input$beta_metric,
      bray = calculate_bray(ps),
      wunifrac = calculate_unifrac(ps, weighted = TRUE),
      uunifrac = calculate_unifrac(ps, weighted = FALSE),
      stop("Unknown beta-diversity metric: ", input$beta_metric)
    )
  })
  
  pcoa_plot_reactive <- reactive({
    ps <- ps_reactive()
    dist_obj <- dist_reactive()
    
    color_var <- input$color_var
    if (is.null(color_var) || color_var == "None") {
      color_var <- NULL
    }
    
    plot_pcoa(
      ps = ps,
      dist_obj = dist_obj,
      color_var = color_var,
      title = input$pcoa_title
    )
  })
  
  heatmap_plot_reactive <- reactive({
    dist_obj <- dist_reactive()
    plot_distance_heatmap(dist_obj, title = input$heatmap_title)
  })
  
  output$alpha_plot <- renderPlot({
    alpha_plot_reactive()
  })
  
  output$pcoa_plot <- renderPlot({
    pcoa_plot_reactive()
  })
  
  output$heatmap_plot <- renderPlot({
    heatmap_plot_reactive()
  })
  
  output$validation_text <- renderPrint({
    
    dat <- uploaded_data_reactive()
    ps <- ps_reactive()
    
    cat("Abundance table after filtering:\n")
    cat("Number of samples:", ncol(dat$otu), "\n")
    cat("Number of features:", nrow(dat$otu), "\n\n")
    
    cat("Phyloseq object:\n")
    cat("Number of samples:", phyloseq::nsamples(ps), "\n")
    cat("Number of features:", phyloseq::ntaxa(ps), "\n\n")
    
    if (!is.null(dat$filter_summary)) {
      cat("Low-read FeatureID filter applied:\n")
      print(dat$filter_summary)
      cat("\n")
    } else {
      cat("Low-read FeatureID filter not applied.\n\n")
    }
    
    cat("Sample variables:\n")
    print(phyloseq::sample_variables(ps))
    
    if (!is.null(phyloseq::tax_table(ps, errorIfNULL = FALSE))) {
      cat("\nTaxonomy table uploaded.\n")
    } else {
      cat("\nNo taxonomy table uploaded.\n")
    }
    
    if (!is.null(phyloseq::phy_tree(ps, errorIfNULL = FALSE))) {
      cat("Phylogenetic tree uploaded.\n")
    } else {
      cat("No phylogenetic tree uploaded. Faith's PD and UniFrac unavailable.\n")
    }
  })
  
  output$download_alpha_png <- downloadHandler(
    filename = function() {
      "alpha_diversity.png"
    },
    content = function(file) {
      ragg::agg_png(file, width = 8, height = 5, units = "in", res = 600)
      print(alpha_plot_reactive())
      dev.off()
    }
  )
  
  output$download_pcoa_png <- downloadHandler(
    filename = function() {
      "pcoa_plot.png"
    },
    content = function(file) {
      ragg::agg_png(file, width = 7, height = 5, units = "in", res = 600)
      print(pcoa_plot_reactive())
      dev.off()
    }
  )
  
  output$download_heatmap_png <- downloadHandler(
    filename = function() {
      "distance_heatmap.png"
    },
    content = function(file) {
      ragg::agg_png(file, width = 8, height = 7, units = "in", res = 600)
      print(heatmap_plot_reactive())
      dev.off()
    }
  )
}


# ---------------- 5. Run app ----------------- #
shinyApp(ui, server)
