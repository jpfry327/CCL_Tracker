library(shiny)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)

# Load data
tpm_wide <- read_tsv('data/tpm.tsv')      # wide: gene_name + one col per replicate
meta     <- read_tsv('data/meta.tsv')     # sample_id, sample_type, replicate

# Helper: filter to genes, pivot long, join metadata
get_long <- function(genes, include_pdx) {
  tpm_wide %>%
    filter(gene_name %in% genes) %>%
    pivot_longer(-gene_name, names_to = "replicate", values_to = "TPM") %>%
    left_join(meta, by = "replicate") %>%
    { if (!include_pdx) filter(., sample_type == "Cell Line") else . }
}

# UI
ui <- fluidPage(
  titlePanel("Chordoma Cell Line Expression Tracker"),
  
  tabsetPanel(
    
    tabPanel("Single Gene Analysis",
             sidebarLayout(
               sidebarPanel(
                 selectizeInput("single_gene", "Gene Name:", choices = NULL, selected = NULL),
                 checkboxInput("include_pdx_single", "Include PDXs", value = FALSE),
                 width = 3
               ),
               mainPanel(plotOutput("single_gene_plot", height = "600px"))
             )
    ),
    
    tabPanel("Multiple Gene Analysis",
             sidebarLayout(
               sidebarPanel(
                 textAreaInput("multi_genes", "Gene Names (one per line):",
                               value = "ZNF385B\nCA3\nWWP2", rows = 6),
                 checkboxInput("include_pdx_multi", "Include PDXs", value = FALSE),
                 width = 3
               ),
               mainPanel(plotOutput("multi_gene_plot", height = "600px"))
             )
    )
  )
)

# Server
server <- function(input, output, session) {
  updateSelectizeInput(session, "single_gene", 
                       choices = sort(tpm_wide$gene_name), 
                       selected = "SOX9", 
                       server = TRUE)
  # --- Single gene ---
  single_long <- reactive({
    req(input$single_gene)
    gene <- str_trim(input$single_gene)
    get_long(gene, input$include_pdx_single)
  })
  
  output$single_gene_plot <- renderPlot({
    df <- single_long()
    gene <- str_trim(input$single_gene)
    
    if (nrow(df) == 0) {
      return(ggplot() +
               annotate("text", x = 0.5, y = 0.5,
                        label = paste("No data found for gene:", gene), size = 6) +
               theme_void())
    }
    
    plot_data <- df %>%
      group_by(sample_id) %>%
      summarize(median_TPM = median(TPM), sd_TPM = sd(TPM), .groups = "drop")
    
    ggplot(plot_data, aes(x = reorder(sample_id, median_TPM))) +
      geom_bar(aes(y = log10(median_TPM + 1)),
               stat = "identity", fill = "steelblue", alpha = 0.7) +
      geom_errorbar(aes(
        ymin = log10(pmax(median_TPM - sd_TPM, 0) + 1),
        ymax = log10(median_TPM + sd_TPM + 1)), width = 0.4) +
      geom_point(data = df, aes(x = sample_id, y = log10(TPM + 1)),
                 size = 2, alpha = 0.6) +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 10),
            axis.title = element_text(size = 12),
            plot.title = element_text(size = 14, face = "bold")) +
      labs(title = paste(gene, "expression"), x = "Sample", y = "log10(TPM + 1)")
  })
  
  # --- Multiple genes ---
  multi_long <- reactive({
    req(input$multi_genes)
    genes <- str_trim(unlist(str_split(input$multi_genes, "\n")))
    genes <- genes[genes != ""]
    req(length(genes) > 0)
    get_long(genes, input$include_pdx_multi)
  })
  
  output$multi_gene_plot <- renderPlot({
    df <- multi_long()
    genes <- str_trim(unlist(str_split(input$multi_genes, "\n")))
    genes <- genes[genes != ""]
    
    if (nrow(df) == 0) {
      return(ggplot() +
               annotate("text", x = 0.5, y = 0.5,
                        label = paste("No data found for genes:", paste(genes, collapse = ", ")),
                        size = 6) +
               theme_void())
    }
    
    plot_data <- df %>%
      group_by(sample_id, gene_name) %>%
      summarize(mean_TPM = mean(log10(TPM + 1)), .groups = "drop")
    
    ggplot(plot_data, aes(x = reorder(sample_id, mean_TPM, min), y = mean_TPM)) +
      geom_boxplot(alpha = 0.5) +
      geom_point(aes(color = gene_name), size = 3, alpha = 0.8) +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 10),
            axis.title = element_text(size = 12),
            plot.title = element_text(size = 14, face = "bold"),
            legend.position = "right") +
      labs(title = paste("Expression of", length(genes), "genes"),
           subtitle = paste(genes, collapse = ", "),
           x = "Sample", y = "log10(TPM + 1)", color = "Gene")
  })
}

shinyApp(ui = ui, server = server)