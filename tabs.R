

# tab panels for the shiny app =================================================
#
# create tab panels for the ui of the app #


# main tab ============================================================

# wrap nav_panels in function to ensure bookmarking of its inputs works
main.tab <- function(){
  
  bslib::nav_panel(
  
    title="Data Exploration",
    
    value = "data.exploration.tab",
    
    class = "bslib-page-dashboard",
    
    ## overview table =====
    overview.card <- bslib::card(
      full_screen = TRUE,
      max_height = "1000px",
      min_height = "300px",
      
      class = default.card.class,
      
      bslib::card_header(
        
        bslib.tooltip(
          
          shiny::span(
            "Overview",
            bsicons::bs_icon("question-circle-fill", title = "About this card")
          ),
          "This table summarizes the results of the screen in this paper."
        ),
        
        class = default.card.header.class
      ),
      
      bslib::card_body(
        reactable::reactableOutput(outputId = "overview.table",
                                   height = "100%")
      )
      
    ),
    
    shiny::uiOutput(outputId = "target.evidence.ui")
      
  )
  
}



# Help tab with tutorials ======================================================

help.tab <- function(){

  bslib::nav_panel(
    title="",

    value="help",

    icon = bsicons::bs_icon("question-lg"),

    ## help accordion ====
    bslib::accordion(
      id = "help.main.accordion",

      # do not open any panel by default
      open = FALSE,

      # only allow one panel to be open at once
      multiple = FALSE,

      ### Documentation accordion ====
      bslib::accordion_panel(
        title = shiny::strong("Documentation"),

        value = "documentation.accordion.panel",

        bslib::accordion(
          id = "documentation.accordion",
          open = FALSE,
          multiple = FALSE,
          
          bslib::accordion_panel(
            title = "About NEOsubstratesDB",
            value = "about",
            shiny::p("NEOsubstratesDB is a companion app to the publication ", shiny::tags$a('Shashikadze et al.',
                                                                                             href = paper.link,
                                                                                             target = '_blank'), 
                     ", intended to enable easy exploration of its neosubstrates data."),
            shiny::p("The app offers two main views:",
                     shiny::tags$ul(
                       shiny::tags$li("a table providing an overview over the neosubstrate genes that were found, 
                                      with a summary of the best fold-changes in proteomics and ubiquitinomics experiments over all compounds regulating the gene"),
                       shiny::tags$li("upon selection of a target gene: a detailed view with volcano plots for each compound and 
                                      experiment for which data is available.")
                     )
                    )
          ),
          
          bslib::accordion_panel(
            title = "Table View",
            value = "table.view",
            
            shiny::p("The overview table displays information contained in Table S4 from Shashikadze et al.", 
                     "For more details on how the data was generated, please refer to the ",
                     shiny::tags$a('publication itself',
                                   href = paper.link,
                                   target = '_blank'),
                     ".")
            
          ),
          
          bslib::accordion_panel(
            title = "Detailed View",
            value = "detailed.view",
            
            shiny::p("To select a gene for closer inspection of the underlying layers of evidence for considering it as a neosubstrate, 
                     you can either click on a row in the table or select the gene of interest from the dropdown menu in the sidebar on the left."),
            shiny::p("Below the table, another view opens, containing a small tab with volcano plots for each compound that met the criteria for 
                     being considered a degrader of the selected gene.",
                     "A volcano plot is shown for each experiment that the currently selected compound was included in.",
                     "For proteomics experiments, you can compare the gene regulations to the available ubiquitinomics data by clicking on the 
                     'Compare to Ubiquitinomics' button below the respective volcano plot.")
            
          ),
          
          bslib::accordion_panel(
            title = "Cite",
            value = "citation",
            shiny::p("When using NEOsubstratesDB and/or the plots provided in this app in your own work, please cite ",
                     shiny::tags$a('Shashikadze et al.',
                                   href = paper.link,
                                   target = '_blank')
                     , ".")
          )
        )

      ),

      ### FAQs accordion ====
      bslib::accordion_panel(
        title = shiny::strong("FAQ"),

        value = "faq.accordion.panel",
        
        bslib::accordion(
          id = "faq.accordion",
          open = FALSE,
          multiple = FALSE,
          
          bslib::accordion_panel(
            title = "How can I make the plots or tables bigger?",
            value = "plot.size",
            icon = bslib:::full_screen_toggle_icon(),
            shiny::p("When hovering over the card containing the plot or table, an icon will appear in the bottom right corner. Click this icon to expand the plot or table to full screen mode."),
            shiny::p("Additionally, you can also hide the sidebar on the left by clicking the icon above the sidebar to gain more space for the table and plot.")
          ),
          
          bslib::accordion_panel(
            title = "How can I download a plot?",
            value = "plot.download",
            icon = bsicons::bs_icon(name = "download", title = "download icon"),
            shiny::p("Use the icon in the top right corner of the card containing the plot to download it in the specified height and width dimensions.")
          ),
          
          # bslib::accordion_panel(
          #   title = "How can I download a table?",
          #   value = "table.download",
          #   icon = bsicons::bs_icon(name = "download", title = "download icon"),
          #   shiny::p("Use the icon in the top right corner of the card containing the table to download it as an .xlsx file.")
          # ),
          
          bslib::accordion_panel(
            title = "Can I view the app in dark mode?",
            value = "dark.mode",
            icon = bsicons::bs_icon(name = "moon", title = "dark mode icon"),
            shiny::p("Yes, to switch between light and dark mode, click on the sun/moon icon at the right of the top navigation bar.")
          )
          
        )

      )

    )

  )

}

