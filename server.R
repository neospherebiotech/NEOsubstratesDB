## description =============================================
##
## server.R contains all computation of the app (ischeller) #


# create the server of the Shiny app ===========
#
# server is used for creating the app in app.R #

server <- function(input, output, session) {
  
  # version tracking ===========================================================
  
  # Check version on startup
  observe({
    session$sendCustomMessage('checkVersion', current.app.version)
  })
  
  # Read changelog and extract current version
  changelog <- reactive({
    
    last.seen.version <- input$lastSeenVersion
    
    lines <- readLines("changelog.md")
    
    version.lines <- grep("## Version", lines, value = TRUE)
    all.versions <- gsub("## Version ", "", version.lines)
    all.versions <- gsub(" (.*)$", "", all.versions)
    if(is.null(input$lastSeenVersion)){
      newer.versions <- all.versions
    } else{
      newer.versions <- all.versions[seq_len(which(all.versions == last.seen.version)-1)]
    }
    
    changelog.accordion.panels <- lapply(newer.versions, function(version){
      
      # Find the section for current version
      version.pattern <- paste0("## Version ", version)
      start.idx <- which(grepl(version.pattern, lines, fixed = TRUE))
      
      if (length(start.idx) == 0) return(NULL)
      
      # Find next version header or end of file
      next.version <- which(grepl("## Version", lines[-c(1:start.idx[1])]))
      if (length(next.version) > 0) {
        end.idx <- start.idx + next.version[1] - 1
      } else {
        end.idx <- length(lines)
      }
      
      # Extract and convert to HTML
      version.text <- paste(lines[(start.idx+1):end.idx], collapse = "\n")
      
      return(
        bslib::accordion_panel(
          title = shiny::strong(paste("Version", version)),
          value = paste0("version_", gsub("\\.", "_", version)),
          shiny::HTML(
            gsub("h3", "h5", 
                 markdown::markdownToHTML(text = version.text, fragment.only = TRUE)
            )
          )
        )
      )
    })
    
    if(length(changelog.accordion.panels) > 1){
      return(
        bslib::accordion(
          id = "changelog.accordion",
          open = paste0("version_", gsub("\\.", "_", current.app.version)),
          multiple = FALSE,
          # workaround to have multiple=FALSE working: split adding of accordion_panels into two chunks
          changelog.accordion.panels[1],
          changelog.accordion.panels[seq(2, length(changelog.accordion.panels))]
        )
      )
    } else{
      return(
        bslib::accordion(
          id = "changelog.accordion",
          open = paste0("version_", gsub("\\.", "_", current.app.version)),
          multiple = FALSE,
          changelog.accordion.panels
        )
      )
      
    }
  })
  
  observeEvent(input$showChangelog, {
    shiny::showModal(shiny::modalDialog(
      title = ifelse(is.null(input$lastSeenVersion),
                     "Recent App Changes",
                     paste("Changes since Version", input$lastSeenVersion)),
      changelog(),
      size = "m",
      easyClose = TRUE,
      footer = shiny::actionButton("dismissChangelog", "Got it!")
    ))
  })
  
  # Mark version as seen
  observeEvent(input$dismissChangelog, {
    session$sendCustomMessage('markVersionSeen', current.app.version)
    removeModal()
  })

  
  # main server content ========================================================

  ## data exploration tab ======================================================
  
  ### overview table ===========================================================
  
  reactable.reactive <- shiny::reactiveValues(
    theme = "light",
    selected.target = NULL
  )
  
  output$overview.table <- reactable::renderReactable({
    
    paper.data.plot <- paper.data #%>% 
      # dplyr::mutate(`Adjusted.p-value.-log10(Proteomics)` = cut(`Adjusted.p-value.-log10(Proteomics)`, 
      #                                                           breaks = c(1, 5, 10, 15, 20, 100), labels = FALSE, right = FALSE),
      #               `Adjusted.p-value.-log10(Ubiqutinomics)` = cut(`Adjusted.p-value.-log10(Ubiqutinomics)`, 
      #                                                           breaks = c(1, 5, 10, 15, 20, 100), labels = FALSE, right = FALSE))
    
    reactable::reactable(paper.data.plot,
                         defaultColDef = reactable::colDef(
                           header = function(value){
                             tmp <- gsub("_", " ", gsub("\\.", " ", value))
                             tmp <- tools::toTitleCase(tmp)
                             tmp <- gsub("et Al", "et al.", tmp)
                             stringr::str_trim(tmp)
                           },
                           align = "center",
                           cell = reactablefmtr::data_bars(paper.data.plot,
                                                           text_position = "outside-base",  # above, outside-base, inside-end
                                                           number_fmt = scales::label_number(accuracy = 0.01)) # scales::label_scientific() # scales::label_number_auto()
                         ),
                         columns = list(
                           "Adjusted.p-value.-log10(Ubiqutinomics)" = reactable::colDef(
                           #   cell = reactablefmtr::bubble_grid(
                           #     data = paper.data.plot,
                           #     show_text = FALSE#,
                           #     # min_value = 0#,
                           #     # max_value = 5
                           #   ),
                           #   align = "center",
                             # style = reactablefmtr::color_scales(paper.data.plot, colors = c("white", "firebrick"), show_text = FALSE),
                             # name = "-log10(Adjusted P-Value)"
                             name = "Significance",
                             show = FALSE
                           ),
                           "Adjusted.p-value.-log10(Proteomics)" = reactable::colDef(
                             # cell = reactablefmtr::bubble_grid(
                             #   data = paper.data.plot,
                             #   show_text = FALSE#,
                             #   # min_value = 0#,
                             #   # max_value = 5
                             # ),
                             # align = "center",
                             # style = reactablefmtr::color_scales(paper.data.plot, colors = c("white", "firebrick"), show_text = FALSE),
                             # name = "-log10(Adjusted P-Value)"
                             name = "Significance",
                             show = FALSE
                           ),
                           "Adjusted.p-value.(Ubiqutinomics)" = reactable::colDef(
                             name = "Adjusted.P-value",
                             width = 150,
                             cell = numeric.js.precision.func,
                             align = "center",
                             style = reactablefmtr::color_scales(paper.data.plot, color_by = "Adjusted.p-value.-log10(Ubiqutinomics)", colors = c("orange", "chocolate"))#, colors = c("white", "#15607A")) #"firebrick"
                           ),
                           "Adjusted.p-value.(Proteomics)" = reactable::colDef(
                             name = "Adjusted.P-value",
                             width = 150,
                             cell = numeric.js.precision.func,
                             align = "center",
                             style = reactablefmtr::color_scales(paper.data.plot, color_by = "Adjusted.p-value.-log10(Proteomics)", colors = c("orange", "chocolate"))#"#FA8C00" #, colors = c("white", "#15607A"))#"firebrick"
                           ),
                           "Compound.IDs" = reactable::colDef(
                             show = FALSE
                           ),
                           "Protein.sequence.positions" = reactable::colDef(
                             show = FALSE
                           ),
                           "Max.log2.fold-change.(Ubiqutinomics)" = reactable::colDef(
                             name = "Max.log2.fold-change",
                             minWidth = 250
                           ),
                           "Min.log2.fold-change.(Proteomics)" = reactable::colDef(
                             name = "Min.log2.fold-change",
                             minWidth = 250
                           ),
                           "G-loop.-.Petzold.et.al" = reactable::colDef(
                             align = "center",
                             width = 175,
                             filterInput = filter.dropdown("overview.table"),
                             filterMethod = categorical.exact.match.filter.column
                           ),
                           "gene" = reactable::colDef(
                             minWidth = 150
                           ),
                           "compounds" = reactable::colDef(
                             width = 125,
                             cell = reactablefmtr::data_bars(paper.data.plot,
                                                             text_position = "outside-base",  # above, outside-base, inside-end
                                                             number_fmt = scales::label_number(accuracy = 1))
                           ),
                           "Reference(s)" = reactable::colDef(cell = function(value, index) {
                             if(!is.null(value) && !is.na(value) && value != ""){
                               # Render as a link
                               htmltools::tags$a(href = value, target = "_blank", as.character(value))
                             } else{
                               value
                             }
                           }),
                           "Neosubstrate.category" = reactable::colDef(
                             filterInput = filter.dropdown("overview.table"),
                             filterMethod = categorical.exact.match.filter.column
                           )
                         ),
                         columnGroups = list(
                           reactable::colGroup(name = "Ubiquitinomics",
                                               columns = c("Max.log2.fold-change.(Ubiqutinomics)",
                                                           "Adjusted.p-value.(Ubiqutinomics)",
                                                           "Adjusted.p-value.-log10(Ubiqutinomics)"),
                                               headerVAlign = "bottom"),
                           reactable::colGroup(name = "Proteomics",
                                               columns = c("Min.log2.fold-change.(Proteomics)",
                                                           "Adjusted.p-value.(Proteomics)",
                                                           "Adjusted.p-value.-log10(Proteomics)"),
                                               headerVAlign = "bottom",
                                               headerStyle = list(
                                                 `border-right` = "2px solid #cccccc" #555 # Darker separator
                                               ))
                         ),
                         sortable = TRUE,
                         filterable = TRUE,
                         resizable = TRUE,
                         striped = TRUE,
                         bordered = FALSE,
                         highlight = TRUE,
                         pagination = TRUE,
                         defaultPageSize = 50, 
                         theme = reactable.theme.selector(reactable.reactive$theme),
                         selection = "single",
                         onClick = "select"
    )
    
  })
  
  ### evidence layer plots =====================================================
  
  shiny::observeEvent(reactable::getReactableState("overview.table", "selected"), {
    tbl.idx <- reactable::getReactableState("overview.table", "selected")
    
    if(!is.null(tbl.idx)){
      selected.target <- paper.data[tbl.idx,]$gene
    } else{
      selected.target <- NULL
    }
    
    shiny::updateSelectizeInput(inputId = "target.gene",
                                selected = selected.target,
                                choices = sort(unique(paper.data$gene)))
  }, ignoreNULL = FALSE)
  
  shiny::observeEvent(input$target.gene, {
    reactable.reactive$selected.target <- which(paper.data$gene == input$target.gene)
    
    if(!is.null(input$target.gene)){
      reactable.filter.call <- glue::glue("Reactable.setFilter('overview.table', 'gene', '{input$target.gene}')")
    } else{
      reactable.filter.call <- glue::glue("Reactable.setFilter('overview.table', 'gene', '')")
    }
    shinyjs::runjs(code = reactable.filter.call)
    
  }, ignoreNULL = FALSE)
  
  #### ui for plot cards =====
  
  output$target.evidence.ui <- shiny::renderUI({
    shiny::req(length(reactable.reactive$selected.target) > 0)
     
    selected.row <- paper.data[reactable.reactive$selected.target,]
    target.gene <- selected.row$gene
    
    selected.conditions <- strsplit(selected.row$Compound.IDs, split = " & ", fixed = TRUE)[[1]]
    
    nav.panels <- lapply(selected.conditions, function(cond){
      
      cards.to.include <- lapply(evidence.layer.exp.names, function(exp.name){
        
        if(exp.name != "hek.crbn.6h.screen"){
          exp.data <- get(exp.name)
          plate.exp.name <- exp.name
          if(exp.name != "ubiquitinomics"){
            plate.exp.name <- paste0("plate.id.", exp.name)
          }
        }
        
        if(exp.name == "hek.crbn.6h.screen" || 
           length(exp.data %>%
                  dplyr::filter(condition == cond) %>%
                  dplyr::pull(!!as.symbol(plate.exp.name))) != 0){
          
          volcano.plot.output.id <- paste0("volcano_plot__", target.gene, "__", exp.name, "__", cond)
          compare.btn.id <- paste0("compare.to.ubi__", target.gene, "__", exp.name, "__", cond, ".btn")
          
          return(
            bslib::card(
              min_height = "500px",
              max_height = "500px",
              full_screen = TRUE,
              class = gsub("primary", "secondary", default.card.class),
              
              bslib::card_header(
                card.title(exp.name),
                plot.download.ui(volcano.plot.output.id),
                class = gsub("primary", "secondary", default.card.header.class)
              ), 
              bslib::card_body(
                shiny::plotOutput(outputId = volcano.plot.output.id,
                                  click = paste0(volcano.plot.output.id, "__click"), 
                                  brush = paste0(volcano.plot.output.id, "__brush"))
              ),
              bslib::card_footer(
                if(exp.name != "ubiquitinomics"){
                  shiny::actionButton(inputId = compare.btn.id,
                                      label = "Compare to Ubiquitinomics", 
                                      class = "btn-sm btn-secondary text-white mx-auto")
                } else{
                  shiny::div(style = "visibility: hidden;",
                    shiny::actionButton(inputId = compare.btn.id,
                                        label = "Compare to Ubiquitinomics", 
                                        class = "btn-sm btn-secondary text-white mx-auto")
                  )
                },
                class = "card-footer d-flex"
              )
            )
          )
        } else{
          return(NULL)
        }
        
      })
      cards.to.include <- cards.to.include[!sapply(cards.to.include, is.null)]
      
      return(
        bslib::nav_panel(
          title = paste0("Compound: ", cond),
          value = cond,
          
          bslib::layout_column_wrap(
            width = "450px",
            heights_equal = "all",
            gap = "0.5rem",
            
            !!!cards.to.include
          )
        
        )
      )
    })
    
    bslib::card(
      full_screen = FALSE,
      class = default.card.class,

      bslib::card_header(
        selected.row$gene, ": Available Evidence Layers",
        bslib.tooltip(
          trigger = shiny::actionButton(inputId = "clear.labels.btn",
                                        label = "Clear Additional Labels",
                                        class = "btn-sm btn-light"),
          "Use this button to clear all labels that you have manually added by clicking or selecting points in the plots.",
          placement = "top"
        ),
        bslib.tooltip(
          trigger = bsicons::bs_icon("question-circle-fill", title = "About this card"),
          "These plots display the available layers of evidence for the selected target gene.
          You can label additional points in each plot by clicking on it or selecting several points at once."
        ),
        class = default.card.header.class
      ),
      bslib::navset_card_underline(
        id = "condition.tabs",
        !!!nav.panels
      )
    )
    
  })
  
  #### plot colors (light/dark mode adjusted) ==================================
  
  volcano.colors.light <- c("n.s." = "grey40", "DOWN" = "darkred", "UP" = "darkblue") 
  volcano.colors.dark  <- c("n.s." = "grey80", "DOWN" = "#FF6B6B", "UP" = "#5B8FFF")
  
  volcano.plot.colors <- shiny::reactive({
    if (input$theme.mode == "dark") volcano.colors.dark else volcano.colors.light
  })
  
  comparison.plot.colors.light <- c(
    "Both"      = "#018571",
    "Proteome"  = "navy",
    "Ubiquitinome" = "firebrick3",
    "n.s."         = "grey40")
  comparison.plot.colors.dark <- c(
    "Both"         = "#00C9A7",  
    "Proteome"     = "#5B8FFF",  
    "Ubiquitinome" = "#FF6B6B",  
    "n.s."         = "grey80")
  
  comparison.plot.colors <- shiny::reactive({
    if (input$theme.mode == "dark") comparison.plot.colors.dark else comparison.plot.colors.light
  })
  
  
  #### plot outputs ============================================================
  
  additional.labels <- shiny::reactiveValues() # data.frame()
  plot.data <- shiny::reactiveValues()
  
  shiny::observeEvent(input$clear.labels.btn, {
    plot.ids <- names(additional.labels)
    for(p in plot.ids){
      additional.labels[[p]] <- NULL
    }
  })
  
  observed.buttons <- shiny::reactiveValues()
  observed.events <- shiny::reactiveValues()
  
  shiny::observeEvent({
    reactable.reactive$selected.target
    input$condition.tabs
  }, {
    shiny::req(length(reactable.reactive$selected.target) > 0)
    shiny::req(input$condition.tabs)
    
    selected.row <- paper.data[reactable.reactive$selected.target,]
    target.gene <- selected.row$gene
    selected.conditions <- strsplit(selected.row$Compound.IDs, split = " & ", fixed = TRUE)[[1]]
    
    current.condition <- input$condition.tabs
    
    lapply(evidence.layer.exp.names, function(cur.exp.name){
      
      if(cur.exp.name == "hek.crbn.6h.screen"){
        exp.data <- cmpds.data.screening
        condition.col.name <- "CMPD"
        analysis.col.name <- "OUTPUT"
      } else{
        exp.data <- get(cur.exp.name)
        condition.col.name <- "condition"
        analysis.col.name <- cur.exp.name
        if(cur.exp.name != "ubiquitinomics"){
          analysis.col.name <- paste0("plate.id.", cur.exp.name)
        }
      }
      exp.type <- ifelse(cur.exp.name == "ubiquitinomics", "ubiquitinomics", "proteomics")
      
      volcanoplot.reactive.vals <- shiny::reactiveValues(
        download.filename = paste0("volcano-plot-", target.gene,
                                   "-", cur.exp.name,
                                   "-", current.condition),
        scale = pscale
      )
      
      # volcano plot =====================================================
      
      volcano.plot.id <- paste0("volcano_plot__", target.gene, "__", cur.exp.name, "__", current.condition)
      output[[volcano.plot.id]] <- shiny::renderPlot({
        shiny::req(input$condition.tabs == current.condition)
        volcano.plot.gg <- create.volcano.plot(target.gene = target.gene,
                                               which.condition = current.condition,
                                               which.experiment.type = exp.type,
                                               which.analysis = exp.data %>%
                                                 dplyr::filter(!!as.symbol(condition.col.name) == current.condition) %>%
                                                 dplyr::pull(!!as.symbol(analysis.col.name)),
                                               additional.labels = additional.labels[[volcano.plot.id]],
                                               volcano.data.reactive.vals = plot.data,
                                               plot.id = volcano.plot.id,
                                               volcano.plot.colors = volcano.plot.colors())
        volcanoplot.reactive.vals$ggplot.obj <- volcano.plot.gg
        volcano.plot.gg
      }, bg = "transparent") %>% shiny::bindCache(current.condition, target.gene, cur.exp.name, 
                                                  additional.labels[[volcano.plot.id]], volcano.plot.colors(),
                                                  input$theme.mode,
                                                  cache = "app")
      
      plot.download.module.server(id = volcano.plot.id,
                                  reactive.vals = volcanoplot.reactive.vals)
      
      
      ## volcano plot click or brush observe events ============================
      
      # Only create observers if they don't exist yet
      click.event.id <- paste0(volcano.plot.id, "__click")
      if (is.null(observed.events[[click.event.id]])) {
        observed.events[[click.event.id]] <- shiny::observeEvent(input[[click.event.id]], {
          shiny::req(!is.null(plot.data[[volcano.plot.id]]))
          shiny::req(nrow(plot.data[[volcano.plot.id]]) > 0)
          
          click <- input[[click.event.id]]
          
          # Find nearest point - this is efficient even with many points
          nearest <- shiny::nearPoints(plot.data[[volcano.plot.id]], click,
                                       threshold = 5, maxpoints = NULL)
          
          if(nrow(nearest) > 0) {
            additional.labels[[volcano.plot.id]] <- rbind(additional.labels[[volcano.plot.id]], nearest)
          }
        }, ignoreInit = TRUE)
      }
      brush.event.id <- paste0(volcano.plot.id, "__brush")
      if (is.null(observed.events[[brush.event.id]])) {
        observed.events[[brush.event.id]] <- shiny::observeEvent(input[[brush.event.id]], {
          shiny::req(!is.null(plot.data[[volcano.plot.id]]))
          shiny::req(nrow(plot.data[[volcano.plot.id]]) > 0)
          
          brush <- input[[brush.event.id]]
          
          # Find nearest point - this is efficient even with many points
          brushed <- shiny::brushedPoints(plot.data[[volcano.plot.id]], brush)
          
          if(nrow(brushed) > 0) {
            additional.labels[[volcano.plot.id]] <- rbind(additional.labels[[volcano.plot.id]], brushed)
          }
          
          # Clear the brush immediately after processing
          session$resetBrush(brush.event.id)
        }, ignoreInit = TRUE)
      }
      
      
      # comparison scatterplot to ubi data =====================================
      
      if(cur.exp.name != "ubiquitinomics"){
        
        scatterplot.id <- paste0("scatterplot.ubi.vs.", cur.exp.name, "__", target.gene, "__", current.condition)
        
        scatterplot.reactive.vals <- shiny::reactiveValues(
          download.filename = paste0("comparison-scatterplot-", target.gene,
                                     "-", current.condition,
                                     "-", cur.exp.name, "-vs-ubiquitinomics"),
          scale = pscale
        )
        
        # Only create observer if it doesn't exist yet
        btn.id <- paste0("compare.to.ubi__", target.gene, "__", cur.exp.name, "__", current.condition, ".btn")
        if (is.null(observed.buttons[[btn.id]])) {
          observed.buttons[[btn.id]] <- shiny::observeEvent(input[[btn.id]], {
            show.scatterplot.modal(cur.exp.name, condition = current.condition, plot.id = scatterplot.id)
            scatterplot.reactive.vals$modal.trigger <- Sys.time()
          }, ignoreInit = TRUE)
        }
        
        output[[scatterplot.id]] <- shiny::renderPlot({
          shiny::req(input$condition.tabs == current.condition)
          comparison.scatterplot.gg <- create.comparison.scatterplot(target.gene = target.gene,
                                                                     which.condition = current.condition,
                                                                     which.proteomics.analysis = exp.data %>%
                                                                       dplyr::filter(!!as.symbol(condition.col.name) == current.condition) %>%
                                                                       dplyr::pull(!!as.symbol(analysis.col.name)),
                                                                     which.ubiquitinomics.analysis = ubiquitinomics %>%
                                                                       dplyr::filter(condition == current.condition) %>%
                                                                       dplyr::pull(ubiquitinomics),
                                                                     additional.labels = additional.labels[[scatterplot.id]],
                                                                     scatterplot.data.reactive.vals = plot.data,
                                                                     plot.id = scatterplot.id,
                                                                     comparison.plot.colors = comparison.plot.colors())
          scatterplot.reactive.vals$ggplot.obj <- comparison.scatterplot.gg
          comparison.scatterplot.gg
        }, bg = "transparent") %>% shiny::bindCache(current.condition, target.gene, cur.exp.name, 
                                                    additional.labels[[scatterplot.id]], comparison.plot.colors(),
                                                    input$theme.mode,
                                                    cache = "app")
        
        plot.download.module.server(id = scatterplot.id,
                                    reactive.vals = scatterplot.reactive.vals)
        
        ## comparison scatterplot click or brush observe events ==========
        # Only create observers if they don't exist yet
        scatter.click.event.id <- paste0(scatterplot.id, "__click")
        if (is.null(observed.events[[scatter.click.event.id]])) {
          observed.events[[scatter.click.event.id]] <- shiny::observeEvent(input[[scatter.click.event.id]], {
            shiny::req(!is.null(plot.data[[scatterplot.id]]))
            shiny::req(nrow(plot.data[[scatterplot.id]]) > 0)
            
            click <- input[[scatter.click.event.id]]
            
            # Find nearest point - this is efficient even with many points
            nearest <- shiny::nearPoints(plot.data[[scatterplot.id]], click, 
                                         threshold = 5, maxpoints = NULL)
            
            if(nrow(nearest) > 0) {
              additional.labels[[scatterplot.id]] <- rbind(additional.labels[[scatterplot.id]], nearest)
            }
          }, ignoreInit = TRUE)
        }
        scatter.brush.event.id <- paste0(scatterplot.id, "__brush")
        if (is.null(observed.events[[scatter.brush.event.id]])) {
          observed.events[[scatter.brush.event.id]] <- shiny::observeEvent(input[[scatter.brush.event.id]], {
            shiny::req(!is.null(plot.data[[scatterplot.id]]))
            shiny::req(nrow(plot.data[[scatterplot.id]]) > 0)
            
            brush <- input[[scatter.brush.event.id]]
            
            # Find nearest point - this is efficient even with many points
            brushed <- shiny::brushedPoints(plot.data[[scatterplot.id]], brush)
            
            if(nrow(brushed) > 0) {
              additional.labels[[scatterplot.id]] <- rbind(additional.labels[[scatterplot.id]], brushed)
            }
            
            # Clear the brush immediately after processing
            session$resetBrush(scatter.brush.event.id)
          }, ignoreInit = TRUE)
        }
        
      }
      
    }) # end lapply
        
  })

  ### protein sequence positions ======
  
  output$protein.sequence.positions <- shiny::renderUI({
    
    shiny::req(length(reactable.reactive$selected.target) > 0)
    
    selected.row <- paper.data[reactable.reactive$selected.target,]
    
    modified.positions <- selected.row$Protein.sequence.positions # union across conditions
    modified.positions <- strsplit(modified.positions, split = " & ", fixed = TRUE)[[1]]
    
    bslib::card(
      
      full_screen = TRUE, 
      class = default.card.class, 
      
      bslib::card_header(
        "Modified Protein Sequence Positions",
        class = default.card.header.class
      ),
      
      bslib::card_body(
        lapply(modified.positions, function(pos){
          shiny::p(pos)
        }) %>% shiny::tagList()
      )
      
    )
    
  })
  

  ## light/dark mode reactable theme switch =====================================

  observeEvent({
    input$theme.mode
  }, {

    reactable.reactive$theme <- input$theme.mode

  })


  ## tab change behavior ======================================================

  observeEvent({
    input$tabs
  }, {

    if(input$tabs %in% c("help")){
      bslib::toggle_sidebar("sidebar", open = FALSE)
    } else{
      bslib::toggle_sidebar("sidebar", open = TRUE)
    }

  })


  # reset button ===============================================================

  observeEvent({
    input$reset.button
  }, {

    shiny::updateQueryString("?")
    shinyjs::refresh()

  })


  # bookmarking ================================================================

  observeEvent(input$bookmark.button, {
    session$doBookmark()
  })

  onBookmarked(function(url) {
    shiny::updateQueryString(url)
    shiny::showBookmarkUrlModal(url)
  })

  onRestore(function(state) {

    print("main server onRestore() function:")
    for(element.name in names(state$input)){
      print(paste0(" ... ", element.name, " = ", state$input[[element.name]]))
    }

    # recover target.gene selection
    shinyjs::delay(ms = 4000, {
      reactable::updateReactable(outputId = "overview.table",
                                 selected = which(paper.data$gene == state$input$target.gene))
    })

  })


  # bookmark exclusions ========================================================
  # excluding all inputs that should not show up in the URL

  bookmarking.exclusions <- c(

    # buttons that don't need to be part of the URL
    "bookmark.button",
    "reset.button"

  )

  bookmarking.exclusion.rescues <- list(

    # to exclude inputs unless you are in the main tab
    "data.exploration.tab" = c(

      # keep these inputs when in main tab tab
      
    ),

    "help" = c(

      # exclude help accordion states unless you are in the help tab
      "help.main.accordion",
      "docs.accordion",
      "faq.accordion"
      
    )

  )

  # only include input variables in the URL that are not in the exclustion list,
  # or should be rescued for the current tab
  observe({

    current.tab <- input$tabs
    to.exclude <- bookmarking.exclusions

    # exclude all download related inputs
    to.exclude <- c(to.exclude, grep("download", names(input), value = TRUE))

    # exclude data.table related inputs (their id needs to be named like {x}.table)
    to.exclude <- c(to.exclude, grep("table_", names(input), value = TRUE))

    # exclude inputs related to plot.download module
    to.exclude <- c(to.exclude, grep("-file.name", names(input), value = TRUE))
    
    # exclude shinyjs-delay inputs
    to.exclude <- c(to.exclude, grep("shinyjs-delay", names(input), value = TRUE))
    
    # exclude __click and __brush events
    to.exclude <- c(to.exclude, grep("__click|__brush", names(input), value = TRUE))
    
    # exclude button clicks
    to.exclude <- c(to.exclude, grep("\\.btn$", names(input), value = TRUE))

    # exclude all inputs from the help page
    to.exclude <- c(to.exclude, grep("help|faq|documentation", names(input), value = TRUE))
    
    # exclude inputs from version notification check
    to.exclude <- c(to.exclude, c("lastSeenVersion", "showChangelog"))
    
    # exclude popovers
    to.exclude <- c(to.exclude, grep("popover", names(input), value = TRUE))

    # rescue certain specified inputs
    if(!is.null(current.tab)){
      to.exclude <- setdiff(to.exclude, bookmarking.exclusion.rescues[[current.tab]])
    }

    # exclude all other inputs, tables etc.
    setBookmarkExclude(to.exclude)
  })


}