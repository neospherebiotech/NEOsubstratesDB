
# source utility functions for the Shiny app ===========
#
# this files contains all utility functions of the app #



#' load.proteomics.data
#'
#' @param cmpds 
#' @param analysis.path 
#' @param complete.path 
#' @param add.n.changes 
#'
#' @return
#' @export
#'
#' @examples
load.proteomics.data <- function(cmpds = NULL, analysis.path, complete.path = TRUE, add.n.changes = FALSE) {
  
  all.path <- file.path(data.path, c("proteomics_screening_testing.parquet",
                                     "proteomics_followup_validation_testing_part001.parquet",
                                     "proteomics_followup_validation_testing_part002.parquet",
                                     "proteomics_followup_validation_testing_part003.parquet"))
  
  existing.path <- all.path[file.exists(all.path)]
  
  non.existing.path <- all.path[!file.exists(all.path)]
  
  if (length(non.existing.path) > 0) {
    print(paste0("Following path did not exist: ",  non.existing.path))
  }
  
  data <- arrow::open_dataset(existing.path) 
  
  data <- data %>% 
    dplyr::filter(analysis %in% analysis.path) %>% 
    dplyr::mutate(protein.sequence.position = NA) %>% dplyr::collect()
  
  if (!is.null(cmpds)) {
    data <- data %>% dplyr::filter(grepl(paste0(cmpds, collapse = "|"), condition))
  }
  
  data <- data %>% dplyr::left_join(plate.short.names, by = c("analysis" = "original.id"))
  
  if (add.n.changes) {
    data <- data %>% 
      dplyr::group_by(condition) %>% 
      dplyr::mutate(down = sum(significant == "DOWN"), 
                    up = sum(significant == "UP")) %>% 
      dplyr::ungroup()
  }
  
  testthat::expect_true(all(unique(data$significant) %in% c("DOWN", "UP", "no")))
  
  return(data)
}


#' load.ubiquitinomics.data
#'
#' @param analysis.path 
#' @param cmpds 
#' @param complete.path 
#' @param intensity.report 
#'
#' @return
#' @export
#'
#' @examples
load.ubiquitinomics.data <- function(analysis.path, cmpds = NULL, complete.path = TRUE, intensity.report = FALSE) {
  
  all.path <- file.path(data.path, c("ubiquitinomics_testing_part001.parquet",
                                     "ubiquitinomics_testing_part002.parquet"))
  
  existing.path <- all.path[file.exists(all.path)]
  
  non.existing.path <- all.path[!file.exists(all.path)]
  
  if (length(non.existing.path) > 0) {
    print(paste0("Following path did not exist: ",  non.existing.path))
  }
  
  
  data <- arrow::open_dataset(existing.path) 
  
  data <- data %>% 
    dplyr::filter(analysis %in% analysis.path) %>% 
    dplyr::collect() 
  
  data <- data %>% 
    dplyr::mutate(
      significant = dplyr::case_when(adj.p.value < 0.05 & log2.fc > 0.3219 ~ "UP",
                                     adj.p.value < 0.05 & log2.fc < -0.3219 ~ "DOWN", 
                                     TRUE ~ "no")
    )
  
  if (!is.null(cmpds)) {
    data <- data %>% dplyr::filter(grepl(paste0(cmpds, collapse = "|"), condition))
  }
  
  if (intensity.report) {
    return(data)
  }
  
  data <- data %>% dplyr::left_join(plate.short.names, by = c("analysis" = "original.id"))
  
  testthat::expect_true(all(unique(data$significant) %in% c("DOWN", "UP", "no")))
  
  volcano.data <- data %>% 
    tidyr::separate_longer_delim(gene, delim = ";")
  
  ubi.summerised <- volcano.data
  
  ubi.summerised$protein.sequence.position.pos  <- sapply(strsplit(ubi.summerised$protein.sequence.position, split = "-"), '[', 2)
  
  ubi.summerised <- ubi.summerised %>% 
    dplyr::mutate(protein.sequence.position = paste0(gene, "-", protein.sequence.position.pos)) %>% 
    dplyr::select(-protein.sequence.position.pos)
  
  significant.genes <- unique(ubi.summerised[ubi.summerised$significant != "no", ]$gene)
  
  ubi.summerised$mark <- "no"
  
  ubi.summerised[ubi.summerised$gene %in% significant.genes & ubi.summerised$significant == "no", ]$mark <- "yes"
  
  ubi.summerised <- ubi.summerised %>% 
    dplyr::filter(mark == "no") %>% 
    dplyr::group_by(gene, condition, significant) %>% 
    dplyr::summarise(t.stat = mean(t.stat, na.rm = TRUE)) %>% 
    dplyr::ungroup()
  
  ubi.summerised$output    <- data$analysis[match(ubi.summerised$condition, data$condition)]
  
  return(list(volcano.data, ubi.summerised))
}


#' plot.volcano
#'
#' @param data 
#' @param data.for.labels 
#' @param max.overlaps 
#' @param plot.colors 
#'
#' @return
#' @export
#'
#' @examples
plot.volcano <- function(data, data.for.labels, max.overlaps = Inf, plot.colors) {
  
  data[data$significant == "no", ]$significant <- "n.s."
  
  data <- data[order(factor(data$significant, levels = c("n.s.", "DOWN", "UP"))), ]
  
  p <- ggplot(data, mapping = aes(x = log2.fc, y = std.err, label = gene)) +
    scale_y_log10() +
    geom_point(shape = 20, stroke = 0.25, size = 2.5, aes(color = significant, alpha = significant)) +
    guides(alpha = "none")+
    scale_color_manual(values = plot.colors) + 
    scale_alpha_manual(values = c("n.s." = 0.5, "DOWN" = 0.7, "UP" = 0.7)) +
    new_scale_color() +
    geom_label_repel(
      data = data.for.labels,
      aes(label = gene, color = significant),
      size = label.size,
      min.segment.length = 0.3,
      seed = 1234,
      box.padding = 0.5,
      max.overlaps = max.overlaps,
      alpha = 1,
      show.legend = FALSE,
    ) +
    scale_color_manual(values = plot.colors) +  
    xlab("log2 fold change") +
    ylab("Standard error (log10 scale)") +
    theme(
      plot.title = element_text(size = font.size, hjust = 0.5), 
      axis.text.x = element_text(size = font.size, vjust = -0.1),
      axis.text.y = element_text(size = font.size), 
      strip.background = element_blank(),
      legend.title = element_blank(),
      legend.position = c("bottom"),
      legend.box.spacing = unit(0.5, 'mm'),
      legend.text = element_text(size = 8),
      legend.spacing.y  = unit(0.01, 'mm'),
      legend.spacing.x  = unit(0.01, 'mm'),
      legend.margin=margin(0,0,0,0),
      legend.box.margin=margin(-1.5,0,0,0),
      axis.title = element_text(size = 9), 
      plot.margin = margin(1, 1, 1, 1)
    ) +
    guides(color = guide_legend(nrow = 1, byrow = TRUE, keyheight = 0.05, keywidth = 0.01, override.aes = list(size = 3)))
  
  return(p)
}


#' combined.significance.for.scatter
#'
#' @param x 
#' @param y 
#' @param name.x 
#' @param name.y 
#'
#' @return
#' @export
#'
#' @examples
combined.significance.for.scatter <- function(x,y, name.x, name.y) {
  if (x != "no" & y != "no") {
    z <- "Both"
  } else if (x != "no" & y == "no") {
    z <- name.x
  } else if (x == "no" & y != "no") {
    z <- name.y
  } else z <- "n.s."
  return(z)
}


#' combine.proteomics.ubiquitinomics.data
#'
#' @param data.proteome 
#' @param data.ubiquitinome 
#'
#' @return
#' @export
#'
#' @examples
combine.proteomics.ubiquitinomics.data <- function(data.proteome, data.ubiquitinome) {
  data.ubiquitinome <- data.ubiquitinome %>% 
    dplyr::select(-output)
  data.combined <- data.ubiquitinome %>%
    dplyr::mutate(Condition_plot = "Ubiquitinomics") %>%
    dplyr::distinct(gene, condition, .keep_all = TRUE) %>% 
    dplyr::bind_rows(data.proteome %>%
                       dplyr::select(dplyr::all_of(colnames(data.ubiquitinome))) %>%
                       dplyr::mutate(Condition_plot = "Proteomics")) %>%
    tidyr::pivot_wider(names_from = Condition_plot, values_from = c(t.stat, significant), id_cols = dplyr::everything()) %>%
    dplyr::filter(!is.na(significant_Ubiquitinomics) & !is.na(significant_Proteomics)) %>%
    dplyr::mutate(significant_combined = purrr::map2_chr(
      significant_Ubiquitinomics,
      significant_Proteomics,
      ~ combined.significance.for.scatter(.x, .y, name.x = "Ubiquitinome", name.y = "Proteome")
    ))
  return(data.combined)
}


#' plot.proteomics.ubiquitinomics.scatter
#'
#' @param data 
#' @param data.for.labels 
#' @param plot.colors 
#'
#' @return
#' @export
#'
#' @examples
plot.proteomics.ubiquitinomics.scatter <- function(data, data.for.labels, plot.colors) {
  p <- ggplot(data, aes(x = t.stat_Proteomics, y = t.stat_Ubiquitinomics, color = significant_combined)) +
    geom_point(aes(alpha = significant_combined), size = 1)+
    geom_label_repel(data = data.for.labels, aes(label = gene), size = label.size, show.legend = FALSE)+
    scale_color_manual(values = plot.colors)+
    scale_alpha_manual(values = c(
      "Both"      = 0.9,
      "Proteome"  = 0.7,
      "Ubiquitinome" = 0.7,
      "n.s."         = 0.5))+
    theme(legend.position = "bottom", legend.title = element_blank())+
    xlab(label = "t-statistics (proteomics)")+
    ylab(label = "t-statistics (ubiquitinomics)")+
    geom_vline(xintercept = 0, linetype = "dashed")+
    geom_hline(yintercept = 0, linetype = "dashed")+
    theme(legend.position="bottom", 
          plot.margin = margin(1, 1, 1, 1),
          axis.text = element_text(size = font.size),
          axis.title = element_text(size = font.size),
          legend.box.spacing = unit(0.5, 'mm'), 
          legend.title = element_blank(), 
          legend.text = element_text(size = 8),
          legend.spacing.y  = unit(0.01, 'mm'),
          legend.spacing.x  = unit(0.01, 'mm'),
          legend.margin=margin(0,0,0,0),
          legend.box.margin=margin(-1.5,0,0,0))+
    guides(color = guide_legend(nrow = 2, byrow = TRUE, keyheight = 0.02, keywidth = 0.01, override.aes = list(size = 2)))
  return(p)
}


#' apply.cmpd.name.strip
#'
#' @param x 
#'
#' @return
#' @export
#'
#' @examples
apply.cmpd.name.strip <- function(x) {
  y1 <- gsub("C_NE_", "", x)
  y2 <- as.numeric(y1)
  y3 <- paste0("NE", y2)
  return(y3)
}


#' create.comparison.scatterplot
#'
#' @param target.gene 
#' @param which.condition 
#' @param which.proteomics.analysis 
#' @param which.ubiquitinomics.analysis 
#' @param additional.labels 
#' @param scatterplot.data.reactive.vals 
#' @param plot.id 
#' @param comparison.plot.colors 
#'
#' @return
#' @export
#'
#' @examples
create.comparison.scatterplot <- function(target.gene, which.condition, which.proteomics.analysis, which.ubiquitinomics.analysis,
                                          additional.labels, scatterplot.data.reactive.vals, plot.id,
                                          comparison.plot.colors){
  
  data.proteomics     <- load.proteomics.data(cmpds = which.condition, analysis.path = which.proteomics.analysis)
  
  data.ubiquitinomics <- data.ubiquitinomics <- load.ubiquitinomics.data(cmpds = which.condition, analysis.path = which.ubiquitinomics.analysis)
  
  data.combined <- combine.proteomics.ubiquitinomics.data(data.proteome = data.proteomics, data.ubiquitinome = data.ubiquitinomics[[2]])
  
  scatterplot.data.reactive.vals[[plot.id]] <- data.combined
  
  labels.df <- data.combined %>% dplyr::filter(gene == target.gene) #,significant_combined == "Both"
  
  if(!is.null(additional.labels) && nrow(additional.labels) > 0){
    labels.df <- rbind(labels.df, additional.labels)
  }
  labels.df <- labels.df %>% dplyr::distinct(condition, gene, .keep_all = TRUE)
  
  plot.proteomics.ubiquitinomics.scatter(data = data.combined, 
                                         data.for.labels = labels.df,
                                         plot.colors = comparison.plot.colors)
  
}



#' create.volcano.plot
#'
#' @param target.gene 
#' @param which.condition 
#' @param which.experiment.type 
#' @param which.analysis 
#' @param additional.labels 
#' @param volcano.data.reactive.vals 
#' @param plot.id 
#' @param volcano.plot.colors 
#'
#' @return
#' @export
#'
#' @examples
create.volcano.plot <- function(target.gene, which.condition, which.experiment.type, which.analysis, 
                                additional.labels, volcano.data.reactive.vals, plot.id,
                                volcano.plot.colors){
  
  if(length(which.analysis) > 0){
    
    if(which.experiment.type == "proteomics"){
      
      data <- load.proteomics.data(analysis.path = which.analysis,
                                   cmpds = which.condition)
      volcano.data.reactive.vals[[plot.id]] <- data
      
      labels.df <- data %>% dplyr::filter(gene == target.gene)
      
      if(!is.null(additional.labels) && nrow(additional.labels) > 0){
        labels.df <- rbind(labels.df, additional.labels)
      }
      labels.df <- labels.df %>% dplyr::distinct(condition, gene, .keep_all = TRUE)
      
      plot.volcano(data = data, 
                   data.for.labels = labels.df,
                   plot.colors = volcano.plot.colors)
      
    } else if(which.experiment.type == "ubiquitinomics"){
      
      data <- load.ubiquitinomics.data(analysis.path = which.analysis,
                                       cmpds = which.condition)
      volcano.data.reactive.vals[[plot.id]] <- data[[1]]
      
      labels.df <- data[[1]] %>% 
        dplyr::filter(gene == target.gene) #significant == "UP"
      
      if(!is.null(additional.labels) && nrow(additional.labels) > 0){
        labels.df <- rbind(labels.df, additional.labels)
      }
      
      labels.df <- labels.df %>% 
        dplyr::distinct(condition, protein.sequence.position, .keep_all = TRUE) %>%
        dplyr::mutate(gene = protein.sequence.position)
      
      plot.volcano(data = data[[1]],
                   data.for.labels = labels.df,
                   plot.colors = volcano.plot.colors)
    }
    
  }
  
  
}


#' card.title
#'
#' @param exp.name 
#'
#' @return
#' @export
#'
#' @examples
card.title <- function(exp.name){
  
  if(exp.name == "ubiquitinomics"){
    title.prefix <- "Ubiquitinomics:"
  } else{
    title.prefix <- "Proteomics:"
  }
  
  title <- switch(exp.name, 
                  "hek.crbn.6h.screen" = "HEK293-CRBNoe 6h (Screen)",
                  "hek.crbn.6h" = "HEK293-CRBNoe 6h (Follow-up Hit Verification)",
                  "hek.crbn.6h.mln" = "HEK293-CRBNoe MLN4924 (Validation)",
                  "hek.crbn.24h" = "HEK293-CRBNoe 24h (Validation)",
                  "hek.crbn.ko.24h" = "HEK293-CRBN-KO 24h (Validation)",
                  "hek.6h" = "HEK293 6h (Validation)",
                  "hek.24h" = "HEK293 24h (Validation)",
                  "ubiquitinomics" = "HEK293-CRBNoe 30min (Validation)",
                  "hek.crbn.gspt1.6h" = "HEK293-CRBN-GSPT1-G575N-6h",
                  "hek.crbn.gspt1.6h.mln" = "HEK293-CRBN-GSPT1-G575N-6h-MLN4924",
                  exp.name)
  
  return(paste(title.prefix, title))
}


#' show.scatterplot.modal
#'
#' @param exp.name 
#' @param condition 
#' @param plot.id 
#'
#' @return
#' @export
#'
#' @examples
show.scatterplot.modal <- function(exp.name, condition, plot.id){
  shiny::showModal(
    ui = shiny::modalDialog(
      title = shiny::HTML(paste0(card.title(exp.name), "<br/>vs.<br/>", card.title("ubiquitinomics"))),
      size = "l",
      
      bslib::card(
        full_screen = TRUE,
        min_height = "600px",
        class = gsub("primary", "secondary", default.card.class),
        
        bslib::card_header(
          "Proteomics vs. Ubiquitinomics",
          plot.download.ui(plot.id),
          class = gsub("primary", "secondary", default.card.header.class)
        ),
        
        bslib::card_body(
          shiny::plotOutput(plot.id,
                            click = paste0(plot.id, "__click"), 
                            brush = paste0(plot.id, "__brush"))
        )
      )
    )
  )
}


#' plot.download.ui
#'
#' @param id 
#' @param file.types 
#' @param default.file.type 
#' @param icon.size 
#' @param icon.class 
#' @param within.modal 
#'
#' @return
#' @export
#'
#' @examples
plot.download.ui <- function(id, file.types = c('png', 'jpeg', 'svg'),
                             default.file.type = "png",
                             icon.size = "1.5em", icon.class = NULL,
                             within.modal = FALSE){
  
  file.types <- match.arg(file.types, 
                          choices = c('png', 'jpeg', 'svg', 'pdf'),
                          several.ok = TRUE)
  
  bslib::popover(
    
    trigger = bsicons::bs_icon("download", #card-image
                       title = "Download Plot",
                       size = icon.size,
                       class = icon.class), 
    
    title = "Plot Download Options",
    
    id = shiny::NS(id, "download.popover"),
    
    options = if(within.modal == TRUE) list(container = ".modal-body") else list(),
    
    #### popover UI content ====
    
    shiny::numericInput(
      inputId = shiny::NS(id, "download.width"), 
      label = "Width (inches)",
      value = 7, min = 1, max = NA, step = 0.1
    ),
    
    shiny::numericInput(
      inputId = shiny::NS(id, "download.height"), 
      label = "Height (inches)",
      value = 7, min = 1, max = NA, step = 0.1
    ),
    
    shiny::textInput(
      inputId = shiny::NS(id, "file.name"), 
      placeholder = "File Name", 
      label = "File Name"
    ),
    
    shiny::radioButtons(
      inputId = shiny::NS(id, "download.file.type"), 
      label = "File Type", 
      choices = file.types,
      selected = default.file.type,
      inline = TRUE
    ), 
    
    shiny::downloadButton(outputId = shiny::NS(id, "download.btn"),
                          style = htmltools::css(width = "100%"))
  )
  
}


#' plot.download.module.server
#'
#' @param id 
#' @param reactive.vals 
#' @param ... 
#'
#' @return
#' @export
#'
#' @examples
plot.download.module.server <- function(id, reactive.vals, ...){ 
  
  shiny::moduleServer(id, function(input, output, session) {
    
    inputs.initialized <- shiny::reactiveVal(FALSE)

    # observeEvent needed to ensure that the updateTextInput of download
    # file name only runs after inputs are finished initializing
    shiny::observe({

      shiny::req(input$download.file.type)
      shiny::req(!inputs.initialized())

      # print(paste0(id, ".module: setting inputs.initialized = TRUE ..."))

      inputs.initialized(TRUE)

    }) %>% shiny::bindEvent({
      input$download.file.type
    }, once = TRUE)

        
    shiny::observe({
      shiny::req(reactive.vals$download.filename)
      
      shiny::updateTextInput(session = session, inputId = "file.name", value = reactive.vals$download.filename)
      
    }) %>% shiny::bindEvent({ 
      reactive.vals$download.filename
      inputs.initialized() # needed to ensure observeEvent runs after initialization is done
      reactive.vals$modal.trigger # to ensure this runs every time ui is reinserted into a modal
    }, ignoreNULL = FALSE, ignoreInit = TRUE)
    
    
    output$download.btn <- shiny::downloadHandler(
      filename = function() {
        paste0(input$file.name, ".", input$download.file.type)
      },
      content = function(file) {
        
        shiny::req(input$download.file.type)
        shiny::req(input$download.width)
        shiny::req(input$download.height)
        shiny::req(reactive.vals$download.filename)
        
        gg <- reactive.vals$ggplot.obj
        
        device <- switch(input$download.file.type,
                         "png"  = ragg::agg_png,
                         "jpeg" = ragg::agg_jpeg,
                         "svg"  = svglite::svglite,  # ragg doesn't do SVG
                         NULL   # fallback: let ggsave infer (e.g. pdf)
        )
        
        ggplot2::ggsave(
          plot     = gg,
          filename = file,
          width    = input$download.width,
          height   = input$download.height,
          units    = "in",
          device   = device,
          ...
        )
          
      }
    )
    
    outputOptions(output, "download.btn", suspendWhenHidden = FALSE)
    
  })
  
}


#' bslib.tooltip
#' 
#' wrapper of bslib::tooltip. Behaves exactly as bslib::tooltip
#'
#' @param trigger 
#' @param tooltip.text 
#' @param tooltip.options 
#'
#' @return
#' @export
#'
#' @examples
bslib.tooltip <- function(trigger, 
                          ...,
                          tooltip.options = list("delay" = list("show" = 1500, "hide" = 100)), 
                          placement = "right") {
  
  bslib::tooltip(
    trigger = trigger, 
    ...,
    placement = placement,
    options = tooltip.options
  )
  
}


#' @export
#' @name read.excel.table
#' @title Read excel table
#' @description Read excel table sheet (return as data.frame).
#' @param file path to the excel file.
#' @param sheet number of sheet in the excel table to be read.
#' @author Bjoern Schwalb
#' @examples ...
#' @keywords excel
read.excel.table <- function(
    file,
    sheet = 1,
    detectDates = FALSE
)
{
  df <- openxlsx::read.xlsx(
    xlsxFile = file,
    sheet = sheet,
    na.strings = c("NA","NaN"," "),
    detectDates = detectDates
  )
  
  return(df)
}

#' reactable.theme.selector
#' 
#' Themes for different tables from an identifier string
#'
#' @param theme 
#'
#' @return
#' @export
#'
#' @examples
reactable.theme.selector <- function(theme) {
  
  # Dark theme from https://github.com/kcuilla/reactablefmtr/blob/main/R/themes.R
  font_size = 15
  font_color = "#FFFFFF"
  header_font_size = 16
  header_font_color = "#FFFFFF"
  background_color = "#252525"
  cell_padding = 6
  centered = FALSE
  
  if (!is.logical(centered)) {
    
    stop("`centered` must be TRUE or FALSE")
  }
  
  if (centered == TRUE) {
    
    centered_content <- list(display = "flex", flexDirection = "column", justifyContent = "center")
    
  } else {
    
    centered_content <- list(display = "flex")
  }
  
  dark.theme <- reactable::reactableTheme(
    color = font_color,
    backgroundColor = background_color,
    borderWidth = "1px",
    borderColor = "#434343",
    stripedColor = "#303030",
    highlightColor = "#434343", #303030",
    cellPadding = cell_padding,
    style = list(backgroundColor = "#252525"),
    tableStyle = list(fontSize = font_size),
    cellStyle = centered_content,
    headerStyle = list(
      borderWidth = "2px",
      backgroundColor = "#252525",
      color = header_font_color,
      borderColor = "#ececec",
      fontSize = header_font_size
    ),
    groupHeaderStyle = list(
      backgroundColor = "#252525",
      fontSize = header_font_size,
      color = font_color
    ),
    searchInputStyle = list(
      backgroundColor = "#ffffff",
      color = "#252525"
    ),
    inputStyle = list(backgroundColor = "#ffffff", color = "#252525"),
    # rowSelectedStyle = list(backgroundImage = "linear-gradient(#191919, #252525)"),
    selectStyle = list(
      backgroundImage = "linear-gradient(#191919, #252525)",
      backgroundColor = "#999999",
      borderColor = "#ffffff",
      outlineColor = "#ffffff"
    ),
    pageButtonStyle = list(
      backgroundImage = "linear-gradient(#191919, #252525)"
    ),
    pageButtonHoverStyle = list(color = "#ffffff"),
    pageButtonActiveStyle = list(color = "#ffffff"),
    pageButtonCurrentStyle = list(color = "#ffffff"),
    paginationStyle = list(backgroundImage = "linear-gradient(#191919, #252525)")
  )
  switch(
    theme, 
    "light" = reactable::reactableTheme(
      borderColor = "#dfe2e5",
      borderWidth = "1px",
      stripedColor = "#f6f8fa",
      highlightColor = "#e8f5ff", #f0f5f9",
      cellPadding = cell_padding,
      tableStyle = list(fontSize = font_size),
      cellStyle = centered_content,
      style = list(
        fontFamily = "-apple-system, BlinkMacSystemFont, Segoe UI, Helvetica, Arial, sans-serif"
      )
    ),
    "dark" = dark.theme,
    "standard" = getOption("reactable.theme"),
    theme  # return input theme for no match
  )
}


# round numeric values to 3 significant digits for display
numeric.js.precision.func <- htmlwidgets::JS("
      function(cellInfo) {
        // Format the number with 3 significant figures
        if (cellInfo.value == null || isNaN(cellInfo.value)) {
          return '';
        }
        return Number(cellInfo.value).toPrecision(3);
      }
    ")


#' filter.dropdown
#' 
#' filterMethod (to be passed to reactable::colDef(filterMethod = ...) ) to ensure only exact matches are returned
#'
#' @param table.id 
#'
#' @return
#' @export
#'
#' @examples
filter.dropdown <- function(table.id) {
  onchange = glue::glue(
    "Reactable.setFilter('{table.id}', '%s', event.target.value || undefined)"
  )
  function(values, name) {
    unique_vals <- unique(values)
    options <- purrr::map(unique_vals, function(v) {
      if (is.na(v)) {
        htmltools::tags$option(value = "NA", "NA")
      } else if (v == "") {
        htmltools::tags$option(value = "EMPTY_STRING", " ")
      } else {
        htmltools::tags$option(value = as.character(v), as.character(v))
      }
    })
    htmltools::tags$select(
      htmltools::tags$option(value = "", "All"),
      options,
      onchange = sprintf(onchange, name),
      style = "width: 100%; height: 28px;"
    )
  }
}


# filterMethod for categorical columns of reactable
categorical.exact.match.filter.column <- htmlwidgets::JS(
  "function(rows, columnId, filterValue) {
      if (!filterValue) return rows;
      var isNAFilter = filterValue === 'NA';
      var isEmptyFilter = filterValue === 'EMPTY_STRING';
      return rows.filter(function(row) {
        var cellValue = row.values[columnId];
        if (isNAFilter) {
          return cellValue === null || cellValue === undefined || cellValue === 'NA';
        }
        if (isEmptyFilter) {
          return cellValue === '';
        }
        return cellValue === filterValue;
      });
  }"
)
