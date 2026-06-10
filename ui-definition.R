

## description ============================================
##
## ui.R contains the user interface of the app (ischeller) #


# create the ui of the Shiny app ===========
#
# ui is used for creating the app in app.R #

# ui needs to be a function for bookmarking to work ============================
ui <- function(request){
  
  htmltools::tagQuery(
    
    bslib::page_navbar(
      
      theme = neo.theme,
      
      id = "tabs",
      
      navbar_options = bslib::navbar_options(collapsible = TRUE),
      
      fillable = FALSE, # to ensure all volcano plot cards get the space they need
      fillable_mobile = FALSE,
      
      selected = NULL,
      
      lang = "en",
      
      # Set up shinyjs
      shinyjs::useShinyjs(),
      
      # to display changelog once after version change
      tags$head(
        tags$script(shiny::HTML(paste0("
          Shiny.addCustomMessageHandler('checkVersion', function(currentVersion) {
            var seenVersion = localStorage.getItem('", shiny.app.name, "_appVersionSeen');
            Shiny.setInputValue('lastSeenVersion', seenVersion, {priority: 'event'});
            if (seenVersion !== currentVersion) {
              Shiny.setInputValue('showChangelog', true, {priority: 'event'});
            }
          });
          
          Shiny.addCustomMessageHandler('markVersionSeen', function(version) {
            localStorage.setItem('", shiny.app.name, "_appVersionSeen', version);
          });
        ")))
      ),
               
      title = tags$span(
        tags$img(
          src = "favicon.ico",
          width = "24px",
          height = "auto",
          class = "me-3",
          alt = "NEOsphere logo"
        ),
        shiny.app.name
      ),
      
      # to display NEOsphere logo in the browser tab
      tags$head(
        tags$link(
          rel="shortcut icon",
          href="favicon.ico")
      ),
  
      # sidebar ====
      
      sidebar = bslib::sidebar(
        id = "sidebar",
        
        width = 375,
        
        class = "",
        
        open = TRUE,
        
        ### sidebar content ====
        
        # enable spinners for all outputs (include anywhere in the UI)
        shiny::busyIndicatorOptions(spinner_type = "bars", spinner_selector = "html"),
        shiny::useBusyIndicators(spinners = TRUE, pulse = TRUE),
        
        bslib::card(
          
          full_screen = FALSE,
          
          class = "border-0 shadow-none", # make card blend into background completely
          
          bslib::card_body(
            
            bslib.tooltip(
              trigger = shiny::selectizeInput(
                inputId = "target.gene",
                label = "Target Gene",
                multiple = TRUE,
                options = list(
                  maxItems = 1,
                  plugins = "clear_button",
                  placeholder = "select a gene"
                ),
                choices = sort(unique(paper.data$gene)),
                selected = NULL
              ),
              "Select a target gene to view all available layers of evidence for it.",
              placement = "right"
            ),
            
            shiny::uiOutput(outputId = "protein.sequence.positions")
            
          )
        
        ),
        
        bslib::card(
          class = "border-0 shadow-none", # make card blend into background completely

          full_screen = FALSE,
          
          # empty fillable card_body that takes up the space between the sidebar and the logo
          bslib::card_body(),
          
          #### NEOsphere logo at bottom underneath sidebar (non-fill card_body) ====
            bslib::card_image(
              fill = FALSE,
              src = "logo.png",
              alt = "NEOsphere logo"
            )
          
        )
        
      ),
      
      # tab panels =============================================================
      main.tab(),
      
      help.tab(),
      
      bslib::nav_spacer(),
      
      # bookmarking and other buttons ==========================================
      bslib::nav_item(
        
        tags$li(
          
          ## bookmarking button to save current state of app in URL ====
          shiny::bookmarkButton(label="Share URL",
                                id = "bookmark.button",
                                icon = icon("share", class = NULL, lib = "font-awesome"),
                                class = btn.class.navbar
          ),
          
          ## reset button to reset state of app back to default ====
          shiny::actionButton(label="Reset App",
                              inputId = "reset.button",
                              class = btn.class.navbar
          ),
          
          ## dark mode toggle ====
          bslib::input_dark_mode(id = "theme.mode", mode = "light",
                                 style = bslib::css("--text-1" = "var(--bs-primary)"),
                                 class = "btn btn-sm")

        )
      )
               
    )
    
  # to make sidebar fillable to place logo always at the bottom ================
  # 
  # see: https://stackoverflow.com/questions/78896238/is-there-a-way-to-use-fill-items-in-a-bslib-sidebar
  # might be able to replace this by using 'bslib::as_fillable_container' and related functions,
  # but did not get it work with them yet
  )$
    find("aside")$
    addClass("html-fill-container")$
    find(".sidebar-content")$
    addClass("html-fill-container html-fill-item")$
    allTags()

}
