

## description ===================================================
##
## app.R creates the shiny app from ui.R and server.R (bschwalb) #


# create shiny app object ===================================================================================
#
# function arguments link to ui.R (containing the user interface) and server.R (containing the computation) #

source("global.R")
source("ui-definition.R") # renamed from ui.R to satisfy shintest2
source("server-definition.R") # renamed from server.R to satisfy shintest2

shiny::shinyApp(ui = ui, server = server)

