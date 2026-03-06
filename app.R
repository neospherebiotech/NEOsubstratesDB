

## description ===================================================
##
## app.R creates the shiny app from ui.R and server.R (bschwalb) #


# create shiny app object ===================================================================================
#
# function arguments link to ui.R (containing the user interface) and server.R (containing the computation) #


shiny::shinyApp(ui = ui, server = server)

