

## description =================================================================
##
## masterfile.R contains all hard-coded parts of the shiny app #

current.app.version <- "1.0.0"

shiny.app.name <- "NEOsubstratesDB"



# defaults for the Shiny app ===================================================
#
# the following variables control the default parameters of the app #


paper.link <- 'https://www.biorxiv.org/content/10.64898/2026.03.08.710269v1'


## NEOsphere bslib theme =======================================================

PRIMARY   <- "#00a7e1"
SECONDARY <- "#8fafcb"
INFO      <- "#729dd3"
SUCCESS   <- "#73A839"
WARNING   <- "#f9b928"
DANGER    <- "#C71C22"

neo.theme <- bslib::bs_theme(
  
  version = 5,
  
  preset = "shiny", # optimized for dashboard style
  
  primary = PRIMARY,
  secondary = SECONDARY,
  info = INFO,
  success = SUCCESS,
  warning = WARNING,
  danger = DANGER
) |> bslib::bs_add_rules(".big-pop { max-width: none; }") |> 
  bslib::bs_add_rules(".sankey-link:hover { fill: #00a7e1 !important; fill-opacity: 0.9 !important; }")

default.card.class <- "card border-primary"
default.card.header.class <- "card-header text-white bg-primary d-flex justify-content-between align-items-center"

btn.class.fill <- "text-white btn-primary"
btn.class.outline <- "btn-outline-primary"
btn.class.navbar <- paste0(btn.class.outline, " m-2 btn-sm")


## global defaults for visualization / color assignment ========================

pcolor <- "grey40"
ppcolor <- "grey80"
# pwidth <- 640*0.875
# pheight <- 480*0.875
# grpwidth <- 1.618*pheight
pscale <- 2

font.size <- 12 # 9
label.size <- 3 # 2.5


## other global variables for the app ==========================================

evidence.layer.exp.names <- c(
  "hek.crbn.6h.screen", # original screen, hek.crbn.6h as well, but from original screening plates
  "hek.crbn.6h", "hek.crbn.6h.mln", # missing for gspt1 cmpds
  "hek.crbn.gspt1.6h", "hek.crbn.gspt1.6h.mln", # missing for non-gspt1 cmpds
  "ubiquitinomics", 
  "hek.crbn.24h", "hek.6h", "hek.24h", # missing for gspt1 cmpds
  "hek.crbn.ko.24h")

