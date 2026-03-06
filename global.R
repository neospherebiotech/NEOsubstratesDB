

## description =================================================================
##
## global.R contains all functionality NOT contained in ui.R and server.R (ischeller) #


# source the masterfile for the Shiny app ======================================
#
# this file contains all hard-coded variables of the app and enables to change defaults etc #


source(file.path("masterfile.R"))


# evaluate paths and folders for the Shiny app =================================
#
# the paths and folders are evaluated based on the environment running the app
# and sources specified utility functions #

# data.path <- "/mnt/qumulo-vol0001/data" # update to ./data later
data.path <- "data"


# load required libraries ======================================================

library(dplyr)
library(data.table)
data.table::setDTthreads(threads = 1)
library(shiny)
library(shinyBS)
library(shinyjs)
library(ggplot2)
library(ggnewscale)
library(ggrepel)
library(tidyr)
library(cowplot)
shiny::enableBookmarking("url")

library(thematic)
# In order for auto/custom fonts to work properly, you'll want
# either the ragg (or showtext) package installed
library(ragg)

# If you want `{ragg}` to handle the font rendering in a Shiny app
options(shiny.useragg = TRUE)

# needs to be set globally to not overwrite light/dark mode changes
ggplot2::theme_set(ggplot2::theme_bw())

# Call thematic_shiny() prior to launching the app, to change
# R plot theming defaults for all the plots generated in the app
thematic_shiny(font = "auto")
# thematic_shiny()

# source utility functions for the Shiny app ===================================
#
# this files contains all utility functions of the app #

source("functions.R")


# tab panels for the ui of the shiny app =======================================
#
# create tab panels for the ui of the app #

source(file.path("tabs.R"))



# load utility data for the Shiny app =========================================
#
# these objects contains all utility data of the app #

# load Table S4 from 'Shashikadze et al.'
paper.data <- read.excel.table(file = file.path("data/Table_S4.xlsx"))

paper.data <- paper.data %>% 
  dplyr::mutate(`Adjusted.p-value.-log10(Ubiqutinomics)` = pmin(-log10(`Adjusted.p-value.(Ubiqutinomics)`), 20),
                `Adjusted.p-value.-log10(Proteomics)` = pmin(-log10(`Adjusted.p-value.(Proteomics)`), 20),
                `G-loop.-.Petzold.et.al` = dplyr::case_when(is.na(`G-loop.-.Petzold.et.al`) ~ "",
                                                            .default = `G-loop.-.Petzold.et.al`),
                `Reference(s)` = dplyr::case_when(is.na(`Reference(s)`) ~ "",
                                                            .default = `Reference(s)`)) %>% 
  dplyr::rename(gene = Gene) %>% 
  dplyr::mutate(compounds = stringr::str_count(Compound.IDs, pattern = " & ")+1) %>% 
  dplyr::relocate(compounds, .after = gene)

screening.plates <- arrow::read_parquet("data/screening_plates.parquet")

screening.plate.ids <- screening.plates$OUTPUT

cmpds.data.screening <- arrow::read_parquet("data/cmpds_data_screening_plates.parquet")


# load plates meta data from Table SY
plates.meta.data <- read.excel.table(file = file.path("data/10022026_OverviewExperiments_subset.xlsx"))

plates.meta.data <- plates.meta.data %>% 
  dplyr::rename(
    condition = ID,
    plate.id.screening = Screening.Plate.Id,
    plate.id.HEK.CRBN.GSPT1.6h = `HEK_CRBN_GSPT1-6h`,
    plate.id.HEK.CRBN.GSPT1.6h.MLN = `HEK_CRBN_GSPT1-6h_MLN`,
    plate.id.HEK.CRBN.KO.24h = `HEK_CRBN_KO-24h`, 
    plate.id.HEK.6h = `HEK-6h`,
    plate.id.HEK.24h = `HEK-24h`, 
    plate.id.HEK.CRBN.24h = `HEK_CRBN-24h`, 
    plate.id.HEK.CRBN.6h = `HEK_CRBN-6h`, 
    plate.id.HEK.CRBN.6h.MLN = `HEK_CRBN-6h_MLN`
  ) %>% 
  dplyr::filter(!grepl("excl", Comment_targetSelection)) %>% 
  dplyr::mutate(condition = apply.cmpd.name.strip(condition))

names(plates.meta.data) <- tolower(names(plates.meta.data))

# todo check: plate.short.names still required in the end?
plate.short.names <- data.frame(original.id = sort(screening.plate.ids)) %>% 
  dplyr::mutate(short.id = paste0("Plate - ", seq(nrow(.)))) %>% 
  dplyr::mutate(short.id.numeric = as.numeric(gsub("Plate - ", "", short.id)))

cmpds.data.screening <- cmpds.data.screening %>% 
  dplyr::left_join(plate.short.names, by = c("OUTPUT" = "original.id")) %>% 
  dplyr::arrange(-dplyr::desc(short.id.numeric))

cmpds.data.screening$short.id <- factor(cmpds.data.screening$short.id, levels = unique(cmpds.data.screening$short.id))


# HEK_CRBN_GSPT1-6h ============================================================

hek.crbn.gspt1.6h <- plates.meta.data %>% 
  dplyr::select(condition, plate.id.screening, plate.id.hek.crbn.gspt1.6h) %>% 
  dplyr::filter(plate.id.hek.crbn.gspt1.6h != "na")

# HEK_CRBN_GSPT1-6h_MLN ========================================================

hek.crbn.gspt1.6h.mln <- plates.meta.data %>% 
  dplyr::select(condition, plate.id.screening, plate.id.hek.crbn.gspt1.6h.mln) %>% 
  dplyr::filter(plate.id.hek.crbn.gspt1.6h.mln != "na")

# HEK_CRBN_KO-24h ==============================================================

hek.crbn.ko.24h <- plates.meta.data %>% 
  dplyr::select(condition, plate.id.screening, plate.id.hek.crbn.ko.24h) %>% 
  dplyr::filter(plate.id.hek.crbn.ko.24h != "na")


# HEK_CRBN-6h ==================================================================

hek.crbn.6h <- plates.meta.data %>% 
  dplyr::select(condition, plate.id.screening, plate.id.hek.crbn.6h) %>% 
  dplyr::filter(plate.id.hek.crbn.6h != "na")

# HEK_CRBN-6h_MLN ==============================================================

hek.crbn.6h.mln <- plates.meta.data %>% 
  dplyr::select(condition, plate.id.screening, plate.id.hek.crbn.6h.mln) %>% 
  dplyr::filter(plate.id.hek.crbn.6h.mln != "na")


# HEK_CRBN-24h =================================================================

hek.crbn.24h <- plates.meta.data %>% 
  dplyr::select(condition, plate.id.screening, plate.id.hek.crbn.24h) %>% 
  dplyr::filter(plate.id.hek.crbn.24h != "na")

# HEK-6h =======================================================================

hek.6h <- plates.meta.data %>% 
  dplyr::select(condition, plate.id.screening, plate.id.hek.6h) %>% 
  dplyr::filter(plate.id.hek.6h != "na")

# HEK-24h ======================================================================

hek.24h <- plates.meta.data %>% 
  dplyr::select(condition, plate.id.screening, plate.id.hek.24h) %>% 
  dplyr::filter(plate.id.hek.24h != "na")

# ubiquitinomics ===============================================================

ubiquitinomics <- plates.meta.data %>% 
  dplyr::select(condition, plate.id.screening, ubiquitinomics) %>% 
  dplyr::filter(!ubiquitinomics %in% c("na", "tbd") & !is.na(ubiquitinomics))

