# NEOsubstratesDB Unit Tests ===================================================
#
# Covers:
#   1. Data loading & transformation (global.R / functions.R)
#   2. Overview table rendering
#   3. Evidence-layer UI (volcano plots) on gene selection
#   4. Additional labels on volcano plot click / brush
#   5. Comparison scatterplot modal on "Compare to Ubiquitinomics"
#
# Run with: shinytest2::test_app()
#       or: testthat::test_dir("tests/testthat/")
#
# Note: setup-shinytest2.R calls shinytest2::load_app_env(), which sources
# global.R (and masterfile.R, functions.R, tabs.R) into the test environment,
# making all app objects directly available without source.app.globals().


# Setup =======================================================================

# Locate repo root by the presence of server-definition.R
app.root <- rprojroot::find_root(rprojroot::has_file("server-definition.R"))

# app.dir == app.root since app.R is now the sole entry point
app.dir <- app.root

#' Dismiss the changelog modal that appears on first app load.
#' Silently ignored if the modal is not present.
dismiss.changelog.modal <- function(app) {
  tryCatch({
    app$wait_for_js(
      "(function() { return document.getElementById('dismissChangelog') !== null; })()",
      timeout = 5000
    )
    app$run_js("document.getElementById('dismissChangelog').click();")
    app$wait_for_idle(timeout = 5000)
  }, error = function(e) invisible(NULL))
}

#' Wait until the reactable table has rendered data rows.
wait.for.table <- function(app) {
  app$wait_for_js("
    (function() {
      var tbl = document.getElementById('overview.table');
      return tbl !== null && tbl.querySelectorAll('.rt-tr-striped').length > 0;
    })()
  ", timeout = 15000)
}

#' Wait until the evidence UI has rendered at least one button.
wait.for.evidence.ui <- function(app) {
  app$wait_for_js("
    (function() {
      var el = document.getElementById('target.evidence.ui');
      return el !== null && el.querySelectorAll('button').length > 0;
    })()
  ", timeout = 15000)
}

#' Select a gene and wait for the evidence UI to render.
select.gene <- function(app, gene) {
  app$set_inputs(`target.gene` = gene)
  wait.for.evidence.ui(app)
  app$wait_for_idle(timeout = 15000)
}

#' Select a gene and return the "Compare to Ubiquitinomics" button ID
#' for the first proteomics experiment that has data for the gene's condition.
setup.compare.btn <- function(app) {
  gene <- paper.data %>% dplyr::slice(1) %>% dplyr::pull(gene)
  select.gene(app, gene)
  
  selected.row <- paper.data[paper.data$gene == gene, ]
  condition    <- strsplit(selected.row$Compound.IDs, " & ", fixed = TRUE)[[1]][1]
  
  # Find first non-ubiquitinomics experiment that has data for this condition.
  # hek.crbn.6h.screen uses cmpds.data.screening with a CMPD column; all others
  # use their own named data frame with a condition column.
  proteomics.exps <- Filter(function(e) e != "ubiquitinomics", evidence.layer.exp.names)
  
  proteomics.exp <- NULL
  for (e in proteomics.exps) {
    has.data <- tryCatch({
      if (e == "hek.crbn.6h.screen") {
        nrow(cmpds.data.screening[cmpds.data.screening$CMPD == condition, ]) > 0
      } else {
        exp.data <- get(e)
        !is.null(exp.data) && nrow(exp.data[exp.data$condition == condition, ]) > 0
      }
    }, error = function(err) FALSE)
    
    if (isTRUE(has.data)) {
      proteomics.exp <- e
      break
    }
  }
  
  if (is.null(proteomics.exp)) stop("No proteomics experiment found for condition: ", condition)
  
  paste0("compare.to.ubi__", gene, "__", proteomics.exp, "__", condition, ".btn")
}


# ===========================================================================
# 1. DATA LOADING & TRANSFORMATION
# ===========================================================================

test_that("paper.data loads and has expected columns", {
  expect_s3_class(paper.data, "data.frame")
  
  required.cols <- c(
    "gene", "compounds",
    "Adjusted.p-value.(Ubiqutinomics)", "Adjusted.p-value.(Proteomics)",
    "Adjusted.p-value.-log10(Ubiqutinomics)", "Adjusted.p-value.-log10(Proteomics)",
    "Compound.IDs", "Protein.sequence.positions"
  )
  expect_true(
    all(required.cols %in% colnames(paper.data)),
    label = paste("Missing columns:", paste(setdiff(required.cols, colnames(paper.data)), collapse = ", "))
  )
})

test_that("paper.data -log10 columns are capped at 20", {
  expect_lte(max(paper.data$`Adjusted.p-value.-log10(Ubiqutinomics)`, na.rm = TRUE), 20)
  expect_lte(max(paper.data$`Adjusted.p-value.-log10(Proteomics)`,    na.rm = TRUE), 20)
})

test_that("paper.data compounds column counts ' & ' separators correctly", {
  manual.count <- stringr::str_count(paper.data$Compound.IDs, " & ") + 1L
  expect_equal(paper.data$compounds, manual.count)
})

test_that("apply.cmpd.name.strip strips prefix and reformats correctly", {
  expect_equal(apply.cmpd.name.strip("C_NE_42"),  "NE42")
  expect_equal(apply.cmpd.name.strip("C_NE_001"), "NE1")
  expect_equal(apply.cmpd.name.strip("C_NE_960"), "NE960")
})

test_that("plates.meta.data has expected renamed columns", {
  expected.cols <- c(
    "condition", "plate.id.screening",
    "plate.id.hek.crbn.6h", "plate.id.hek.crbn.24h",
    "plate.id.hek.crbn.ko.24h", "ubiquitinomics"
  )
  expect_true(all(expected.cols %in% colnames(plates.meta.data)))
})

test_that("ubiquitinomics data frame excludes 'na' and 'tbd' entries", {
  bad.vals <- c("na", "tbd", NA)
  expect_false(any(ubiquitinomics$ubiquitinomics %in% bad.vals))
  expect_false(any(is.na(ubiquitinomics$ubiquitinomics)))
})

test_that("combined.significance.for.scatter returns correct categories", {
  expect_equal(combined.significance.for.scatter("UP",  "UP",  "Ubiquitinome", "Proteome"), "Both")
  expect_equal(combined.significance.for.scatter("UP",  "no",  "Ubiquitinome", "Proteome"), "Ubiquitinome")
  expect_equal(combined.significance.for.scatter("no",  "DOWN","Ubiquitinome", "Proteome"), "Proteome")
  expect_equal(combined.significance.for.scatter("no",  "no",  "Ubiquitinome", "Proteome"), "n.s.")
})

test_that("card.title returns expected strings for known experiment names", {
  expect_match(card.title("ubiquitinomics"),     "Ubiquitinomics:")
  expect_match(card.title("hek.crbn.6h"),        "Proteomics:")
  expect_match(card.title("hek.crbn.6h.screen"), "Screen")
})


# ===========================================================================
# 2. OVERVIEW TABLE RENDERING
# ===========================================================================

test_that("overview table renders without error on app start", {
  app <- AppDriver$new(app.dir, name = "overview-table")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  wait.for.table(app)
  
  tbl.html <- app$get_html(selector = "#overview\\.table")
  expect_false(is.null(tbl.html))
  expect_true(nchar(tbl.html) > 0)
})

test_that("overview table contains gene column header", {
  app <- AppDriver$new(app.dir, name = "table-gene-col")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  wait.for.table(app)
  
  tbl.html <- app$get_html(selector = "#overview\\.table")
  expect_match(tbl.html, "Gene", ignore.case = TRUE)
})

test_that("overview table pagination is present", {
  app <- AppDriver$new(app.dir, name = "table-pagination")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  wait.for.table(app)
  
  tbl.html <- app$get_html(selector = "#overview\\.table")
  expect_match(tbl.html, "rt-pagination|aria-label=\"pagination\"", ignore.case = TRUE)
})


# ===========================================================================
# 3. EVIDENCE-LAYER UI (VOLCANO PLOTS) ON GENE SELECTION
# ===========================================================================

test_that("selecting a gene via dropdown renders evidence UI", {
  app <- AppDriver$new(app.dir, name = "gene-dropdown")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  
  gene <- sort(unique(paper.data$gene))[1]
  select.gene(app, gene)
  
  evidence.html <- app$get_html(selector = "#target\\.evidence\\.ui")
  expect_false(is.null(evidence.html))
  expect_match(evidence.html, gene, ignore.case = TRUE)
})

test_that("evidence UI contains at least one volcano plot output", {
  app <- AppDriver$new(app.dir, name = "volcano-present")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  
  gene <- sort(unique(paper.data$gene))[1]
  select.gene(app, gene)
  
  evidence.html <- app$get_html(selector = "#target\\.evidence\\.ui")
  expect_match(evidence.html, "shiny-plot-output|volcano_plot", ignore.case = TRUE)
})

test_that("clicking a table row updates the dropdown and evidence UI", {
  app <- AppDriver$new(app.dir, name = "table-row-click")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  wait.for.table(app)
  
  # Click a cell in the first data row to trigger reactable's selection binding
  app$run_js("
    (function() {
      var tbl = document.getElementById('overview.table');
      var cell = tbl.querySelector('.rt-tr-striped .rt-td');
      if (cell) cell.click();
    })()
  ")
  
  # Wait for evidence UI to render — confirms the full chain fired:
  # cell click -> reactable selection -> observeEvent -> updateSelectizeInput
  # -> target.gene reactiveVal -> evidence UI renders
  wait.for.evidence.ui(app)
  app$wait_for_idle(timeout = 15000)
  
  # target.gene is a multi-select selectize; get_value returns a character vector
  dropdown.val <- app$get_value(input = "target.gene")
  expect_true(length(dropdown.val) > 0)
  expect_true(all(nchar(dropdown.val) > 0))
  
  evidence.html <- app$get_html(selector = "#target\\.evidence\\.ui")
  expect_false(is.null(evidence.html))
  expect_true(nchar(evidence.html) > 0)
})

test_that("tab panels are created for each compound of the selected gene", {
  app <- AppDriver$new(app.dir, name = "compound-tabs")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  
  multi.gene <- paper.data %>%
    dplyr::filter(compounds > 1) %>%
    dplyr::slice(1) %>%
    dplyr::pull(gene)
  select.gene(app, multi.gene)
  
  evidence.html <- app$get_html(selector = "#target\\.evidence\\.ui")
  compound.ids  <- strsplit(
    paper.data[paper.data$gene == multi.gene, ]$Compound.IDs,
    split = " & ", fixed = TRUE
  )[[1]]
  
  for (cid in compound.ids) {
    expect_match(evidence.html, cid, fixed = TRUE,
                 label = paste("Tab for compound", cid, "not found"))
  }
})


# ===========================================================================
# 4. ADDITIONAL LABELS ON VOLCANO PLOT CLICK / BRUSH
# ===========================================================================

test_that("clicking a point on the volcano plot updates additional labels", {
  app <- AppDriver$new(app.dir, name = "volcano-click")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  
  gene <- sort(unique(paper.data$gene))[1]
  select.gene(app, gene)
  
  selected.row   <- paper.data[paper.data$gene == gene, ]
  condition      <- strsplit(selected.row$Compound.IDs, " & ", fixed = TRUE)[[1]][1]
  exp.name       <- evidence.layer.exp.names[1]
  plot.output.id <- paste0("volcano_plot__", gene, "__", exp.name, "__", condition)
  click.input.id <- paste0(plot.output.id, "__click")
  
  app$set_inputs(
    !!click.input.id := list(x = 0, y = 1, coords_css = list(x = 200, y = 200),
                             coords_img = list(x = 200, y = 200),
                             img_css_ratio = list(x = 1, y = 1),
                             panelvar1 = NULL, mapping = list(x = "log2.fc", y = "std.err"),
                             domain = list(left = -3, right = 3, bottom = 0, top = 5),
                             range  = list(left = 50, right = 350, bottom = 350, top = 50)),
    allow_no_input_binding_ = TRUE,
    priority_ = "event"
  )
  app$wait_for_idle(timeout = 10000)
  
  error.html <- app$get_html(selector = paste0(
    "#", gsub(".", "\\\\.", plot.output.id, fixed = TRUE), " .shiny-output-error"
  ))
  expect_true(is.null(error.html) || nchar(error.html) == 0)
})

test_that("clear labels button resets additional labels without error", {
  app <- AppDriver$new(app.dir, name = "clear-labels")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  
  gene <- sort(unique(paper.data$gene))[1]
  select.gene(app, gene)
  
  app$run_js("document.getElementById('clear.labels.btn').click();")
  app$wait_for_idle(timeout = 10000)
  
  error.html <- app$get_html(selector = ".shiny-output-error")
  expect_true(is.null(error.html) || nchar(error.html) == 0)
})

test_that("brushing points on volcano plot fires brush input without error", {
  app <- AppDriver$new(app.dir, name = "volcano-brush")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  
  gene <- sort(unique(paper.data$gene))[1]
  select.gene(app, gene)
  
  selected.row   <- paper.data[paper.data$gene == gene, ]
  condition      <- strsplit(selected.row$Compound.IDs, " & ", fixed = TRUE)[[1]][1]
  exp.name       <- evidence.layer.exp.names[1]
  plot.output.id <- paste0("volcano_plot__", gene, "__", exp.name, "__", condition)
  brush.input.id <- paste0(plot.output.id, "__brush")
  
  app$set_inputs(
    !!brush.input.id := list(
      xmin = -1, xmax = 1, ymin = 0.5, ymax = 2,
      coords_css  = list(xmin = 100, xmax = 300, ymin = 100, ymax = 300),
      coords_img  = list(xmin = 100, xmax = 300, ymin = 100, ymax = 300),
      img_css_ratio = list(x = 1, y = 1),
      mapping = list(x = "log2.fc", y = "std.err"),
      domain  = list(left = -3, right = 3, bottom = 0, top = 5),
      range   = list(left = 50, right = 350, bottom = 350, top = 50),
      direction = "xy", outputId = plot.output.id
    ),
    allow_no_input_binding_ = TRUE,
    priority_ = "event"
  )
  app$wait_for_idle(timeout = 10000)
  
  error.html <- app$get_html(selector = ".shiny-output-error")
  expect_true(is.null(error.html) || nchar(error.html) == 0)
})


# ===========================================================================
# 5. COMPARISON SCATTERPLOT MODAL
# ===========================================================================

test_that("'Compare to Ubiquitinomics' button opens a modal dialog", {
  app <- AppDriver$new(app.dir, name = "compare-modal")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  
  btn.id <- setup.compare.btn(app)
  
  app$run_js(sprintf("document.getElementById('%s').click();", btn.id))
  app$wait_for_js("
    (function() {
      var m = document.querySelector('.modal-dialog');
      return m !== null && m.innerHTML.length > 0;
    })()
  ", timeout = 15000)
  
  modal.html <- app$get_html(selector = ".modal-dialog")
  expect_false(is.null(modal.html))
  expect_true(nchar(modal.html) > 0)
})

test_that("comparison modal contains a scatterplot output element", {
  app <- AppDriver$new(app.dir, name = "compare-scatterplot-present")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  
  btn.id <- setup.compare.btn(app)
  
  app$run_js(sprintf("document.getElementById('%s').click();", btn.id))
  app$wait_for_js("
    (function() {
      var m = document.querySelector('.modal-dialog');
      return m !== null && m.innerHTML.length > 0;
    })()
  ", timeout = 15000)
  
  modal.html <- app$get_html(selector = ".modal-dialog")
  expect_match(modal.html, "shiny-plot-output|scatterplot\\.ubi", ignore.case = TRUE)
})

test_that("comparison modal title references both experiment types", {
  app <- AppDriver$new(app.dir, name = "compare-modal-title")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  
  btn.id <- setup.compare.btn(app)
  
  app$run_js(sprintf("document.getElementById('%s').click();", btn.id))
  app$wait_for_js("
    (function() {
      var m = document.querySelector('.modal-dialog');
      return m !== null && m.innerHTML.length > 0;
    })()
  ", timeout = 15000)
  
  modal.title <- app$get_html(selector = ".modal-title")
  expect_match(modal.title, "Proteomics",     ignore.case = TRUE)
  expect_match(modal.title, "Ubiquitinomics", ignore.case = TRUE)
})

test_that("comparison scatterplot renders without visible error", {
  app <- AppDriver$new(app.dir, name = "compare-no-error")
  on.exit(app$stop(), add = TRUE)
  
  app$wait_for_idle()
  dismiss.changelog.modal(app)
  
  btn.id <- setup.compare.btn(app)
  
  app$run_js(sprintf("document.getElementById('%s').click();", btn.id))
  app$wait_for_js("
    (function() {
      var m = document.querySelector('.modal-dialog');
      return m !== null && m.innerHTML.length > 0;
    })()
  ", timeout = 15000)
  app$wait_for_idle(timeout = 20000)
  
  error.html <- app$get_html(selector = ".modal-dialog .shiny-output-error")
  expect_true(is.null(error.html) || nchar(error.html) == 0)
})