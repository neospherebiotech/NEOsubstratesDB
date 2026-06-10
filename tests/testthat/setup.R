library(testthat)
library(shinytest2)
library(dplyr)

# chromote / Chrome compatibility fix =========================================
#
# Chrome 120+ rejects setting window position on existing targets (-32602).
# Pre-initialise the default chromote object with args that prevent this.
chromote::set_default_chromote_object(
  chromote::Chromote$new(
    browser = chromote::Chrome$new(
      args = c(
        "--headless",
        "--no-first-run",
        "--no-default-browser-check",
        "--no-sandbox",
        "--disable-dev-shm-usage",
        "--force-color-profile=srgb",
        "--disable-extensions",
        "--mute-audio",
        "--window-size=1280,800"
      )
    )
  )
)