# Rebuild the website's canopy/leaf comparison against the current R source.
pkgload::load_all("ToolsRTM", quiet = TRUE)
pkgload::load_all("SCOPEinR", quiet = TRUE)
source("Scripts/R/Comparison/compare_RTM_models.R", local = FALSE)
