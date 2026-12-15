# Smoke test the shared INFORM path used by both RTM Shiny apps.
pkgload::load_all("ToolsRTM", quiet = TRUE)

lut <- data.frame(
  N = 1.8, Cab = 45, Car = 10, Anth = 1, Cbrown = 0.1,
  EWT = 0.015, LMA = 0.01, alpha = 40, Prot = 0.002, CBC = 0.007,
  LIDFa = 55, LIDFb = 0, TypeLidf = 2, LAI = 4, hspot = 0.01,
  tts = 30, tto = 5, psi = 0, LAIu = 0.5,
  sd = 650, cd = 4.5, h = 20, skyl = 0.1
)
soil <- rep(0.15, 2101)
expected <- as.numeric(ToolsRTM::inform(lut, soil, LeafModel = "PROSPECT-D"))

# The zero-canopy limit must transmit all incident light, regardless of soil.
bare <- lut
bare$LAI <- -1
for (skyl in c(0, 0.4, 1)) {
  bare$skyl <- skyl
  for (fn in c("foursail_t_s", "foursail_t_o")) {
    actual <- getExportedValue("ToolsRTM", fn)(bare, soil, rep(0.1, 2101), rep(0.2, 2101))
    stopifnot(length(actual) == 2101, all(abs(actual - 1) < 1e-12))
  }
}
cat("PASS R crown transmittance bare-canopy limit\n")

for (app_file in c("Apps/RTMs/app.R", "Courses/AEO-Course/Apps/RTMs/app.R")) {
  app <- new.env(parent = globalenv())
  sys.source(app_file, envir = app)
  actual <- app$run_canopy_model(lut, "inform", "PROSPECT-D", soil)
  stopifnot(nrow(actual) == 2101, all(is.finite(actual$reflectance)))
  stopifnot(isTRUE(all.equal(actual$reflectance, expected, tolerance = 1e-8)))
  cat("PASS", app_file, "INFORM Model Explorer\n")
}
