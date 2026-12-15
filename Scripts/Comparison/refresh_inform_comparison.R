# Recompute the five INFORM rows of the existing R/Python comparison after
# changing crown transmittance. Keeps its shared LUTs and other model rows.
pkgload::load_all("ToolsRTM", quiet = TRUE)
outdir <- "Scripts/Comparison/_out"
for (model in c("PROSPECT-D", "PROSPECT-PRO", "Liberty", "Fluspect-B", "Fluspect-B-Cx")) {
  slug <- paste0("INFORM_", gsub("[^A-Za-z0-9]", "", model))
  lut <- read.csv(file.path(outdir, paste0("lut_", slug, ".csv")), check.names = FALSE)
  wl <- if (startsWith(model, "Fluspect")) 400:2400 else 400:2500
  spectra <- matrix(NA_real_, nrow(lut), length(wl))
  for (i in seq_len(nrow(lut))) {
    value <- tryCatch(
      suppressMessages(ToolsRTM::inform(lut[i, , drop = FALSE], rep(0.15, 2101), LeafModel = model)),
      error = function(e) NULL
    )
    if (!is.null(value) && length(value) == length(wl)) spectra[i, ] <- value
  }
  out <- as.data.frame(spectra)
  names(out) <- paste0("wl", wl)
  out$row <- seq_len(nrow(lut))
  out$ok <- stats::complete.cases(spectra)
  write.csv(out, file.path(outdir, paste0("refl_R_", slug, ".csv")), row.names = FALSE)
  cat(model, sum(out$ok), "/", nrow(lut), "valid\n")
}
