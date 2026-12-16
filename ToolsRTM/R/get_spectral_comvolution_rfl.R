#' Get Spectral Convolution for Reflectance
#'
#' This function performs spectral convolution on reflectance data using a specified sensor's
#' spectral response function. The convolution is essential for simulating how well the sensor
#' captures the true reflectance values based on its spectral characteristics.
#'
#' @param df A data frame containing the high-resolution reflectance data to be convoluted.
#' Must have a `wave` column (wavelength, nm) and an `rfl` column (reflectance) -- e.g.
#' `data.frame(wave = dataSpec_PDB[, 1], rfl = my_reflectance)`.
#' @param sensor.i The sensor to convolve onto -- one of the package's bundled sensor objects,
#' e.g. `ToolsRTM::Sentinel2A.MSI`, `ToolsRTM::LANDSAT8.OLI`, `ToolsRTM::TerraAqua.MODIS`
#' (also accepts the bare sensor name as a character string, e.g. `"LANDSAT8.OLI"`, which is
#' resolved to the matching bundled object automatically). Supported sensors:
#' "LANDSAT4.TM", "LANDSAT5.TM", "LANDSAT7.ETM", "LANDSAT8.OLI", "Sentinel2A.MSI",
#' "Sentinel2B.MSI", "Sentinel3A.OLCI", "Sentinel3B.OLCI", and "TerraAqua.MODIS".
#' @param get.plots A boolean value indicating whether to generate plots of the spectral convolution.
#'                  Default is TRUE.
#'
#' @details Each band value is the SRF-weighted mean of the spectrum. The spectrum is
#' linearly interpolated at the SRF sample wavelengths, so SRFs on a non-integer grid
#' (Sentinel-3 OLCI) or a 10 nm grid (MODIS) are handled too. SRF samples outside the
#' spectrum's wavelength range are ignored and the weights renormalised over the rest;
#' a band with no sample inside the range (e.g. MODIS thermal bands) returns `NA`.
#'
#' @return A data frame containing the convoluted reflectance values for the specified sensor,
#' with columns `wave` (band center wavelength, nm) and `RFL` (convolved reflectance).
#' Rows are in the sensor's `wl_smac` order (not always sorted by wavelength).
#' @export
#' @examples
#' df <- data.frame(wave = ToolsRTM::dataSpec_PDB[, 1],
#'                   rfl = 0.05 + 0.3 * ToolsRTM::dataSpec_PDB[, 1] / 2500) # toy reflectance
#' convoluted_results <- get.spectral.convolution.rfl(df, sensor.i = "LANDSAT8.OLI", get.plots = FALSE)

get.spectral.convolution.rfl <- function(df, sensor.i, get.plots=T) {

  # Spectral convolution for a given spectral response function
  # input:
  # get.spectral.convolution:    irradiance or radiance in high resolution, to be convoluted
  # sensor.i:       sensor characterisrtics

  # sensor.i is documented as (and, in every other caller in this package --
  # get.smac(), and ToolsRTM.app's own Shiny app -- is always passed as) the
  # actual bundled sensor OBJECT, e.g. ToolsRTM::LANDSAT8.OLI, not a string.
  # A bare sensor-name string (as this function's own @examples used to show)
  # used to crash here with "subscript out of bounds", because
  # get.coef.SMAC() immediately does sensor[['mission']] on it -- resolve it
  # to the real object first so both calling conventions work.
  if (is.character(sensor.i)) {
    sensor.i <- get(sensor.i, envir = asNamespace("ToolsRTM"))
  }

  sensors.properties = get.coef.SMAC(sensor = sensor.i)
  wlSensor = as.numeric(sensors.properties[['wl.smac']])

  # One SRF per column: column j holds the sample wavelengths (wl.srf.smac)
  # and weights (p.srf.smac) of band number id_smac_in_all[j].
  wl_srf <- as.matrix(sensors.properties$wl.srf.smac)
  p_srf  <- as.matrix(sensors.properties$p.srf.smac)
  df <- df[order(df$wave), ]

  # Weighted mean of the spectrum over one band's SRF. The spectrum is
  # linearly interpolated at the SRF sample wavelengths, so SRFs sampled on
  # a non-integer grid (Sentinel-3 OLCI) or a coarser grid (MODIS, 10 nm)
  # are handled the same way as 1 nm SRFs. Only SRF samples inside the
  # spectrum's range count, and the weights are renormalised over them.
  convolve_band <- function(j) {
    ok <- !is.na(wl_srf[, j]) & !is.na(p_srf[, j])
    wl_j <- wl_srf[ok, j]
    p_j  <- p_srf[ok, j]
    r_j  <- stats::approx(df$wave, df$rfl, xout = wl_j)$y   # NA outside the spectrum
    use  <- !is.na(r_j)
    if (!any(use) || sum(p_j[use]) == 0) return(NA_real_)
    sum(p_j[use] * r_j[use]) / sum(p_j[use])
  }
  rfl_by_column <- vapply(seq_len(ncol(wl_srf)), convolve_band, numeric(1))

  # Return the bands in wl_smac order (the order of band_id_smac and of the
  # SMAC coefficients). For Landsat-7/8 and Sentinel-2 the SRF columns are
  # already in that order. For Sentinel-3 OLCI and Terra/Aqua MODIS they are
  # stored in alphabetical band order (10, 11, ..., 19, 1, 20, ...), so each
  # wl_smac entry is matched to its column through the band number in
  # band_id_smac ("Band 7", "Band Oa7", ...) and id_smac_in_all.
  id_map <- as.numeric(sensor.i$id_smac_in_all)
  labels <- as.character(sensor.i$band_id_smac)
  first_number <- regmatches(labels, regexpr("[0-9]+", labels))   # "Band Oa7 (VIS)" -> "7"
  band_no <- if (length(first_number) == length(labels)) as.numeric(first_number) else NA
  if (length(band_no) == length(id_map) && !anyNA(band_no) && all(band_no %in% id_map)) {
    rfl_out <- rfl_by_column[match(band_no, id_map)]
  } else {
    rfl_out <- rfl_by_column   # no band labels (Sentinel-2): columns are in wl_smac order
  }

  df.conv = data.frame(wave = wlSensor, RFL = rfl_out)


  if (get.plots ==  T){

    plot.conv <- ggplot2::ggplot(data = df.conv, aes(x = wave, y = RFL)) +
      labs(y= " Extraterrestrial irradiance", x = "") +
      geom_line() + theme_bw()

    print(plot.conv)

  }
  return(df.conv)
}
