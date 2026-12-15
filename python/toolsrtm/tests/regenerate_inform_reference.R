# Run from the repository root after changing ToolsRTM's INFORM physics.
pkgload::load_all("ToolsRTM", quiet = TRUE)

make_lut <- function(TypeLidf, LIDFa, LIDFb) {
  data.frame(
    N = 1.8, Cab = 45, Car = 10, Anth = 1, Cbrown = 0.1,
    EWT = 0.015, LMA = 0.01, alpha = 40,
    LIDFa = LIDFa, LIDFb = LIDFb, TypeLidf = TypeLidf,
    LAI = 4, hspot = 0.01, tts = 30, tto = 5, psi = 0,
    LAIu = 0.5, sd = 650, cd = 4.5, h = 20, skyl = 0.1
  )
}

for (case in list(c(1, -0.35, -0.15), c(2, 55, 0))) {
  lut <- do.call(make_lut, as.list(case))
  result <- ToolsRTM::inform(lut, rep(0.15, 2101), LeafModel = "PROSPECT-D")
  stopifnot(length(result) == 2101, all(is.finite(result)))
  filename <- sprintf("python/toolsrtm/tests/refdata/ref_inform_typelidf%d.csv", case[1])
  write.csv(data.frame(wl = 400:2500, r_forest = result), filename, row.names = FALSE)
  cat("Wrote", filename, "\n")
}

common <- data.frame(
  LIDFa = 55, LIDFb = 0, TypeLidf = 2, LAI = 4, hspot = 0.01,
  tts = 30, tto = 5, psi = 0, LAIu = 0.5,
  sd = 650, cd = 4.5, h = 20, skyl = 0.1
)
liberty <- data.frame(
  cell.d = 40, inter.c = 0.045, baseline.abs = 0.0004,
  leaf.thick = 1.6, albino.abs = 2, Cab = 40, EWT = 0.015,
  lign.cell = 4, Nitrogen = 1.2, alpha = 40
)
fluspect_cx <- data.frame(
  Cab = 40, Car = 10, EWT = 0.015, LMA = 0.01,
  Cs = 0.1, N = 1.8, fqe = 0.01, Cx = 0.5,
  Prot = 0.001, CBC = 0.008, Anth = 1, alpha = 40
)
for (case in list(
  list(model = "Liberty", lut = cbind(liberty, common), suffix = "liberty", wl = 400:2500),
  list(model = "Fluspect-B-Cx", lut = cbind(fluspect_cx, common), suffix = "fluspectcx", wl = 400:2400)
)) {
  result <- ToolsRTM::inform(case$lut, rep(0.15, 2101), LeafModel = case$model)
  stopifnot(length(result) == length(case$wl), all(is.finite(result)))
  filename <- sprintf("python/toolsrtm/tests/refdata/ref_inform_%s.csv", case$suffix)
  write.csv(data.frame(wl = case$wl, r_forest = result), filename, row.names = FALSE)
  cat("Wrote", filename, "\n")
}
