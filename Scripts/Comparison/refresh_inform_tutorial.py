"""Regenerate the INFORM figures embedded in the website's t08 tutorial."""
from pathlib import Path
import runpy

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ctx = runpy.run_path(str(Path(__file__).with_name("verify_inform_tutorial.py")))
root = Path(__file__).resolve().parents[2]
figdirs = [root / "docs/quarto-hub/tutorials/python/_figures",
           root / "docs/quarto-hub/_site/tutorials/python/_figures"]

def save(name):
    for folder in figdirs:
        folder.mkdir(parents=True, exist_ok=True)
        plt.savefig(folder / name, dpi=150, bbox_inches="tight")
    plt.close()
    print("Wrote", name)

rtoc = ctx["inform"]
lut = ctx["lut"]
soils = [ctx[k] for k in ("dry", "wet", "clay", "sand")]
wl = np.arange(400, 2401)

def spectrum(soil, lai):
    return rtoc(dict(lut, LAI=max(float(lai), 1e-3)), soil.rsoil_wet, leaf_model="Fluspect-B")

lai_grid = np.array([0, 0.5, 1, 2, 3, 5])
curves = [np.array([spectrum(soil, lai) for lai in lai_grid]) for soil in soils]
moisture_sens = np.abs(curves[1] - curves[0])
soiltype_sens = np.maximum.reduce([np.abs(curves[2] - curves[0]),
                                   np.abs(curves[3] - curves[0]),
                                   np.abs(curves[3] - curves[2])])
for data, title, name, cmap in [
    (moisture_sens, "INFORM+Fluspect-B: moisture sensitivity", "t08_moisture_sensitivity_heatmap.png", "viridis"),
    (soiltype_sens, "INFORM+Fluspect-B: soil-type sensitivity", "t08_soiltype_sensitivity_heatmap.png", "magma"),
]:
    plt.figure(figsize=(9, 4.5))
    plt.imshow(data, aspect="auto", origin="lower",
               extent=[wl.min(), wl.max(), lai_grid.min(), lai_grid.max()],
               cmap=cmap, vmax=max(moisture_sens.max(), soiltype_sens.max()))
    plt.colorbar(label="|delta reflectance|")
    for band in [490, 560, 665, 842, 1610, 2190]:
        plt.axvline(band, color="white", lw=0.6, alpha=0.6)
    plt.xlabel("Wavelength (nm)")
    plt.ylabel("Overstorey LAI")
    plt.title(title)
    save(name)

lai_fine = ctx["lai_grid"]
plt.figure(figsize=(8, 5))
plt.plot(lai_fine, ctx["soiltype"], "o-", lw=2, color="sienna", label="soil-type spread")
plt.plot(lai_fine, ctx["moisture"], "s-", lw=2, color="steelblue", label="moisture spread")
plt.xlabel("Overstorey LAI")
plt.ylabel("N870 spread")
plt.title("Forest canopy (INFORM): soil sensitivity")
plt.legend()
save("t08_lai_saturation.png")

eps_grid = np.linspace(0.05, 0.95, 8)
plt.figure(figsize=(8, 5))
for i, eps in enumerate(eps_grid):
    soil = ctx["get_marmit_rsoil"](soil_id=1, L=0.05, eps=float(eps), wl_out=np.arange(400, 2501))
    plt.plot(wl, spectrum(soil, 2), lw=1.6, color=plt.cm.viridis(i / 7), label=f"eps={eps:.2f}")
plt.xlabel("Wavelength (nm)")
plt.ylabel("Forest TOC reflectance")
plt.title("INFORM: MARMIT moisture sweep at LAI=2")
plt.legend(fontsize=7, ncol=2)
save("t08_sweep_marmit_eps.png")

plt.figure(figsize=(8, 5))
ks_daily = [2, 5, 10.5, 30, 68, 150]
for i, daily in enumerate(ks_daily):
    result = ctx["get_stemmus"](Ks=daily / 86400, max_KT=90)
    se = float((result["Sim_Theta"][74, 0] - ctx["theta_r"]) / (ctx["theta_s"] - ctx["theta_r"]))
    soil = ctx["get_marmit_rsoil"](soil_id=1, L=0.05, eps=se, wl_out=np.arange(400, 2501))
    plt.plot(wl, spectrum(soil, 2), lw=1.6, color=plt.cm.viridis(i / 5), label=f"Ks={daily} cm/day")
plt.xlabel("Wavelength (nm)")
plt.ylabel("Forest TOC reflectance")
plt.title("INFORM: STEMMUS Ks sweep at LAI=2")
plt.legend(fontsize=7)
save("t08_sweep_stemmus_ks.png")

lai_sweep = [0, 0.3, 0.5, 1, 1.5, 2, 3, 5, 7, 10]
plt.figure(figsize=(8, 5))
for i, lai in enumerate(lai_sweep):
    plt.plot(wl, spectrum(soils[0], lai), lw=1.6,
             color=plt.cm.YlOrRd(0.2 + 0.75 * i / 9), label=f"LAI={lai}")
plt.xlabel("Wavelength (nm)")
plt.ylabel("Forest TOC reflectance")
plt.title("INFORM: overstorey LAI sweep")
plt.legend(fontsize=7, ncol=2)
save("t08_sweep_lai_curves.png")
