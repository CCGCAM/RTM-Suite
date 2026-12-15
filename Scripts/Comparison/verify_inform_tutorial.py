"""Smoke test the website's STEMMUS -> MARMIT -> INFORM tutorial path."""
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "To-CheckCodes" / "STEMMUS-Python"))
sys.path.insert(0, str(ROOT / "python" / "toolsrtm" / "src"))

from stemmus import Constants, get_stemmus
from toolsrtm.inform import inform
from toolsrtm.indices import get_indices
from toolsrtm.marmit import get_marmit_rsoil

res = get_stemmus(max_KT=90)
constants = Constants()
theta_r = constants["ResidualMC"][0]
theta_s = constants["SaturatedMC"][0]
se = (res["Sim_Theta"][74, 0] - theta_r) / (theta_s - theta_r)
soil = get_marmit_rsoil(soil_id=1, L=0.05, eps=float(se), wl_out=np.arange(400, 2501))

lut = dict(
    N=1.5, Cab=40, Car=8, Anth=1, Cbrown=0, EWT=0.01, LMA=0.009,
    Cs=0.0, fqe=0.01, Cx=0.0, alpha=40,
    LIDFa=-0.35, LIDFb=-0.15, TypeLidf=1, LAI=2,
    hspot=0.01, tts=30, tto=0, psi=0,
    LAIu=1, sd=200, cd=6, h=15, skyl=0.1,
)
reflectance = inform(lut, soil.rsoil_wet, leaf_model="Fluspect-B")
assert reflectance.shape == (2001,) and np.all(np.isfinite(reflectance))
index = float(get_indices(np.arange(400, 2401), reflectance, spectral_domain="SWIR")["N870"][0])
assert np.isfinite(index)
print(f"PASS web tutorial t08: 2001 wavelengths, N870={index:.6f}")

# Re-evaluate the tutorial's quoted N870 spreads after changing the physics.
se_all = (res["Sim_Theta"][:, 0] - theta_r) / (theta_s - theta_r)
wl_full = np.arange(400, 2501)
dry = get_marmit_rsoil(soil_id=1, L=0.05, eps=float(se_all[74]), wl_out=wl_full)
wet = get_marmit_rsoil(soil_id=1, L=0.05, eps=float(se_all[81]), wl_out=wl_full)
clay = get_marmit_rsoil(soil_id=2, L=0.05, eps=float(se_all[74]), wl_out=wl_full)
sand = get_marmit_rsoil(soil_id=17, L=0.05, eps=float(se_all[74]), wl_out=wl_full)
lai_grid = np.array([0.1, 0.3, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 8])

def n870(soil_spectrum, lai):
    row = dict(lut, LAI=lai)
    spectrum = inform(row, soil_spectrum.rsoil_wet, leaf_model="Fluspect-B")
    return float(get_indices(np.arange(400, 2401), spectrum, spectral_domain="SWIR")["N870"][0])

moisture = []
soiltype = []
for lai in lai_grid:
    d, w, c, s = (n870(soil, lai) for soil in (dry, wet, clay, sand))
    moisture.append(abs(w - d))
    soiltype.append(max(d, c, s) - min(d, c, s))
print("LAI:", lai_grid)
print("soil-type spread:", np.round(soiltype, 4))
print("moisture spread:", np.round(moisture, 4))
