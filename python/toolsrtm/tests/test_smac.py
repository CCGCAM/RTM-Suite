from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from toolsrtm.smac import SENSORS, get_sensor, get_smac

REFDATA = Path(__file__).parent / "refdata"

ATMO_FIELDS = ["Ta_ss", "Ta_sd", "Ta_oo", "Ta_do", "Ta_s", "Ta_o", "Tg", "Ra_dd", "Ra_so"]

_EXPECTED_NBANDS = {
    "Sentinel2A.MSI": 13, "Sentinel2B.MSI": 13,
    "Sentinel3A.OLCI": 21, "Sentinel3B.OLCI": 21,
    "LANDSAT4.TM": 6, "LANDSAT5.TM": 6, "LANDSAT7.ETM": 6, "LANDSAT8.OLI": 9,
    "TerraAqua.MODIS": 20,
}


def test_all_9_sensors_load_with_correct_band_counts():
    assert set(SENSORS) == set(_EXPECTED_NBANDS)
    for name, nbands in _EXPECTED_NBANDS.items():
        sensor = get_sensor(name)
        assert len(sensor.wl_smac) == nbands
        for coef in sensor.coef.values():
            assert len(coef) == nbands


def test_get_sensor_rejects_unknown_name():
    with pytest.raises(ValueError):
        get_sensor("not-a-real-sensor")


@pytest.mark.parametrize("r_name,slug", [
    ("LANDSAT8.OLI", "landsat8"),
    ("Sentinel3A.OLCI", "sentinel3a"),
    ("TerraAqua.MODIS", "modis"),
    ("Sentinel2B.MSI", "sentinel2b"),
])
def test_get_smac_matches_r_reference(r_name, slug):
    # Cross-checked against a real, unmodified ToolsRTM::get.smac() call
    # (python/scratch/scratch_verify_smac_sensors.R), same geometry/atmosphere
    # inputs for all 4: tts=30, tto=0, psi=0, Pa=1013.25, aot550=0.2, uo3=0.35, uh2o=2.0.
    sensor = get_sensor(r_name)
    atmo = get_smac(sensor, tts=30, tto=0, psi=0, Pa=1013.25, taup550=0.2, uo3=0.35, uh2o=2.0)
    ref = pd.read_csv(REFDATA / f"ref_smac_{slug}.csv")
    for field in ATMO_FIELDS:
        np.testing.assert_allclose(getattr(atmo, field), ref[field].to_numpy(), rtol=1e-9, atol=1e-12)


# --- spectral_convolution ------------------------------------------------------
# Regression tests for a bug (fixed Dec 2026, R and Python) where Sentinel-3 OLCI
# and MODIS band values were wrong: their SRFs are stored in alphabetical band
# order (10, 11, ..., 19, 1, ...) and OLCI's SRF wavelengths are not integers,
# so values were taken at the wrong wavelengths and paired with the wrong bands.

_CENTRE_TOLERANCE_NM = {"Sentinel3A.OLCI": 5, "Sentinel3B.OLCI": 5, "TerraAqua.MODIS": 15}


@pytest.mark.parametrize("name", list(_CENTRE_TOLERANCE_NM))
def test_spectral_convolution_ramp_returns_band_centres(name):
    # On a linear ramp rfl = wl / 2500, each band returns its SRF-weighted
    # centre / 2500, which must be close to the nominal centre wl_smac.
    from toolsrtm.smac import spectral_convolution

    sensor = get_sensor(name)
    wave = np.arange(400, 2501, dtype=float)
    est_centre = spectral_convolution(wave, wave / 2500, sensor) * 2500
    ok = sensor.wl_smac <= 2500  # MODIS has thermal bands outside the spectrum
    np.testing.assert_allclose(est_centre[ok], sensor.wl_smac[ok], atol=_CENTRE_TOLERANCE_NM[name])


def test_spectral_convolution_matches_r_all_sensors():
    from toolsrtm.smac import spectral_convolution

    spectrum = pd.read_csv(REFDATA / "ref_convolution_input_spectrum.csv")
    ref = pd.read_csv(REFDATA / "ref_convolution_rfl_all_sensors.csv")
    for name, rows in ref.groupby("sensor", sort=False):
        sensor = get_sensor(name)
        np.testing.assert_allclose(sensor.wl_smac, rows["wave"].to_numpy())
        out = spectral_convolution(spectrum["wave"].to_numpy(), spectrum["rfl"].to_numpy(), sensor)
        np.testing.assert_allclose(out, rows["RFL"].to_numpy(), rtol=1e-10, atol=1e-12, err_msg=name)
