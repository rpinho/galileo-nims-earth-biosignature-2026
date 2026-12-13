"""Physically grounded synthetic Galileo NIMS (0.7–5.2 um) planetary spectrum generator.

Generates diverse abiotic null worlds (Venus-like, Moon-like, Mars-like,
photolytic O2-only ocean worlds, volcanic/Titan CH4-only worlds, and
instrument-artifact red-noise continua) as well as planted Earth-like
biosignature worlds (vegetated continents, cloudy ocean worlds, weak biospheres)
at Galileo NIMS spectral sampling and resolution, with realistic SNR degradation
and optional correlated instrumental noise.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np


def default_nims_wavelength_grid() -> np.ndarray:
    """Return a 408-channel wavelength grid matching Galileo NIMS LONG_MAP (0.708–5.20 um)."""
    # 17 detectors x 24 grating steps: Silicon (det 1-2, step ~0.0065 um), InSb (det 3-17, step ~0.013 um)
    det1 = 0.7082 + np.arange(24) * 0.00605
    det2 = 0.8471 + np.arange(24) * 0.00605
    rest = np.linspace(0.9990, 5.2000, 360)
    wl = np.concatenate([det1, det2, rest])
    return np.sort(wl)


def _gauss(wl: np.ndarray, mu: float, sigma: float) -> np.ndarray:
    return np.exp(-0.5 * ((wl - mu) / sigma) ** 2)


def molecular_templates(wl: np.ndarray) -> Dict[str, np.ndarray]:
    """Fixed physical absorption cross-section templates convolved to NIMS resolution.

    NIMS spectral FWHM ~ 0.0125 um (sigma ~ 0.0053 um) for wl < 1.0 um,
    and FWHM ~ 0.025 um (sigma ~ 0.0106 um) for wl >= 1.0 um.
    """
    # O2-A band at 0.762 um (plus weak O2-B at 0.69/1.27 um)
    t_o2 = 1.00 * _gauss(wl, 0.7625, 0.0075) + 0.14 * _gauss(wl, 1.268, 0.014)

    # H2O vapor bands (0.94, 1.135, 1.385, 1.88, 2.68 um)
    t_h2o = (
        0.42 * _gauss(wl, 0.942, 0.018)
        + 0.58 * _gauss(wl, 1.135, 0.022)
        + 0.95 * _gauss(wl, 1.385, 0.038)
        + 1.00 * _gauss(wl, 1.880, 0.048)
        + 0.85 * _gauss(wl, 2.660, 0.090)
    )

    # CO2 bands (1.43, 1.575, 1.605, 2.01, 2.06, 2.75 um)
    t_co2 = (
        0.40 * _gauss(wl, 1.435, 0.020)
        + 0.65 * _gauss(wl, 1.575, 0.018)
        + 0.60 * _gauss(wl, 1.605, 0.018)
        + 1.00 * _gauss(wl, 2.008, 0.024)
        + 0.75 * _gauss(wl, 2.060, 0.024)
        + 0.95 * _gauss(wl, 2.740, 0.075)
    )

    # CH4 bands (1.665, 2.315, 2.37, 3.315 um)
    t_ch4 = (
        0.18 * _gauss(wl, 1.665, 0.022)
        + 0.45 * _gauss(wl, 2.315, 0.032)
        + 0.35 * _gauss(wl, 2.370, 0.030)
        + 1.00 * _gauss(wl, 3.315, 0.055)
    )

    # Vegetation red-edge step template: rises sharply 0.705->0.745 um, flat plateau >=0.75 um
    # Centered at 0.722 um with width 0.010 um, bounded in [0, 1]
    t_vre = 0.5 * (1.0 + np.tanh((wl - 0.722) / 0.011))
    # Taper slowly above 1.2 um so it acts locally as a red-edge step in 0.7-1.1 um
    t_vre = t_vre * np.exp(-0.5 * np.maximum(0.0, wl - 1.15) ** 2 / 0.45**2)

    # Silicate pyroxene/olivine broad mineral bands (~0.98 um, ~2.05 um)
    t_pyx1 = _gauss(wl, 0.98, 0.14)
    t_pyx2 = _gauss(wl, 2.05, 0.25)

    return {
        "O2": t_o2,
        "H2O": t_h2o,
        "CO2": t_co2,
        "CH4": t_ch4,
        "VRE": t_vre,
        "PYX1": t_pyx1,
        "PYX2": t_pyx2,
    }


@dataclass(frozen=True)
class SyntheticSample:
    wavelengths: np.ndarray
    iof: np.ndarray
    label_bio: int           # 1 = biosphere, 0 = abiotic null
    archetype: str
    snr: float
    params: Dict[str, float]


def add_nims_noise(
    iof_clean: np.ndarray,
    snr: float,
    rng: np.random.Generator,
    corr_frac: float = 0.15,
) -> np.ndarray:
    """Degrade a clean reflectance spectrum to target continuum SNR with white + correlated noise."""
    # Reference continuum level at 1.0-1.3 um
    ref = float(np.nanmedian(iof_clean))
    ref = max(ref, 0.02)
    sigma_base = ref / snr
    # Photon-like + floor noise
    sigma = sigma_base * (0.5 + 0.5 * np.sqrt(np.maximum(iof_clean, 0.005) / ref))
    white = rng.normal(0.0, 1.0, size=iof_clean.shape)
    if corr_frac > 0.0:
        # Short-range correlated noise (smoothing kernel of 3 channels)
        raw_c = rng.normal(0.0, 1.0, size=iof_clean.shape)
        kernel = np.array([0.25, 0.5, 0.25])
        corr = np.convolve(raw_c, kernel, mode="same") / np.sqrt(0.25**2 + 0.5**2 + 0.25**2)
        eps = np.sqrt(1.0 - corr_frac**2) * white + corr_frac * corr
    else:
        eps = white
    noisy = iof_clean + sigma * eps
    return np.maximum(noisy, 1e-4)


def generate_synthetic_spectrum(
    wl: np.ndarray,
    archetype: str,
    snr: float,
    rng: np.random.Generator,
) -> SyntheticSample:
    """Generate one synthetic NIMS reflectance spectrum for a given planetary archetype."""
    tpl = molecular_templates(wl)
    x = (wl - 1.5) / 1.5

    tau_o2 = 0.0
    tau_h2o = 0.0
    tau_co2 = 0.0
    tau_ch4 = 0.0
    amp_vre = 0.0
    label_bio = 0

    if archetype == "venus_abiotic":
        # High-albedo H2SO4 clouds that drop sharply > 2.6 um, strong CO2, weak CO at 2.35 um
        cont = rng.uniform(0.55, 0.85) * (1.0 - 0.10 * x) / (1.0 + np.exp((wl - 2.75) / 0.22))
        cont = np.maximum(cont, 0.015)
        tau_co2 = rng.uniform(0.35, 1.40)
        tau_h2o = rng.uniform(0.00, 0.06)
        # Weak CO 2.35 um band on Venus dayside (potential CH4 false positive!)
        tau_co_235 = rng.uniform(0.02, 0.12)
        extra_tau = tau_co_235 * _gauss(wl, 2.35, 0.025)
    elif archetype == "moon_abiotic":
        # Low-albedo lunar regolith with strong positive red slope + pyroxene 1 & 2 um bands
        albedo = rng.uniform(0.07, 0.22)
        slope = rng.uniform(0.25, 0.65)
        cont = albedo * (1.0 + slope * (wl - 0.70))
        extra_tau = rng.uniform(0.04, 0.18) * tpl["PYX1"] + rng.uniform(0.02, 0.14) * tpl["PYX2"]
    elif archetype == "mars_abiotic":
        # Ferric iron-oxide red continuum + moderate CO2 + trace H2O (tests red-slope false positive)
        albedo = rng.uniform(0.15, 0.35)
        cont = albedo * (0.65 + 0.35 * np.tanh((wl - 0.68) / 0.12)) * (1.0 - 0.06 * x)
        tau_co2 = rng.uniform(0.15, 0.55)
        tau_h2o = rng.uniform(0.00, 0.05)
        extra_tau = rng.uniform(0.02, 0.10) * _gauss(wl, 0.88, 0.08)
    elif archetype == "abiotic_o2_ocean":
        # Abiotic photolytic O2 + strong H2O + CO2, NO CH4, NO VRE
        cont = rng.uniform(0.20, 0.55) * np.exp(-0.25 * (wl - 0.7))
        tau_o2 = rng.uniform(0.15, 0.45)
        tau_h2o = rng.uniform(0.40, 1.30)
        tau_co2 = rng.uniform(0.05, 0.40)
        extra_tau = 0.0
    elif archetype == "abiotic_ch4_titan":
        # Reducing CH4 + H2O + CO2, NO O2, NO VRE
        cont = rng.uniform(0.18, 0.50) * np.exp(-0.30 * (wl - 0.7))
        tau_ch4 = rng.uniform(0.25, 1.10)
        tau_h2o = rng.uniform(0.20, 0.90)
        tau_co2 = rng.uniform(0.05, 0.30)
        extra_tau = 0.0
    elif archetype == "pure_noise_continuum":
        # Random smooth polynomial + detector step glitch at 0.85/1.0 um
        c0 = rng.uniform(0.15, 0.60)
        c1 = rng.uniform(-0.15, 0.15)
        c2 = rng.uniform(-0.05, 0.05)
        cont = np.maximum(0.03, c0 + c1 * x + c2 * x**2)
        glitch = np.where((wl > 0.847) & (wl < 0.999), rng.uniform(-0.02, 0.02), 0.0)
        cont = np.maximum(0.02, cont * (1.0 + glitch))
        extra_tau = 0.0
    elif archetype == "earth_vegetated":
        label_bio = 1
        albedo = rng.uniform(0.18, 0.48)
        cont = albedo * (1.0 - 0.18 * np.maximum(0.0, wl - 0.75) / 2.8)
        amp_vre = rng.uniform(0.08, 0.35)
        cont = cont * (1.0 + amp_vre * tpl["VRE"])
        tau_o2 = rng.uniform(0.16, 0.40)
        tau_h2o = rng.uniform(0.50, 1.50)
        tau_co2 = rng.uniform(0.08, 0.30)
        tau_ch4 = rng.uniform(0.15, 0.55)
        extra_tau = 0.0
    elif archetype == "earth_ocean_cloudy":
        label_bio = 1
        albedo = rng.uniform(0.22, 0.60)
        # Water clouds drop gently in SWIR > 1.5 um
        cont = albedo * np.exp(-0.32 * np.maximum(0.0, wl - 0.70))
        amp_vre = rng.uniform(0.00, 0.03)
        cont = cont * (1.0 + amp_vre * tpl["VRE"])
        tau_o2 = rng.uniform(0.16, 0.38)
        tau_h2o = rng.uniform(0.55, 1.60)
        tau_co2 = rng.uniform(0.08, 0.28)
        tau_ch4 = rng.uniform(0.15, 0.50)
        extra_tau = 0.0
    elif archetype == "earth_weak_bio":
        label_bio = 1
        albedo = rng.uniform(0.18, 0.50)
        cont = albedo * np.exp(-0.22 * np.maximum(0.0, wl - 0.70))
        amp_vre = rng.uniform(0.02, 0.10)
        cont = cont * (1.0 + amp_vre * tpl["VRE"])
        tau_o2 = rng.uniform(0.10, 0.20)
        tau_h2o = rng.uniform(0.35, 1.00)
        tau_co2 = rng.uniform(0.05, 0.25)
        tau_ch4 = rng.uniform(0.10, 0.28)
        extra_tau = 0.0
    else:
        raise ValueError(f"Unknown archetype: {archetype}")

    total_tau = (
        tau_o2 * tpl["O2"]
        + tau_h2o * tpl["H2O"]
        + tau_co2 * tpl["CO2"]
        + tau_ch4 * tpl["CH4"]
        + extra_tau
    )
    iof_clean = cont * np.exp(-total_tau)
    iof_noisy = add_nims_noise(iof_clean, snr=snr, rng=rng)

    return SyntheticSample(
        wavelengths=wl,
        iof=iof_noisy,
        label_bio=label_bio,
        archetype=archetype,
        snr=snr,
        params={
            "tau_o2": tau_o2,
            "tau_h2o": tau_h2o,
            "tau_co2": tau_co2,
            "tau_ch4": tau_ch4,
            "amp_vre": amp_vre,
        },
    )


ABIOTIC_ARCHETYPES = (
    "venus_abiotic",
    "moon_abiotic",
    "mars_abiotic",
    "abiotic_o2_ocean",
    "abiotic_ch4_titan",
    "pure_noise_continuum",
)

BIOTIC_ARCHETYPES = (
    "earth_vegetated",
    "earth_ocean_cloudy",
    "earth_weak_bio",
)
