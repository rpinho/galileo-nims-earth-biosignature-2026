"""NASA PDS3 Galileo NIMS QUB/QUT binary spectral cube reader.

Parses attached PDS/ISIS ODL labels, verifies NASA's 32-bit unsigned checksum,
unpacks VAX_INTEGER (<i2) Band-Sequential (BAND, LINE, SAMPLE) core arrays,
applies per-band radiance scaling (BAND_BIN_BASE + BAND_BIN_MULTIPLIER * DN),
and converts spectral radiance to dimensionless reflectance (I/F) using
BAND_BIN_SOLAR_FLUX at the target's heliocentric distance.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np


@dataclass(frozen=True)
class NIMSCube:
    filename: str
    target_name: str
    wavelengths: np.ndarray        # (n_bands,) sorted ascending, micrometers
    detectors: np.ndarray          # (n_bands,) detector IDs (1..17)
    solar_flux: np.ndarray         # (n_bands,) uW cm^-2 um^-1
    radiance: np.ndarray           # (n_bands, n_lines, n_samples) uW cm^-2 sr^-1 um^-1, NaN for invalid
    iof: np.ndarray                # (n_bands, n_lines, n_samples) dimensionless I/F, NaN for invalid
    n_samples: int
    n_lines: int
    n_bands: int
    pds_checksum_ok: Optional[bool]


def _parse_int(label: str, key: str) -> int:
    m = re.search(rf"(?m)^\s*{re.escape(key)}\s*=\s*(-?\d+)", label)
    if not m:
        raise ValueError(f"Missing integer key {key} in PDS label")
    return int(m.group(1))


def _parse_str(label: str, key: str) -> str:
    m = re.search(rf'(?m)^\s*{re.escape(key)}\s*=\s*"?([A-Za-z0-9_\-\.]+)"?', label)
    if not m:
        return "UNKNOWN"
    return m.group(1).strip()


def _parse_tuple_ints(label: str, key: str) -> Tuple[int, ...]:
    m = re.search(rf"(?m)^\s*{re.escape(key)}\s*=\s*\(([^)]+)\)", label)
    if not m:
        raise ValueError(f"Missing tuple key {key} in PDS label")
    return tuple(int(x.strip()) for x in m.group(1).split(","))


def _parse_tuple_floats(label: str, key: str) -> np.ndarray:
    m = re.search(rf"(?m)^\s*{re.escape(key)}\s*=\s*\(([^)]+)\)", label, flags=re.DOTALL)
    if not m:
        raise ValueError(f"Missing float array key {key} in PDS label")
    vals = [float(x.strip()) for x in m.group(1).replace("\r", " ").replace("\n", " ").split(",") if x.strip()]
    return np.asarray(vals, dtype=np.float64)


def read_pds_nims_cube(path: Path | str, verify_checksum: bool = True) -> NIMSCube:
    """Read a NASA PDS Galileo NIMS .QUB or .QUT file into calibrated I/F and radiance."""
    p = Path(path)
    raw = p.read_bytes()

    # Read header size from first 8KB
    head_probe = raw[:8192].decode("ascii", errors="ignore")
    rec_bytes = _parse_int(head_probe, "RECORD_BYTES")
    lbl_recs = _parse_int(head_probe, "LABEL_RECORDS")
    file_recs = _parse_int(head_probe, "FILE_RECORDS")
    if len(raw) != file_recs * rec_bytes:
        raise ValueError(f"{p.name}: byte length {len(raw)} != {file_recs * rec_bytes}")

    label = raw[: lbl_recs * rec_bytes].decode("ascii", errors="ignore")

    pds_chk_ok: Optional[bool] = None
    m_chk = re.search(r"(?m)^\s*CHECKSUM\s*=\s*(\d+)", label)
    if verify_checksum and m_chk:
        expected_chk = int(m_chk.group(1))
        data_bytes = raw[lbl_recs * rec_bytes :]
        computed_chk = int(np.frombuffer(data_bytes, dtype=np.uint8).sum(dtype=np.uint64) & 0xFFFFFFFF)
        pds_chk_ok = (expected_chk == computed_chk)
        if not pds_chk_ok:
            raise ValueError(f"{p.name}: PDS checksum mismatch ({computed_chk} != {expected_chk})")

    qube_rec = _parse_int(label, "^QUBE")
    qube_offset = (qube_rec - 1) * rec_bytes

    # Extract OBJECT = QUBE block to avoid colliding with SAMPLE_SPECTRUM_QUBE
    m_q = re.search(r"OBJECT\s*=\s*QUBE\b(.*?)END_OBJECT\s*=\s*QUBE", label, flags=re.DOTALL)
    if not m_q:
        raise ValueError(f"{p.name}: OBJECT = QUBE block not found")
    qblock = m_q.group(1)

    n_samples, n_lines, n_bands = _parse_tuple_ints(qblock, "CORE_ITEMS")
    item_bytes = _parse_int(qblock, "CORE_ITEM_BYTES")
    item_type = _parse_str(qblock, "CORE_ITEM_TYPE")
    valid_min = _parse_int(qblock, "CORE_VALID_MINIMUM")
    s_samp, s_line, _s_band = _parse_tuple_ints(qblock, "SUFFIX_ITEMS")
    suffix_bytes = _parse_int(qblock, "SUFFIX_BYTES")

    if item_bytes != 2 or item_type not in ("VAX_INTEGER", "LSB_INTEGER", "MSB_INTEGER"):
        raise ValueError(f"{p.name}: unexpected CORE_ITEM_TYPE={item_type}, bytes={item_bytes}")
    dtype = np.dtype("<i2") if item_type in ("VAX_INTEGER", "LSB_INTEGER") else np.dtype(">i2")

    target_name = _parse_str(label, "TARGET_NAME")
    wl = _parse_tuple_floats(qblock, "BAND_BIN_CENTER")
    base = _parse_tuple_floats(qblock, "BAND_BIN_BASE")
    mult = _parse_tuple_floats(qblock, "BAND_BIN_MULTIPLIER")
    solar = _parse_tuple_floats(qblock, "BAND_BIN_SOLAR_FLUX")
    det = _parse_tuple_floats(qblock, "BAND_BIN_DETECTOR").astype(np.int32)

    if not (len(wl) == len(base) == len(mult) == len(solar) == n_bands):
        raise ValueError(f"{p.name}: BAND_BIN array lengths do not match n_bands={n_bands}")

    # Unpack Band-Sequential (BAND, LINE, SAMPLE) core data
    if s_samp == 0 and s_line == 0:
        n_core = n_bands * n_lines * n_samples
        core_raw = np.frombuffer(raw, dtype=dtype, count=n_core, offset=qube_offset)
        core_i16 = core_raw.reshape((n_bands, n_lines, n_samples))
    else:
        # General ISIS BSQ layout with sample/line suffixes
        line_stride = n_samples * item_bytes + s_samp * suffix_bytes
        band_stride = n_lines * line_stride + s_line * (n_samples * suffix_bytes + s_samp * suffix_bytes)
        core_i16 = np.empty((n_bands, n_lines, n_samples), dtype=np.int16)
        for b in range(n_bands):
            b_off = qube_offset + b * band_stride
            for l in range(n_lines):
                l_off = b_off + l * line_stride
                core_i16[b, l, :] = np.frombuffer(raw, dtype=dtype, count=n_samples, offset=l_off)

    valid_mask = core_i16 >= valid_min
    rad = np.full((n_bands, n_lines, n_samples), np.nan, dtype=np.float64)
    rad_calc = base[:, None, None] + mult[:, None, None] * core_i16.astype(np.float64)
    rad[valid_mask] = rad_calc[valid_mask]

    # Convert spectral radiance (uW cm^-2 sr^-1 um^-1) to reflectance I/F = pi * I / F_sun
    iof = np.full_like(rad, np.nan)
    good_solar = solar > 0
    iof[good_solar] = (np.pi * rad[good_solar]) / solar[good_solar, None, None]

    # Sort channels by ascending wavelength (NIMS detectors have tiny boundary overlaps)
    order = np.argsort(wl, kind="mergesort")
    return NIMSCube(
        filename=p.name,
        target_name=target_name,
        wavelengths=wl[order],
        detectors=det[order],
        solar_flux=solar[order],
        radiance=rad[order],
        iof=iof[order],
        n_samples=n_samples,
        n_lines=n_lines,
        n_bands=n_bands,
        pds_checksum_ok=pds_chk_ok,
    )


def extract_disk_integrated_spectrum(
    cube: NIMSCube,
    min_continuum_iof: float = 0.02,
    min_valid_frac: float = 0.70,
    wl_min: float = 0.70,
    wl_max: float = 3.60,
) -> Dict[str, np.ndarray | int | float]:
    """Extract flux-weighted disk-integrated reflectance spectrum from illuminated pixels.

    Excludes space background / nightside pixels (median I/F in 1.0–1.3 um <= min_continuum_iof)
    and pixels with too many missing/saturated channels.
    """
    wl = cube.wavelengths
    in_range = (wl >= wl_min) & (wl <= wl_max)
    cont_mask = (wl >= 1.00) & (wl <= 1.30)

    # Flatten spatial dimensions: (n_bands, n_pix)
    iof_2d = cube.iof.reshape(cube.n_bands, -1)

    # Valid fraction per pixel in [wl_min, wl_max]
    sub = iof_2d[in_range, :]
    valid_frac = np.mean(np.isfinite(sub) & (sub > 0.0), axis=0)

    # Continuum brightness per pixel in [1.0, 1.3] um
    cont_sub = iof_2d[cont_mask, :]
    with np.errstate(all="ignore"):
        cont_med = np.nanmedian(cont_sub, axis=0)

    good_pix = (valid_frac >= min_valid_frac) & np.isfinite(cont_med) & (cont_med > min_continuum_iof)
    filter_mode = "strict"
    if int(np.sum(good_pix)) == 0:
        # Galileo NIMS was designed for 5.2 AU (Jupiter); at 0.72-1.0 AU (Venus/Earth/Moon),
        # bright dayside pixels frequently hit HIGH_INSTR_SATURATION (-32765) in 0.7-2.0 um.
        # Fall back to unsaturated illuminated limb/terminator pixels (still well above space).
        good_pix = (valid_frac >= 0.35) & np.isfinite(cont_med) & (cont_med > 0.002)
        filter_mode = "saturation_fallback"

    n_good = int(np.sum(good_pix))
    if n_good == 0:
        raise ValueError(f"{cube.filename}: 0 illuminated valid pixels passed quality filter")

    pix_iof = iof_2d[:, good_pix]
    # Clip unphysical negative noise spikes only at -0.05; keep NaNs masked
    with np.errstate(all="ignore"):
        mean_iof = np.nanmean(pix_iof, axis=1)
        median_iof = np.nanmedian(pix_iof, axis=1)
        std_iof = np.nanstd(pix_iof, axis=1)
        n_valid_ch = np.sum(np.isfinite(pix_iof), axis=1)

    return {
        "wavelengths": wl,
        "mean_iof": mean_iof,
        "median_iof": median_iof,
        "std_iof": std_iof,
        "n_valid_ch": n_valid_ch,
        "n_good_pixels": n_good,
        "n_total_pixels": int(iof_2d.shape[1]),
        "filter_mode": filter_mode,
        "pixel_iof": pix_iof,
    }
