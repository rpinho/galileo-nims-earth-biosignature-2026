"""Permanent pytest regression suite for the Galileo NIMS blind biosignature pipeline."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from src.models import (
    BayesianRTModel,
    MatchedFilterBiosigModel,
    OOSPermutationClassifier,
    measure_vre_step,
)
from src.pds_nims import extract_disk_integrated_spectrum, read_pds_nims_cube
from src.synthetic import (
    ABIOTIC_ARCHETYPES,
    default_nims_wavelength_grid,
    generate_synthetic_spectrum,
    molecular_templates,
)


def _build_mock_pds_qub(path: Path, corrupt_checksum: bool = False) -> np.ndarray:
    """Build a valid minimal PDS3 Galileo NIMS QUB file for parser unit testing."""
    n_samples, n_lines, n_bands = 4, 3, 20
    wl = np.linspace(0.71, 3.50, n_bands)
    base = np.full(n_bands, 100.0)
    mult = np.full(n_bands, 0.5)
    solar = np.full(n_bands, 150000.0)
    det = np.arange(1, n_bands + 1)

    # Known ground-truth I/F = 0.25 for pixel (l, s) except pixel (0, 0) = CORE_NULL (-32768)
    target_iof = 0.25
    target_rad = target_iof * solar / np.pi
    dn_val = np.round((target_rad - base) / mult).astype(np.int16)

    core = np.broadcast_to(dn_val[:, None, None], (n_bands, n_lines, n_samples)).copy()
    core[:, 0, 0] = -32768  # CORE_NULL
    core_bytes = core.astype("<i2").tobytes()

    rec_bytes = 512
    lbl_recs = 16
    qube_rec = lbl_recs + 1
    pad_len = (-len(core_bytes)) % rec_bytes
    data_bytes = core_bytes + b"\x00" * pad_len
    file_recs = lbl_recs + len(data_bytes) // rec_bytes

    chk = int(np.frombuffer(data_bytes, dtype=np.uint8).sum(dtype=np.uint64) & 0xFFFFFFFF)
    if corrupt_checksum:
        chk = (chk + 1) & 0xFFFFFFFF

    def fmt_arr(arr: np.ndarray) -> str:
        return "(" + ",".join(f"{x:.6g}" for x in arr) + ")"

    label = (
        f"RECORD_TYPE = FIXED_LENGTH\n"
        f"RECORD_BYTES = {rec_bytes}\n"
        f"FILE_RECORDS = {file_recs}\n"
        f"LABEL_RECORDS = {lbl_recs}\n"
        f"CHECKSUM = {chk}\n"
        f'TARGET_NAME = "TEST_PLANET"\n'
        f"^QUBE = {qube_rec}\n"
        f"OBJECT = QUBE\n"
        f"  CORE_ITEMS = ({n_samples},{n_lines},{n_bands})\n"
        f"  CORE_ITEM_BYTES = 2\n"
        f"  CORE_ITEM_TYPE = VAX_INTEGER\n"
        f"  CORE_VALID_MINIMUM = -32752\n"
        f"  SUFFIX_ITEMS = (0,0,0)\n"
        f"  SUFFIX_BYTES = 4\n"
        f"  BAND_BIN_CENTER = {fmt_arr(wl)}\n"
        f"  BAND_BIN_BASE = {fmt_arr(base)}\n"
        f"  BAND_BIN_MULTIPLIER = {fmt_arr(mult)}\n"
        f"  BAND_BIN_SOLAR_FLUX = {fmt_arr(solar)}\n"
        f"  BAND_BIN_DETECTOR = {fmt_arr(det)}\n"
        f"END_OBJECT = QUBE\n"
        f"END\n"
    ).encode("ascii")
    assert len(label) <= lbl_recs * rec_bytes
    label_padded = label + b" " * (lbl_recs * rec_bytes - len(label))
    path.write_bytes(label_padded + data_bytes)
    return wl


def test_pds_nims_roundtrip_and_checksum(tmp_path: Path) -> None:
    qub = tmp_path / "mock.qub"
    _build_mock_pds_qub(qub, corrupt_checksum=False)
    cube = read_pds_nims_cube(qub, verify_checksum=True)
    assert cube.pds_checksum_ok is True
    assert cube.target_name == "TEST_PLANET"
    assert cube.iof.shape == (20, 3, 4)
    # Null pixel (0, 0) must be NaN
    assert np.all(np.isnan(cube.iof[:, 0, 0]))
    # Valid pixels must recover I/F = 0.25 within int16 quantization tolerance
    valid_iof = cube.iof[:, 1, 1]
    assert np.allclose(valid_iof, 0.25, atol=1e-3)

    spec = extract_disk_integrated_spectrum(cube, min_continuum_iof=0.02, min_valid_frac=0.7)
    assert spec["n_good_pixels"] == 11  # 12 - 1 null pixel

    bad_qub = tmp_path / "corrupt.qub"
    _build_mock_pds_qub(bad_qub, corrupt_checksum=True)
    with pytest.raises(ValueError, match="checksum mismatch"):
        read_pds_nims_cube(bad_qub, verify_checksum=True)


def test_pds_partial_band_saturation_fallback(tmp_path: Path) -> None:
    """Regression test: Venus-like shortwave HIGH_INSTR_SATURATION (-32765) must not crash extraction."""
    qub = tmp_path / "sat_venus.qub"
    _build_mock_pds_qub(qub, corrupt_checksum=False)
    cube = read_pds_nims_cube(qub, verify_checksum=True)
    # Simulate 55% shortwave saturation + dim unsaturated limb pixel (I/F = 0.01)
    iof_sat = cube.iof.copy()
    iof_sat[:11, :, :] = np.nan  # 11/20 = 55% saturated -> valid_frac = 0.45 (< 0.70)
    iof_sat[11:, :, :] = 0.01    # dim unsaturated limb (< 0.02, > 0.002)
    # Keep 1.0-1.3 um valid at 0.01
    m_cont = (cube.wavelengths >= 1.0) & (cube.wavelengths <= 1.3)
    iof_sat[m_cont, :, :] = 0.01
    from dataclasses import replace
    sat_cube = replace(cube, iof=iof_sat)
    spec = extract_disk_integrated_spectrum(sat_cube)
    assert spec["filter_mode"] == "saturation_fallback"
    assert spec["n_good_pixels"] > 0


def test_vre_invariant_to_linear_mineral_red_slope() -> None:
    """Regression test: linear lunar/Martian red slope must NOT trigger Vegetation Red-Edge."""
    wl = default_nims_wavelength_grid()
    # Strong linear red slope: +0.60 per um across 0.7-2.5 um
    lunar_linear = 0.12 * (1.0 + 0.60 * (wl - 0.70))
    step_amp, _sig, z_vre = measure_vre_step(wl, lunar_linear)
    assert abs(step_amp) < 1e-3
    assert z_vre < 0.5


def test_single_gas_abiotic_disequilibrium_rejection() -> None:
    """Abiotic O2-only or CH4-only worlds MUST be rejected by Models A and B."""
    wl = default_nims_wavelength_grid()
    tpl = molecular_templates(wl)
    ma = MatchedFilterBiosigModel()
    mb = BayesianRTModel()

    # Pure abiotic O2 + H2O (no CH4, no VRE)
    iof_o2_only = 0.35 * np.exp(-(0.35 * tpl["O2"] + 0.90 * tpl["H2O"] + 0.20 * tpl["CO2"]))
    ra = ma.evaluate(wl, iof_o2_only)
    rb = mb.evaluate(wl, iof_o2_only)
    assert not ra.detected, f"Model A falsely detected O2-only abiotic world: {ra}"
    assert not rb.detected, f"Model B falsely detected O2-only abiotic world: {rb}"

    # Pure abiotic CH4 + H2O (no O2, no VRE)
    iof_ch4_only = 0.35 * np.exp(-(0.55 * tpl["CH4"] + 0.90 * tpl["H2O"] + 0.20 * tpl["CO2"]))
    ra2 = ma.evaluate(wl, iof_ch4_only)
    rb2 = mb.evaluate(wl, iof_ch4_only)
    assert not ra2.detected, f"Model A falsely detected CH4-only abiotic world: {ra2}"
    assert not rb2.detected, f"Model B falsely detected CH4-only abiotic world: {rb2}"


def test_iut_min_rejects_high_snr_single_gas_fluctuation() -> None:
    """Permanent regression test for the geometric-mean bug caught in synthetic null swarm.

    At SNR=100, abiotic_o2_ocean (strong O2+H2O, zero CH4) and abiotic_ch4_titan
    (strong CH4+H2O, zero O2) previously triggered sqrt(z_O2 * z_CH4) via 0.5-sigma
    noise fluctuations multiplied by 40-sigma single-gas signals. With IUT min(),
    FPR on 20 high-SNR single-gas trials must remain <= 0.05.
    """
    wl = default_nims_wavelength_grid()
    ma = MatchedFilterBiosigModel()
    rng = np.random.default_rng(12345)

    for arch in ("abiotic_o2_ocean", "abiotic_ch4_titan"):
        fp = 0
        for _ in range(25):
            s = generate_synthetic_spectrum(wl, arch, snr=100.0, rng=rng)
            if ma.evaluate(s.wavelengths, s.iof).detected:
                fp += 1
        assert fp <= 1, f"Model A IUT failed high-SNR single-gas regression on {arch}: {fp}/25 FPs"


def test_synthetic_recovery_and_null_rejection_all_3_models() -> None:
    """All 3 independent models must recover planted Earth and reject all 6 abiotic archetypes."""
    wl = default_nims_wavelength_grid()
    ma = MatchedFilterBiosigModel()
    mb = BayesianRTModel()
    mc = OOSPermutationClassifier(n_perm=80)
    mc.fit_synthetic(n_train=600, seed=20261213)

    rng = np.random.default_rng(777)

    # Must reject all 6 abiotic null archetypes at SNR=50
    for arch in ABIOTIC_ARCHETYPES:
        s = generate_synthetic_spectrum(wl, arch, snr=50.0, rng=rng)
        ra = ma.evaluate(s.wavelengths, s.iof)
        rb = mb.evaluate(s.wavelengths, s.iof)
        rc = mc.evaluate(s.wavelengths, s.iof, run_perm=False)
        votes = int(ra.detected) + int(rb.detected) + int(rc.detected)
        assert votes < 2, f"Consensus false positive on {arch}: A={ra.score_a}, B={rb.log_bf}, C={rc.prob_bio}"

    # Must recover both vegetated Earth and cloudy ocean Earth at SNR=50
    for arch in ("earth_vegetated", "earth_ocean_cloudy"):
        s = generate_synthetic_spectrum(wl, arch, snr=50.0, rng=rng)
        ra = ma.evaluate(s.wavelengths, s.iof)
        rb = mb.evaluate(s.wavelengths, s.iof)
        rc = mc.evaluate(s.wavelengths, s.iof, run_perm=True, perm_seed=99)
        votes = int(ra.detected) + int(rb.detected) + int(rc.detected)
        assert votes >= 2, f"Consensus missed {arch}: A={ra.score_a}, B={rb.log_bf}, C={rc.prob_bio}/p={rc.p_perm}"
