# Blind Disk-Integrated Exoplanet Biosignature Detection on NASA PDS Galileo NIMS Earth, Venus, and Moon Flyby Spectra

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25166492.svg)](https://doi.org/10.5281/zenodo.25166492)

A blind, pre-registered, three-model disk-integrated exoplanet biosignature benchmark applied to **23 verified 408-band `LONG_MAP` (`0.7–5.2 µm`) NASA PDS Galileo NIMS cubes** from the 1990 and 1992 flybys of **Earth** (`GO_1102` Dec 1990 × 6, `GO_1103` Dec 1992 × 3), **Venus** (`GO_1101` Feb 1990 × 7), and the **Moon** (`GO_1102` × 5, `GO_1103` × 2), calibrated on **4,500 strictly out-of-sample pre-unblinding synthetic trials**.

Replicating the classic Sagan et al. (1993) Galileo "Earth as an exoplanet" experiment under strict pre-registration (`FREEZE.md`), the frozen pipeline blindly separates **Earth** from **Venus** and **Moon** via atmospheric redox disequilibrium (**`O2-A 0.762 µm` + `H2O 0.94/1.13 µm` + `CH4 3.31 µm`**) with **`0/14` abiotic false positives** across all native and SNR-degraded trials, while diagnosing real-world instrument saturation, `2.32 µm` vs `3.31 µm` `CH4` continuum convexity, and disk-integrated vegetation red-edge dilution.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; pipeline implementation, NASA PDS Galileo NIMS ingestion, pre-unblinding synthetic null/injection calibration, statistical analysis, and independent blind `CLEAN_ROOM` refereeing (R1 + R2) were performed with AI assistance. All headline numbers, negative controls, SNR degradation curves, and real-host injection controls are reproduced bit-for-bit from public NASA PDS data (`https://pds-imaging.jpl.nasa.gov/data/`, 23/23 PDS 32-bit `CHECKSUM` and SHA-256 verified) and locked by **6 permanent `pytest` regression tests**. Not externally peer-reviewed.
- **Independent Blind Audit:** **`VERDICT: ACCEPT`** in Round 2 ([`REFEREE_R1.md`](REFEREE_R1.md), [`REFEREE_R2.md`](REFEREE_R2.md), audited commit `c97e8b2a86eb77bc1c5c3cff0ced3a7d9e54fd0e`).

---

## Headline Results (`23/23` NASA PDS Galileo NIMS Cubes)

### 1. Native Disk-Integrated Performance ([`results/unblind_results.json`](results/unblind_results.json))

| Target | N Cubes | Model A (IUT Matched-Filter) | Model B (Global RT — Retired) | Model C (Synthetic OOS + Perm) | **Consensus (`>= 2/3`)** |
|---|---:|---:|---:|---:|---:|
| **EARTH (1990 + 1992)** | 9 (8 unsat.) | **8/9** (**`8/8`** unsat.) | 3/9 | **7/9** (**`7/8`** unsat.) | **7/9** (**`7/8`** unsat.) |
| **VENUS (1990)** | 7 | **0/7** | 2/7 | **0/7** | **0/7** |
| **MOON (1990 + 1992)** | 7 | **0/7** | 0/7 | **0/7** | **0/7** |
| **AUROC (All 23 / 22 Unsat.-Earth)** | 23 | **0.9405** / **`1.0000`** | 0.6429 / 0.5982 | **0.9206** / **`1.0000`** | — |

- **Model A (Intersection-Union Test `min(z_O2, z_H2O, z_CH4)`):** Detects **`8/8` unsaturated Earth cubes** (`S_A = 2.24–3.63`; `z_O2 = 2.74–7.96`, `z_H2O = 7.14–11.54`, `z_CH4_331 = 3.44–5.59`) across both 1990 and 1992 flybys, and **`0/7` Venus** & **`0/7` Moon** (`AUROC = 1.0000` unsaturated / `0.9405` all 23).
- **Model C (Synthetic-Trained L2-Logistic + 300-Shuffle Circular-Shift Wavelength Permutation):** Detects **`7/8` unsaturated Earth cubes** (`p_perm = 0.0042–0.0211`; `e1wgms02.qub` honestly missed `p_perm <= 0.02` at `p_perm = 0.0211` despite `P_bio = 0.805`) and **`0/14` abiotic cubes** (`0/7` Venus, `0/7` Moon; `AUROC = 1.0000` unsaturated / `0.9206` all 23).
- **Model B (Global Beer-Lambert RT — Explicitly Retired):** Achieved `AUROC = 1.0000` on synthetic trials at `SNR >= 50` but collapsed on real planetary cloud continua (`3/9` Earth, `2/7` Venus false positives, `AUROC = 0.6429`) and is formally retired in [`GRIEF.md`](GRIEF.md).

### 2. Physical & Observational Diagnostics
- **`3.31 µm` vs `2.32 µm` `CH4` Diagnosis:** On real Earth spectra, `z(CH4_232)` is **negative (`-3.52` to `-9.48`) on all `8/8` unsaturated Earth cubes** because the `2.25 µm` window sits between saturated `1.88 µm` and `2.70 µm` `H2O` bands, making the continuum strongly convex upward. In contrast, the `3.31 µm` `CH4` `ν3` fundamental is strongly positive (**`z(CH4_331) = +3.44` to `+5.59`**) on **`8/8` unsaturated Earth cubes** vs `-3.03` to `0.00` on all 7 Moon cubes.
- **1992 Australia Localized Vegetation Red-Edge (`VRE`) vs Disk Dilution:** In `e2wausie.qub` (1992 Earth Australia), individual spatial pixels show a strong localized chlorophyll red-edge (**`median z_VRE = +2.20`, `p95 = +4.18`, `54.2% > 2σ`**; verified across all 6,747 good pixels at `median = +2.18`, `53.6% > 2σ`), which is diluted to `z_VRE = 0.32` in flux-weighted disk-integrated averages by bright white clouds and dark oceans. Atmospheric redox disequilibrium (`O2-A + H2O + CH4 3.31 µm`) is substantially more robust in disk-integrated light.
- **SNR Degradation Curve (`2,300` MC trials on real planetary spectra):** Consensus Earth detection is **`0.756`** (`SNR = 100`), **`0.728`** (`SNR = 50`), **`0.411`** (`SNR = 20`), **`0.144`** (`SNR = 10`), and **`0.056`** (`SNR = 5`) — while **Venus and Moon remain at `0.000` false-positive rate across all `1,400` abiotic trials from `SNR = 100` down to `SNR = 5`**.
- **Real-Host Planted Injection Controls:** **`3/3` (100%)** unanimous recovery on all high-pixel-count unsaturated Moon hosts (`>= 34` pixels: `e1liod10.qub`, `e1leod11.qub`, `e2llnmos.qut`; `S_A = 5.33–12.49`, `logBF_B = 101.1–720.0`, `P_bio_C = 0.999–1.000`); `0/11` on shortwave-saturated hosts lacking valid `0.76 µm` channels.

---

## Key Disclosed Caveats & R1/R2 Audit Resolutions (M1–M3; see [`GRIEF.md`](GRIEF.md))

1. **M1 — Shortwave Saturation & Intact `O2_076` Abiotic Host Count:** Galileo NIMS was built for Jupiter (`5.2 AU`), causing `HIGH_INSTR_SATURATION (-32765)` at `0.72–1.0 AU`. Even after ingestion-only `saturation_fallback`, **6 of 7 Venus cubes** (`vevlmb01`, `vevft202`, `vevft203`, `vevft210` [which has `2` blue + `2` core channels but `O2_red = 0`], `vevft212`, `vevgli01`) and **1 of 9 Earth cubes** (`e2wandes.qut`) lacked a complete `O2_076` blue/core/red triplet. On the **7 intact abiotic cubes** (`1` Venus `vevglb04.qut` + `6` Moon cubes) with complete `O2_076` triplet coverage, false positives remain **`0/7`** (`S_A = 0.00–0.43`, `P_bio_C = 0.042–0.247`).
2. **M2 — Intact-Host `logBF_B` Upper Bound:** Across the 7 intact abiotic cubes, retired Model B scored **`logBF_B <= 0.0`** (`vevglb04.qut = -5.3`, while `e1liod10.qub`, `e1leod11.qub`, and `e2llnmos.qut` scored `0.00`, clamped by the disequilibrium gate in `src/models.py:384`).
3. **M3 — Shared Matched-Filter Frontend Between Model A and Model C:** `extract_feature_vector` (`src/models.py:405–422`) calls `MatchedFilterBiosigModel().evaluate(wl, iof)` directly, so Model C shares Model A's local matched-filter continuum-removed frontend rather than computing an independent radiative-transfer forward model, while adding independent synthetic-trained L2-logistic feature weighting and a non-parametric 300-shuffle circular-shift wavelength permutation test (`p_perm`).

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                 # Physical, instrumental & statistical assumptions + guardrails
├── CITATION.cff                   # Machine-readable citation metadata
├── FREEZE.md                      # Pre-unblinding freeze protocol & 4,500-trial null validation
├── GRIEF.md                       # Adversarial self-audit, Model B retirement & M1–M3 disclosures
├── LAUNCH_FACTS.md                # Audited provenance, checksums & headline facts
├── LICENSE                        # CC-BY-4.0
├── README.md                      # This file
├── REFEREE_R1.md                  # Independent blind CLEAN_ROOM R1 audit (MINOR REVISION)
├── REFEREE_R2.md                  # Independent blind CLEAN_ROOM R2 re-audit (VERDICT: ACCEPT)
├── STATUS.md                      # Summary of dataset, null swarm, unblinded & reproducibility metrics
├── pyproject.toml                 # Package & pytest config
├── data/
│   └── metadata/
│       └── manifest.json          # 23 NASA PDS Galileo NIMS URLs, 32-bit CHECKSUMs & SHA-256 hashes
├── results/
│   ├── synthetic_null_report.json # 4,500-trial pre-unblinding synthetic null & injection report
│   └── unblind_results.json       # Unblinded 23-cube results, SNR curve & injection controls
├── src/
│   ├── __init__.py
│   ├── fetch_pds.py               # Direct NASA PDS downloader with 32-bit CHECKSUM & SHA-256 checks
│   ├── models.py                  # Blind Models A (IUT), B (RT, retired), and C (OOS + perm)
│   ├── pds_nims.py                # Galileo NIMS PDS3 binary cube/tube parser & disk integrator
│   ├── run_synthetic_nulls.py     # 4,500-trial pre-unblinding synthetic null/injection runner
│   ├── run_unblind.py             # Full 23-cube unblinding, SNR degradation & injection runner
│   └── synthetic.py               # Synthetic planetary spectrum generator (seed = 20261213)
└── tests/
    └── test_pipeline.py           # 6 permanent pytest regression tests
```

---

## Quick Reproduction

Raw NASA PDS `.qub`/`.qut` cubes (>5 MB each) are excluded from this repository and fetched directly from `https://pds-imaging.jpl.nasa.gov/data/` with cryptographic verification against `data/metadata/manifest.json`.

Requires Python 3.10+, `numpy`, `scipy`, and `pytest`:

```bash
# 1. Run all 6 permanent unit & regression tests
pytest -v

# 2. (Optional) Re-run the 4,500-trial pre-unblinding synthetic null & injection benchmark
python -m src.run_synthetic_nulls

# 3. (Optional) Download all 23 verified NASA PDS Galileo NIMS cubes and reproduce unblind_results.json bit-for-bit
python -m src.fetch_pds
python -m src.run_unblind
```

---

## Citation

If you use this code, protocol, or results, please cite:

> Pinho, R. (2026). *Blind Disk-Integrated Exoplanet Biosignature Detection on NASA PDS Galileo NIMS Earth, Venus, and Moon Flyby Spectra (1990–1992)* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25166492 (Concept DOI: `10.5281/zenodo.25166491`).

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

---

## License

Released under **CC-BY-4.0** ([`LICENSE`](LICENSE)).
