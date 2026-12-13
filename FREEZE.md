# FREEZE.md — Pre-Registration Protocol (Committed BEFORE Unblinding Real PDS Spectra)

- **Freeze Timestamp (UTC):** 2026-12-13T20:36:00Z
- **Blinding Status:** **STRICTLY BLIND** — Zero spectral flux values from any of the 23 NASA PDS Galileo NIMS cubes have been inspected, plotted, or scored prior to this commit. Only PDS ASCII catalog/header metadata (`cumindex.tab`, `RECORD_BYTES`, `CHECKSUM`, `BAND_BIN_*` layout) was used to select dayside illuminated `LONG_MAP` (408-band) cubes and verify binary integrity.

---

## 1. Frozen Dataset (23 Verified NASA PDS Galileo NIMS 408-Band `LONG_MAP` Cubes)
All 23 files are fetched directly from `https://pds-imaging.jpl.nasa.gov/data/`, verified against NASA's built-in 32-bit unsigned PDS `CHECKSUM` (`23/23` exact match) and SHA-256 hashes recorded in `data/metadata/manifest.json`:

- **Venus (7 tubes, `GO_1101`, Feb 1990 flyby):**
  `vevlmb01.qut`, `vevft202.qut`, `vevft203.qut`, `vevft210.qut`, `vevft212.qut`, `vevgli01.qut`, `vevglb04.qut`
- **Earth (9 cubes/tubes across BOTH `GO_1102` Dec 1990 & `GO_1103` Dec 1992 flybys):**
  `e1wgms02.qub`, `e1wgms07.qub`, `e1wgm10a.qub`, `e1wgms21.qub`, `e1wgm24e.qub`, `e1wgms30.qub`, `e2wandes.qut`, `e2wausie.qub`, `e2wgms03.qub`
- **Moon (7 cubes/tubes across BOTH `GO_1102` Dec 1990 & `GO_1103` Dec 1992 flybys):**
  `e1liod10.qub`, `e1leod11.qub`, `e1lpod12.qub`, `e1lrod13.qub`, `e1lfo14b.qub`, `e2llnmos.qut`, `e2lncal1.qut`

Disk-integrated spectrum extraction (`src/pds_nims.py::extract_disk_integrated_spectrum`):
- Illuminated pixel quality filter: `median I/F(1.00–1.30 µm) > 0.02` and `>= 70%` valid finite positive channels across `0.70–3.60 µm`.
- Flux-weighted mean I/F across all passing pixels (mimicking an unresolved exoplanet).

---

## 2. Frozen Three Independent Models & Decision Rules (`src/models.py`)

### Model A — Matched-Filter Continuum-Removed Band-Depth & IUT Disequilibrium Detector
- Pre-registered band windows (`BAND_WINDOWS`):
  - `O2_076`: core `0.754–0.774 µm` (center `0.7625`, σ `0.0075`), shoulders `0.732–0.750` & `0.780–0.806 µm`
  - `H2O_094`: core `0.918–0.968 µm` (center `0.942`, σ `0.018`), shoulders `0.875–0.905` & `0.985–1.020 µm`
  - `H2O_113`: core `1.105–1.170 µm` (center `1.135`, σ `0.022`), shoulders `1.055–1.095` & `1.200–1.245 µm`
  - `CO2_158`: core `1.555–1.625 µm` (center `1.590`, σ `0.024`), shoulders `1.510–1.545` & `1.640–1.690 µm`
  - `CO2_201`: core `1.985–2.085 µm` (center `2.025`, σ `0.032`), shoulders `1.945–1.975` & `2.110–2.165 µm`
  - `CH4_232`: core `2.265–2.415 µm` (center `2.335`, σ `0.042`), shoulders `2.180–2.245` & `2.435–2.485 µm`
  - `CH4_331`: core `3.225–3.410 µm` (center `3.315`, σ `0.055`), shoulders `3.080–3.195` & `3.435–3.550 µm`
  - `VRE`: curvature-corrected slope excess `0.04 * (slope(0.706–0.748) - slope(0.782–0.842)) / median(0.782–0.842)`
- Score: `S_A = min(z_O2, z_H2O, z_CH4) + (0.30 * min(z_O2, z_H2O, z_VRE) if >= 2.0 else 0.0)`, where `z_CH4 = 0.35 * z_CH4_232 + 0.65 * z_CH4_331`.
- **Frozen Detection Threshold:** `S_A >= 2.20`.

### Model B — Full-Spectrum Weighted Beer-Lambert Radiative-Transfer Bayesian Unmixing
- Domain: `0.706–3.52 µm` in log-reflectance `ln(I/F)`, weighted by inverse rolling-MAD second-difference noise (with `3×` downweighting of dark channels `I/F < 5%` of median).
- Compares `H1` (degree-5 continuum + pyroxene + `CO2` + `H2O` + simultaneous `O2` + `CH4` + `VRE`, all physical parameters `>= 0`) against the best of four abiotic null models (`H0_bare`, `H0_co2_h2o`, `H0_o2_only`, `H0_ch4_only`) via BIC/Laplace `logBF_B` (`N_eff = N / 2`), gated on `tau_o2 >= 0.03`, `tau_h2o >= 0.08`, and (`tau_ch4 >= 0.03` or `amp_vre >= 0.03`).
- **Frozen Detection Threshold:** `logBF_B >= 5.0`.

### Model C — Out-of-Sample Synthetic-Trained Classifier + Wavelength Permutation Test
- Trained strictly on `1,200` synthetic spectra (`seed = 20261213`, L2-regularized logistic regression on 11 standardized continuum-removed & IUT features).
- Circular-shift wavelength permutation test (`n_perm = 300`, shifts excluding `±14` channels around 0) on degree-5 continuum-removed residuals.
- **Frozen Detection Threshold:** `P_bio_C >= 0.50` AND `p_perm_C <= 0.02`.

### Primary Consensus Decision Rule
- **Biosignature Detection = TRUE** iff **at least 2 of 3 independent models (`A, B, C`) detect** (`n_votes >= 2`).

---

## 3. Pre-Unblinding Synthetic Validation Results (`results/synthetic_null_report.json`)
Executed across **4,500 strictly out-of-sample synthetic trials** (3,000 abiotic nulls across 6 archetypes + 1,500 planted biosignature injections across 3 Earth-like archetypes × 5 SNR levels):

| SNR | FPR_A | FPR_B | FPR_C | **FPR_Consensus** | TPR_A | TPR_B | TPR_C | **TPR_Consensus** | AUROC_A | AUROC_B | AUROC_C |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0.0017 | 0.0017 | 0.0117 | **0.0017** | 0.3033 | 0.0733 | 0.4533 | **0.3033** | 0.9040 | 0.8899 | 0.9344 |
| 10 | 0.0133 | 0.0033 | 0.0150 | **0.0100** | 0.8067 | 0.4900 | 0.9033 | **0.8067** | 0.9853 | 0.9804 | 0.9908 |
| 20 | 0.0133 | 0.0017 | 0.0150 | **0.0083** | 1.0000 | 0.9433 | 0.9933 | **0.9967** | 0.9995 | 0.9987 | 0.9996 |
| 50 | 0.0083 | 0.0000 | 0.0033 | **0.0033** | 1.0000 | 1.0000 | 1.0000 | **1.0000** | 1.0000 | 1.0000 | 1.0000 |
| 100 | 0.0133 | 0.0000 | 0.0000 | **0.0000** | 1.0000 | 1.0000 | 1.0000 | **1.0000** | 1.0000 | 1.0000 | 1.0000 |

All 5 permanent `pytest` unit/regression tests pass (`5 passed in 2.60s`).

---

## 4. Pre-Registered Success Criteria Upon Unblinding
1. **Clean Separation at Native SNR:** Consensus pipeline detects Earth cubes (`GO_1102` 1990 & `GO_1103` 1992) and rejects **0/7 Venus** and **0/7 Moon** cubes.
2. **SNR Degradation Robustness:** Earth remains cleanly separated from Venus and Moon down to realistic exoplanet SNR (`SNR ~ 20–50`), with abiotic false-positive rate remaining near zero across all SNR levels.
3. **Real-Host Injection Control:** Planting Earth-like `O2 + H2O + CH4 + VRE` into real Venus and Moon NIMS spectra is recovered by the consensus pipeline.
