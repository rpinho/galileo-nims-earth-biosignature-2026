# STATUS.md — Lane `alien_galileo_nims_earth` (Lead #26)

- **Last Updated (UTC):** 2026-12-13T20:53:00Z
- **Repository:** `rpinho/galileo-nims-earth-biosignature-2026`
- **Compute Environment:** Python 3.13.17, `numpy 2.5.5`, `scipy 1.18.1`, `pytest 9.2.0` (peak RAM `< 0.30 GB`).
- **Pre-Unblind Freeze Commit:** `74432ee97ecede002cd2df40fe0923b1804600d5` (committed `FREEZE.md`, `ASSUMPTIONS.md`, `manifest.json`, all 3 models, `tests/`, and 4,500 synthetic null trials strictly BEFORE unblinding any real PDS spectrum).

---

## 1. Real NASA PDS Galileo NIMS Dataset (`data/metadata/manifest.json`)
- **23 verified 408-band `LONG_MAP` (`0.7–5.2 µm`) cubes/tubes** downloaded directly from `https://pds-imaging.jpl.nasa.gov/data/`:
  - **7 Venus (`GO_1101`, Feb 1990)**
  - **9 Earth (`GO_1102` Dec 1990 × 6 + `GO_1103` Dec 1992 × 3)**
  - **7 Moon (`GO_1102` Dec 1990 × 5 + `GO_1103` Dec 1992 × 2)**
- **23/23** exact match on NASA's built-in PDS 32-bit unsigned `CHECKSUM` + SHA-256 hashes verified.

## 2. Pre-Unblinding Synthetic Null & Injection Swarm (`4,500` trials, `results/synthetic_null_report.json`)
- Caught and fixed a genuine mathematical bug (`sqrt(z_O2 * z_CH4)` triggered 40–55% FPs on high-SNR single-gas `abiotic_o2_ocean` / `abiotic_ch4_titan` nulls); replaced with exact **Intersection-Union Test (`min(z_O2, z_H2O, z_CH4)`)** + permanent pytest regression test `test_iut_min_rejects_high_snr_single_gas_fluctuation`.
- Post-fix 4,500-trial results:
  - **SNR=100:** Consensus `FPR = 0.0000`, `TPR = 1.0000`, `AUROC = 1.0000` (all 3 models)
  - **SNR=50:** Consensus `FPR = 0.0033`, `TPR = 1.0000`, `AUROC = 1.0000` (all 3 models)
  - **SNR=20:** Consensus `FPR = 0.0083`, `TPR = 0.9967`, `AUROC = 0.9987–0.9996`
  - **SNR=10:** Consensus `FPR = 0.0100`, `TPR = 0.8067`, `AUROC = 0.9804–0.9908`

## 3. Unblinded Results on 23 Real NASA PDS Cubes (`results/unblind_results.json`)

### Native Disk-Integrated Performance
| Target | N Cubes | Model A (IUT Matched-Filter) | Model B (Global RT — Retired) | Model C (Synthetic OOS + Perm) | **Consensus (>=2/3)** |
|---|---:|---:|---:|---:|---:|
| **EARTH (1990+1992)** | 9 (8 unsat.) | **8/9** (`8/8` unsat.) | 3/9 | **7/9** (`7/8` unsat.) | **7/9** (`7/8` unsat.) |
| **VENUS (1990)** | 7 | **0/7** | 2/7 | **0/7** | **0/7** |
| **MOON (1990+1992)** | 7 | **0/7** | 0/7 | **0/7** | **0/7** |
| **All-23 AUROC** | 23 | **0.9405** (`1.0000` unsat.) | 0.6429 | **0.9206** (`1.0000` unsat.) | — |

- Every single unsaturated Earth cube (`8/8`, spanning both 1990 and 1992 flybys) independently detected **`O2-A (0.762 µm)`** (`z = 2.74–7.96`), **`H2O (0.94/1.13 µm)`** (`z = 7.14–11.54`), and **`CH4 (3.31 µm)`** (`z = 3.44–5.59`), with circular-shift permutation `p_perm = 0.0042–0.0211`.
- **0/7 Venus** and **0/7 Moon** triggered consensus detection, Model A, or Model C (including `0/7` false positives across the 7 intact abiotic cubes with complete `O2_076` blue/core/red triplet coverage: `vevglb04.qut` + 6 Moon cubes, all with `logBF_B <= 0.0`).
- **Model C Architecture Note:** `extract_feature_vector` (`src/models.py:405–422`) shares Model A's local matched-filter continuum-removed frontend while adding independent synthetic-trained L2-logistic weighting and circular-shift wavelength permutation testing (disclosed in `GRIEF.md`).
- Spatial check on 1992 Australia (`e2wausie.qub`, 1,000 pixels) confirms localized vegetation red-edge (`median z_VRE = +2.20`, `p95 = +4.18`, `54.2% > 2σ`), diluted in disk-integrated cloud/ocean averages (`z_VRE = 0.32`).

### SNR-Degradation Curve on Real Planetary Spectra (`2,300` MC trials)
| SNR | Earth Consensus Rate | Venus Consensus FPR | Moon Consensus FPR |
|---:|---:|---:|---:|
| 100 | **0.756** | **0.000** | **0.000** |
| 50 | **0.728** | **0.000** | **0.000** |
| 20 | **0.411** | **0.000** | **0.000** |
| 10 | **0.144** | **0.000** | **0.000** |
| 5 | **0.056** | **0.000** | **0.000** |

### Real-Host Planted Injection Controls
- **3/3 (100%)** unanimous recovery on all high-pixel-count unsaturated Moon hosts (`e1liod10.qub`, `e1leod11.qub`, `e2llnmos.qut`: `S_A = 5.33–12.49`, `logBF_B = 101.1–720.0`, `P_bio_C = 0.999–1.000`); `0/11` on shortwave-saturated hosts lacking valid `0.76 µm` channels (disclosed in `GRIEF.md`).

## 4. Verification Status
- `pytest`: **6 passed** in `3.09s` (`tests/test_pipeline.py`)
- Fresh-clone reproducibility check (clean `git clone` from commit `72913b6309dd147c9a1ab7c7cf503a80aeb5b0f6`): **EXACT BIT-FOR-BIT MATCH** across all 5 result sections (`n_cubes`, `summary_native`, `native_results`, `snr_degradation`, `injection_controls`).
