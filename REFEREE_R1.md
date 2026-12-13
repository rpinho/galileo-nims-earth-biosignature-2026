# REFEREE_R1.md — Blind CLEAN_ROOM Referee Audit (Lead #26)

- **Target Repository:** `galileo-nims-earth-biosignature-2026`
- **Audited Commit (`HEAD`):** `f79be3d3f1ae4f4c11ba09ab6451fce93bbd413a`
- **Audit Standard:** Pre-registered blind `CLEAN_ROOM` referee protocol
- **Compute Environment Used for Fresh-Clone Verification:** Python `3.13.17`, `numpy 2.5.5`, `scipy 1.18.1`, `pytest 9.2.0` (peak RAM `< 0.30 GB`).
- **VERDICT:** **`VERDICT: MINOR REVISION`**

---

## Executive Summary

The pipeline demonstrates strong pre-registration discipline, clean engineering, honest model retirement, and exact bit-for-bit fresh-clone reproducibility on 23 real NASA PDS Galileo NIMS cubes (`GO_1101/1102/1103`). Every core scientific finding survives independent verification from scratch.

However, adversarial channel-by-channel inspection of the raw PDS spectra uncovered **two factual inaccuracies in `GRIEF.md:11-12`** (overstating the number of Venus cubes with an intact `O2_076` window as `2/7` instead of `1/7`, because `vevft210.qut` has `0` valid red-shoulder channels, and misstating the intact-host `logBF_B` bound as `<= -5.0` instead of `<= 0.0`) plus **one methodological disclosure omission** (Model A and Model C share the same matched-filter feature frontend in `src/models.py:407`, which matters once Model B is retired). None of these affect the frozen models, thresholds, or unblinded result tables; all three are clean prose/disclosure fixes, warranting **`VERDICT: MINOR REVISION`**.

---

## 1. Pre-Registration & Git Ordering Audit — **PASS**

- **Pre-unblind freeze commit:** `74432ee97ecede002cd2df40fe0923b1804600d5` (`2026-12-13 15:36:34 -0500`) committed `FREEZE.md`, `ASSUMPTIONS.md`, `data/metadata/manifest.json`, `src/models.py`, `src/pds_nims.py`, `src/run_unblind.py`, `src/run_synthetic_nulls.py`, `results/synthetic_null_report.json` (`4,500` trials), and `tests/test_pipeline.py` strictly before unblinding.
- **Synthetic validation numbers verified:** Every entry in `FREEZE.md:59-63` matches `results/synthetic_null_report.json` to 4 decimal places (`4,500` total trials; SNR=100 Consensus `FPR=0.0000`, `TPR=1.0000`, `AUROC=1.0000`; SNR=50 `FPR=0.0033`, `TPR=1.0000`; SNR=20 `FPR=0.0083`, `TPR=0.9967`).
- **Post-freeze diff audit (`72913b6309dd147c9a1ab7c7cf503a80aeb5b0f6`, `2026-12-13 15:42:08 -0500`):**
  - `src/pds_nims.py:190-196,218`: Added ingestion-only `saturation_fallback` (`valid_frac >= 0.35`, `cont_med > 0.002`) triggered solely when `n_good == 0`.
  - `src/run_unblind.py:103`: Recorded `filter_mode` in JSON output.
  - `tests/test_pipeline.py:107-123`: Added permanent regression test `test_pds_partial_band_saturation_fallback`.
  - **Zero changes** to `src/models.py`, band windows, thresholds, or scoring rules after freeze.

---

## 2. Test Suite & Fresh-Clone Reproducibility — **PASS**

From a clean `git clone` of `f79be3d3f1ae4f4c11ba09ab6451fce93bbd413a` in an isolated temporary directory:
1. **`pytest -v`:** **`6/6` PASSED** (`tests/test_pipeline.py`, 4 expected `RuntimeWarning`s on all-NaN slices).
2. **Fresh NASA PDS Download & Checksum Verification (`src/fetch_pds.py`):** All **23/23** cubes downloaded directly from `https://pds-imaging.jpl.nasa.gov/data/` matched `data/metadata/manifest.json` **bit-for-bit** (`MANIFEST EXACT MATCH: True`) on byte length, NASA PDS 32-bit unsigned `CHECKSUM`, and SHA-256. All `.qub` headers verified `INSTRUMENT_MODE_ID = LONG_MAP` and `INCIDENCE_ANGLE` in `25.51°–75.35°` (`< 80°`, matching `ASSUMPTIONS.md:11`).
3. **Full Unblind Rerun (`src/run_unblind.py`):** **EXACT BIT-FOR-BIT MATCH** against committed `results/unblind_results.json` across all 5 non-timing sections:
   - `n_cubes`: `True`
   - `summary_native`: `True`
   - `native_results`: `True`
   - `snr_degradation`: `True`
   - `injection_controls`: `True`

---

## 3. Core Scientific Claims Audit

| Claim | Source Citation | Independent Audit Result | Status |
|---|---|---|---|
| Model A IUT (`min(z_O2, z_H2O, z_CH4)`) | `src/models.py:233-236`, `STATUS.md:30-35` | `8/8` unsaturated Earth (`S_A = 2.24–3.63`, `z_O2 = 2.74–7.96`, `z_H2O = 7.14–11.54`, `z_CH4_331 = 3.44–5.59`), `0/7` Venus, `0/7` Moon; `AUROC = 0.9405` (all 23) / `1.0000` (22 unsat.-Earth) | **PASS** |
| Model C (OOS synthetic + circular-shift perm) | `src/models.py:450-575`, `STATUS.md:30-35` | `7/8` unsaturated Earth (`e1wgms02.qub` honestly missed `p_perm <= 0.02` at `p_perm = 0.0211` despite `P_bio = 0.805`), `0/7` Venus, `0/7` Moon; `AUROC = 0.9206` (all 23) / `1.0000` (22 unsat.-Earth) | **PASS** |
| Model B retirement | `GRIEF.md:14-19`, `STATUS.md:28-33` | `AUROC = 0.6429` (all 23) / `0.5982` (22 unsat.-Earth); `3/9` Earth (including saturated `e2wandes.qut` at `logBF = 467.13`), `2/7` Venus FP (`vevft202.qut`, `vevft203.qut`). Properly retired per Rule #1. | **PASS** |
| `3.31 µm` vs `2.32 µm` `CH4` diagnosis | `GRIEF.md:21-24`, `results/unblind_results.json` | Verified: `z(CH4_232) = -3.52` to `-9.48` on all `8/8` unsaturated Earth cubes (`H2O` continuum convexity), while `z(CH4_331) = +3.44` to `+5.59` on `8/8` unsaturated Earth cubes. | **PASS** |
| 1992 Australia (`e2wausie.qub`) localized VRE | `GRIEF.md:28`, `STATUS.md:37` | Verified on all `6,747` good pixels: `median = +2.18`, `p90 = +3.84`, `p95 = +4.24`, `p99 = +5.08`, `53.6% > 2.0` (`seed=42` 1,000-pixel sample: `median = +2.27`, `p95 = +4.22`, `55.8% > 2.0`). Consistent with reported `median = +2.20`, `54.2% > 2σ`. | **PASS** |
| SNR degradation & real-host injection controls | `STATUS.md:39-49`, `GRIEF.md:31-37` | Verified bit-for-bit: `0.000` Venus/Moon consensus FPR across all `1,400` MC trials (`SNR = 5..100`); `3/3` unanimous recovery on high-pixel unsaturated Moon hosts (`>= 34` pixels). | **PASS** |

---

## 4. Required Minor Revisions (Exact `file:line` Citations)

### M1. Correct Venus `O2_076` Intact-Host Count (`GRIEF.md:11-12`)
- **Issue:** `GRIEF.md:11-12` states that **5 of 7** Venus cubes lacked `O2_076` coverage and claims **2 Venus cubes** (`vevft210.qut`: 2 blue + 2 core; `vevglb04.qut`: 2 blue + 3 core) + 6 Moon cubes (`0/8` FP) had intact `O2_076` channels.
- **Independent Verification (`src/models.py:104-109`):** `measure_band_matched_filter` requires `len(wb) >= 2 and len(wr) >= 2 and len(wc) >= 2`. Exact valid channel counts `(O2_blue, O2_core, O2_red)` for all 7 Venus cubes are:
  - `vevlmb01.qut`: `(3, 1, 1)` → early-return `0.00`
  - `vevft202.qut`: `(0, 0, 2)` → early-return `0.00`
  - `vevft203.qut`: `(1, 3, 3)` → early-return `0.00`
  - **`vevft210.qut`: `(2, 2, 0)` → early-return `0.00` (missing red shoulder `0.780–0.806 µm`!)**
  - `vevft212.qut`: `(2, 1, 2)` → early-return `0.00`
  - `vevgli01.qut`: `(0, 0, 0)` → early-return `0.00`
  - `vevglb04.qut`: `(2, 3, 4)` → actually measured (`O2_depth = -0.7010`, `O2_z = -1.75`, `n_good_pixels = 10`, dim limb `med_cs = 0.00447`).
- **Required Fix:** Update `GRIEF.md:11-12` to state that **6 of 7** Venus cubes (including `vevft210.qut`, which has `0` valid red-shoulder channels) lacked a complete `O2_076` triplet, leaving **1 Venus cube (`vevglb04.qut`) + 6 Moon cubes = 7 intact abiotic cubes (`0/7` FP)** rather than `2 Venus + 6 Moon = 8` (`0/8` FP).

### M2. Correct `logBF_B` Upper Bound for Intact Abiotic Hosts (`GRIEF.md:12`)
- **Issue:** `GRIEF.md:12` claims the intact Venus + Moon cubes scored `logBF_B <= -5.0`.
- **Actual Values (`results/unblind_results.json`):** Three of the 6 intact Moon cubes (`e1liod10.qub`, `e1leod11.qub`, `e2llnmos.qut`) scored `logBF_B = 0.00` (clamped at `0.0` by `src/models.py:384`), not `<= -5.0`.
- **Required Fix:** Update `GRIEF.md:12` from `logBF_B <= -5.0` to `logBF_B <= 0.0`.

### M3. Disclose Shared Matched-Filter Feature Frontend Between Model A and Model C (`GRIEF.md:19`, `src/models.py:405-422`)
- **Issue:** `GRIEF.md:19` describes Model A and Model C as surviving independent estimators after retiring Model B, without noting that `extract_feature_vector` (`src/models.py:407`) calls `MatchedFilterBiosigModel().evaluate(wl, iof)` directly (including the same `min(z_o2, z_ch4)` and triple-conjunction features at `src/models.py:420-422`).
- **Why Minor:** Model C still adds two distinct statistical layers — synthetic-trained L2-logistic multivariate weighting and an independent non-parametric circular-shift wavelength permutation test (`src/models.py:531-569`, `p_perm = 0.0042–0.0211` on real Earth) — so the scientific conclusion stands.
- **Required Fix:** Add a brief disclosure in `GRIEF.md` noting that Model A and Model C share the local matched-filter feature frontend, while Model C's permutation test provides independent non-parametric wavelength-alignment validation.

---

## Final Verdict

**`VERDICT: MINOR REVISION`** — No code, model, threshold, or unblinded-result changes are required. Commit the three targeted disclosure fixes in `GRIEF.md` (M1–M3) and the lane is ready for acceptance.
