# LAUNCH_FACTS.md — Blind Galileo NIMS Earth/Venus/Moon Biosignature Benchmark (2026)

## Publication & Provenance
- **Repository:** https://github.com/rpinho/galileo-nims-earth-biosignature-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25166492 (Concept DOI: `10.5281/zenodo.25166491`; Record: https://zenodo.org/records/25166492)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; pipeline implementation, NASA PDS ingestion, statistical analysis, and independent blind `CLEAN_ROOM` refereeing (R1 + R2) were performed with AI assistance; all numbers are reproduced bit-for-bit from public NASA PDS data. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R2 **`VERDICT: ACCEPT`** (`6/6` pytest passed; 23/23 NASA PDS 32-bit `CHECKSUM` + SHA-256 verified; fresh-clone bit-for-bit reproducibility verified — see `REFEREE_R1.md` and `REFEREE_R2.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration Commit:** `FREEZE.md` committed strictly before unblinding (`74432ee97ecede002cd2df40fe0923b1804600d5`); R2 audited commit `c97e8b2a86eb77bc1c5c3cff0ced3a7d9e54fd0e` (Lead #26).
- **Canonical Determinism SHA-256:**
  - `data/metadata/manifest.json`: `3ab2074feb171b8487d8256dec388d0a5a2f181a7e7d68ec1d39ad35d55050f2`
  - `results/synthetic_null_report.json`: `853c598ede762684aca91d202a1f7ff504efeab3990090dc4a8dd3425d487259`
  - `results/unblind_results.json`: `8f521ab7ca388059e3b12d7f0c0f5be616b13aa69dfc9acbfd96a30a5dd7ba7c`

## Verified R2 Headline Numbers

### 1. Verified NASA PDS Dataset (`23/23` Cubes)
- **23 verified 408-band `LONG_MAP` (`0.7–5.2 µm`) cubes/tubes** from `https://pds-imaging.jpl.nasa.gov/data/`:
  - **9 Earth** (`GO_1102` Dec 1990 × 6 + `GO_1103` Dec 1992 × 3; `8` unsaturated + `1` saturated `e2wandes.qut`)
  - **7 Venus** (`GO_1101` Feb 1990)
  - **7 Moon** (`GO_1102` Dec 1990 × 5 + `GO_1103` Dec 1992 × 2)
- `23/23` exact match on NASA PDS 32-bit unsigned `CHECKSUM` and SHA-256 hashes.

### 2. Pre-Unblinding Synthetic Calibration (`4,500` Trials)
- **SNR=100:** Consensus `FPR = 0.0000`, `TPR = 1.0000`, `AUROC = 1.0000` (all 3 models)
- **SNR=50:** Consensus `FPR = 0.0033`, `TPR = 1.0000`, `AUROC = 1.0000` (all 3 models)
- **SNR=20:** Consensus `FPR = 0.0083`, `TPR = 0.9967`, `AUROC = 0.9987–0.9996`
- **SNR=10:** Consensus `FPR = 0.0100`, `TPR = 0.8067`, `AUROC = 0.9804–0.9908`

### 3. Unblinded Native Disk-Integrated Results
- **Model A (IUT Matched-Filter):** **`8/8` unsaturated Earth** (`8/9` all Earth; `S_A = 2.24–3.63`), **`0/7` Venus**, **`0/7` Moon**; **`AUROC = 1.0000`** unsaturated (`0.9405` all 23).
- **Model C (Synthetic OOS + 300-Shuffle Circular-Shift Perm):** **`7/8` unsaturated Earth** (`7/9` all Earth; `p_perm = 0.0042–0.0211`), **`0/14` abiotic** (`0/7` Venus, `0/7` Moon); **`AUROC = 1.0000`** unsaturated (`0.9206` all 23).
- **Model B (Global Beer-Lambert RT — Retired):** `3/9` Earth, `2/7` Venus FP, `0/7` Moon, `AUROC = 0.6429`.
- **Consensus (`>= 2/3`):** **`7/8` unsaturated Earth** (`7/9` all Earth), **`0/7` Venus**, **`0/7` Moon**.

### 4. Key Diagnostics & Disclosed Caveats (M1–M3)
- **`3.31 µm` vs `2.32 µm` `CH4`:** `z(CH4_331) = +3.44` to `+5.59` on `8/8` unsaturated Earth cubes, whereas `z(CH4_232) = -3.52` to `-9.48` due to `H2O` (`1.88/2.70 µm`) continuum convexity.
- **1992 Australia (`e2wausie.qub`) VRE:** Localized pixels show `median z_VRE = +2.20`, `p95 = +4.18`, `54.2% > 2σ` (all 6,747 good pixels: `median = +2.18`, `53.6% > 2σ`), diluted to `z_VRE = 0.32` in disk-integrated cloud/ocean averages.
- **SNR Degradation (`2,300` MC trials):** Earth consensus `0.756` (SNR=100), `0.728` (SNR=50), `0.411` (SNR=20); Venus & Moon **`0.000` FPR** across all `1,400` trials (`SNR = 5..100`).
- **Real-Host Planted Injections:** **`3/3` (100%)** unanimous recovery on high-pixel-count unsaturated Moon hosts (`>= 34` pixels).
- **M1–M3 Caveats:** (M1) `6/7` Venus cubes (including `vevft210.qut`, `O2_red = 0`) and `1/9` Earth (`e2wandes.qut`) lacked complete `O2_076` triplet coverage due to NIMS shortwave saturation; `1` Venus (`vevglb04.qut`) + `6` Moon = `7` intact abiotic cubes (`0/7` FP). (M2) Intact abiotic hosts scored `logBF_B <= 0.0` (clamped at `0.00` for 3 Moon cubes). (M3) Model C shares Model A's local matched-filter frontend (`src/models.py:405–422`) while adding independent synthetic-trained L2-logistic weighting and circular-shift wavelength permutation testing.
