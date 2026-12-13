# ASSUMPTIONS.md — Explicit Physical, Instrumental & Statistical Audit

Every implicit assumption in the blind Galileo NIMS (`0.7–5.2 µm`) exoplanet biosignature pipeline is listed below, together with its mathematical/physical justification or a concrete counterexample/failure mode and the exact guardrail enforcing it.

---

### A1. Dayside Reflected Sunlight Dominance (`0.708–3.52 µm`) vs Thermal Emission
- **Assumption:** In `0.708–3.52 µm`, dayside Galileo NIMS spectra are dominated by reflected sunlight (`I/F = π I / F_sun`), so `CH4` (`3.31 µm`) appears in absorption rather than thermal emission.
- **Physical Proof:** For Earth at `T = 288 K`, Planck radiance at `3.31 µm` is `B_λ(3.31 µm, 288 K) ≈ 1.1 µW cm⁻² sr⁻¹ µm⁻¹`. Dayside reflected sunlight (`F_sun ≈ 1800 µW cm⁻² µm⁻¹`, `I/F ≈ 0.08`) gives `I_refl ≈ 46 µW cm⁻² sr⁻¹ µm⁻¹` (~40× larger than thermal emission).
- **Counterexample:** On the **nightside**, at grazing terminator incidence (`inc > 85°`), or at `λ > 3.8 µm` (e.g. `4.3 µm CO2` / `4.8 µm`), thermal emission dominates and inverts or masks reflected-light band depths.
- **Guardrail:** Blind metadata selection restricts strictly to dayside illuminated cubes (`INCIDENCE_ANGLE < 80°`), pixel extraction masks dark/space pixels (`median I/F(1.0–1.3 µm) > 0.02`), and Model B caps its wavelength domain at `3.52 µm`.

### A2. Galileo NIMS Spectral Resolution (`FWHM ≈ 0.0125–0.025 µm`) Resolves `O2-A` (`0.762 µm`)
- **Assumption:** Galileo NIMS `LONG_MAP` mode (408 bands, `Δλ ≈ 0.0065 µm` in Silicon Detector 1) resolves the `0.762 µm O2-A` band (`0.758–0.770 µm`) sufficiently to separate oxygenated atmospheres from anoxic worlds.
- **Numerical Proof:** Convolving a saturated terrestrial `O2-A` band (width `~0.012 µm`) with NIMS's `0.0125 µm` FWHM slit dilutes apparent core depth to `~15–35%` across 3–4 channels — yielding `> 10σ` at `SNR = 100` and `~2–4σ` at `SNR = 20`.
- **Counterexample:** In `SHORT_MAP` (102-band) mode (`Δλ ≈ 0.026 µm`), `O2-A` falls inside a single channel and can be washed out or confused with single-channel noise.
- **Guardrail:** Blind selection restricts strictly to 408-band `LONG_MAP` cubes across all three bodies (Earth, Venus, Moon).

### A3. Curvature-Corrected Vegetation Red-Edge (`VRE`) Cancels Linear Mineral Red Slopes
- **Assumption:** Defining the VRE statistic as `Δs = slope(0.706–0.748 µm) - slope(0.782–0.842 µm)` cancels out space-weathered lunar regolith and linear mineral red slopes while preserving the sharp chlorophyll step-knee.
- **Mathematical Proof:** For any linear reflectance continuum `R(λ) = a + b λ`, both segments have identical normalized slope `s1 = s2 = b / R_ref`, so `Δs ≡ 0` identically. Enforced permanently by `tests/test_pipeline.py::test_vre_invariant_to_linear_mineral_red_slope`.
- **Counterexample:** A nonlinear concave-down mineral absorption edge (e.g., Martian ferric iron-oxide / hematite knee near `0.75 µm`) can produce a modest positive `Δs > 0`.
- **Guardrail:** VRE can **never** trigger a life detection alone in Model A, Model B, or Model C; it acts only as a secondary bonus gated on simultaneous atmospheric `O2-A` and `H2O`.

### A4. Conjunctive Redox Disequilibrium (`O2 + CH4` in Wet Atmosphere) Rejects Single-Gas False Positives
- **Assumption:** Requiring coexisting `O2` and `CH4` (or `VRE`) alongside `H2O` rejects abiotic false positives including photolytic `O2`-only worlds, volcanic/Titan `CH4`-only worlds, `CO2`-dominated Venus, and airless silicate Moon.
- **Mathematical Proof:**
  - Model A uses the Intersection-Union Test (IUT) weakest-link statistic `z_iut_atm = min(z_O2, z_H2O, z_CH4)` plus a gated VRE term `0.30 * min(z_O2, z_H2O, z_VRE)` (only if `>= 2.0`). Unlike a naive geometric mean `sqrt(z_O2 * z_CH4)` — which we caught failing on high-SNR single-gas synthetic nulls when `z_O2 = 40` and noise gave `z_CH4 = 0.5` — the IUT `min()` is bounded above by the weakest component, so any single-gas world stays at `~O(1)` noise level regardless of SNR.
  - Model B explicitly evaluates four competing abiotic null models (`H0_bare`, `H0_co2_h2o`, `H0_o2_only`, `H0_ch4_only`) and takes `max(ln Z(H0))`; if `H1` lacks simultaneous `O2`, `H2O`, and `CH4/VRE`, `logBF_B <= 0`.
  - Enforced permanently by `tests/test_pipeline.py::test_single_gas_abiotic_disequilibrium_rejection` and `test_iut_min_rejects_high_snr_single_gas_fluctuation`, and validated across 3,000 synthetic abiotic null trials before unblinding.
- **Counterexample:** On Venus dayside, a weak `CO` band at `2.35 µm` sits inside the `CH4_232` window (`2.265–2.415 µm`). Because Venus lacks `O2-A` and `H2O`, this cannot trigger disequilibrium — AND Model A weights `CH4_331` (0.65) above `CH4_232` (0.35).

### A5. Detector-Boundary Overlaps & Gain Offsets in Galileo NIMS
- **Assumption:** Galileo NIMS has 17 detectors stepped across 24 grating positions (`408` channels) with tiny wavelength overlaps at detector edges (`0.847 µm`, `0.99 µm`, `2.96 µm`). Sorting by `BAND_BIN_CENTER` yields a monotonic grid without placing detector boundaries inside our target band cores (`0.762, 0.942, 1.135, 2.335, 3.315 µm`).
- **Counterexample:** Detector 2 (`0.847–0.986 µm`) meets Detector 3 (`0.999–1.277 µm`) inside the red continuum shoulder of `H2O_094` (`0.985–1.020 µm`). A calibration gain step between Det 2 and Det 3 could bias `H2O_094` slightly, which is why `z_H2O` averages `H2O_094` with `H2O_113` (entirely inside Det 3) and why `pure_noise_continuum` synthetic nulls inject random detector step glitches. We also audit detector-boundary artifacts explicitly in `GRIEF.md`.

### A6. Correlated Channel Residuals & Noise Variance Estimation
- **Assumption:** Adjacent NIMS channels oversample the instrument slit by `~2×`, creating short-range correlated noise. Model B uses local rolling-MAD second differences to estimate per-channel log-reflectance noise `σ_y(λ)`, downweights dark channels (`I/F < 5%` of median) by `3×`, and scales BIC sample size to `N_eff = N / 2`.
- **Counterexample:** Unmodeled broad continuum curvature (e.g., thick H2SO4 clouds on Venus or liquid-water/ice cloud absorption on Earth) can leave correlated residuals larger than channel-to-channel noise, potentially inflating Model B's `χ²` differences. This is why Model B is paired with two genuinely independent models (local continuum-removed Model A and permutation-tested Model C) under a `>= 2 of 3` consensus rule, and why we audit residual structure directly in `GRIEF.md`.

### A7. Strictly Blind Synthetic Training & Zero Data Leakage
- **Assumption:** Model C is trained exclusively on synthetic spectra (seed `20261213`) generated from physics templates before any real NASA PDS spectrum is inspected. All thresholds, band windows, and decision rules are frozen in `FREEZE.md` and committed to git prior to running `src/run_unblind.py`.
