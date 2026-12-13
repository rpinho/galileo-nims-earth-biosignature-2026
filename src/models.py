"""Three independent, strictly blind exoplanet biosignature detection models.

Model A: MatchedFilterBiosigModel
    Continuum-removed local matched-filter band-depth detector for O2-A (0.762 um),
    H2O (0.942, 1.135 um), CO2 (1.58, 2.01 um), CH4 (2.32, 3.315 um), and
    curvature-corrected Vegetation Red-Edge (0.708-0.750 vs 0.785-0.840 um),
    combined via a conjunctive redox-disequilibrium score S_A.

Model B: BayesianRTModel
    Full-spectrum (0.708-3.50 um) weighted Beer-Lambert non-negative radiative-transfer
    spectral unmixing with BIC/Laplace log-Bayes factor logBF_B comparing H1 (simultaneous
    O2 + CH4/VRE biosphere in a wet atmosphere) against the best of four abiotic null
    hypotheses (bare rock, CO2+H2O, abiotic O2-only, abiotic CH4-only).

Model C: OOSPermutationClassifier
    Strictly synthetic-trained L2-regularized logistic classifier on standardized
    continuum-removed spectral features + disequilibrium interactions (P_bio_C),
    paired with a non-parametric circular-shift wavelength permutation test (p_perm_C).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import lsq_linear, minimize

from .synthetic import (
    ABIOTIC_ARCHETYPES,
    BIOTIC_ARCHETYPES,
    default_nims_wavelength_grid,
    generate_synthetic_spectrum,
    molecular_templates,
)


# ---------------------------------------------------------------------------
# Shared pre-registered spectral band windows (micrometers)
# ---------------------------------------------------------------------------
BAND_WINDOWS: Dict[str, Dict[str, Tuple[float, float] | float]] = {
    "O2_076": {
        "blue": (0.732, 0.750),
        "core": (0.754, 0.774),
        "red": (0.780, 0.806),
        "center": 0.7625,
        "sigma": 0.0075,
    },
    "H2O_094": {
        "blue": (0.875, 0.905),
        "core": (0.918, 0.968),
        "red": (0.985, 1.020),
        "center": 0.942,
        "sigma": 0.018,
    },
    "H2O_113": {
        "blue": (1.055, 1.095),
        "core": (1.105, 1.170),
        "red": (1.200, 1.245),
        "center": 1.135,
        "sigma": 0.022,
    },
    "CO2_158": {
        "blue": (1.510, 1.545),
        "core": (1.555, 1.625),
        "red": (1.640, 1.690),
        "center": 1.590,
        "sigma": 0.024,
    },
    "CO2_201": {
        "blue": (1.945, 1.975),
        "core": (1.985, 2.085),
        "red": (2.110, 2.165),
        "center": 2.025,
        "sigma": 0.032,
    },
    "CH4_232": {
        "blue": (2.180, 2.245),
        "core": (2.265, 2.415),
        "red": (2.435, 2.485),
        "center": 2.335,
        "sigma": 0.042,
    },
    "CH4_331": {
        "blue": (3.080, 3.195),
        "core": (3.225, 3.410),
        "red": (3.435, 3.550),
        "center": 3.315,
        "sigma": 0.055,
    },
}


def _valid_slice(wl: np.ndarray, iof: np.ndarray, lo: float, hi: float) -> Tuple[np.ndarray, np.ndarray]:
    m = (wl >= lo) & (wl <= hi) & np.isfinite(iof) & (iof > 0.0)
    return wl[m], iof[m]


def measure_band_matched_filter(
    wl: np.ndarray,
    iof: np.ndarray,
    spec: Dict[str, Tuple[float, float] | float],
) -> Tuple[float, float, float]:
    """Continuum-removed matched-filter band depth (depth, sigma_depth, z_score)."""
    wb, fb = _valid_slice(wl, iof, *spec["blue"])
    wr, fr = _valid_slice(wl, iof, *spec["red"])
    wc, fc = _valid_slice(wl, iof, *spec["core"])

    if len(wb) < 2 or len(wr) < 2 or len(wc) < 2:
        return 0.0, 1.0, 0.0

    # Fit robust linear continuum across blue + red shoulders
    w_cont = np.concatenate([wb, wr])
    f_cont = np.concatenate([fb, fr])
    # Linear fit
    w0 = float(np.mean(w_cont))
    slope, intercept = np.polyfit(w_cont - w0, f_cont, 1)

    cont_shoulders = intercept + slope * (w_cont - w0)
    cont_core = intercept + slope * (wc - w0)

    if np.any(cont_core <= 1e-4) or np.median(cont_shoulders) <= 1e-4:
        return 0.0, 1.0, 0.0

    # Relative absorption in core: a = 1 - f / cont
    a_core = 1.0 - fc / cont_core
    # Empirical fractional noise from continuum shoulder residuals + second-difference floor
    res_cont = 1.0 - f_cont / cont_shoulders
    dof = max(1, len(res_cont) - 2)
    rms_cont = float(np.sqrt(np.sum(res_cont**2) / dof))
    # Also guard against underestimating noise with very few shoulder channels
    sigma_ch = max(rms_cont, 0.004)

    # Matched-filter Gaussian template evaluated on core wavelengths
    center = float(spec["center"])
    sig = float(spec["sigma"])
    t = np.exp(-0.5 * ((wc - center) / sig) ** 2)
    denom = float(np.sum(t**2))
    if denom < 1e-6:
        return 0.0, 1.0, 0.0

    depth = float(np.sum(t * a_core) / denom)
    # Propagate shoulder continuum uncertainty + core noise
    sigma_depth = sigma_ch * np.sqrt(1.0 / denom + 1.0 / len(w_cont))
    z = depth / sigma_depth if sigma_depth > 0 else 0.0
    return depth, float(sigma_depth), float(z)


def measure_vre_step(wl: np.ndarray, iof: np.ndarray) -> Tuple[float, float, float]:
    """Curvature-corrected Vegetation Red-Edge detector.

    Measures slope(0.708-0.748 um) MINUS slope(0.785-0.842 um), normalized by
    mean reflectance at 0.785-0.842 um. Linear mineral red slopes (Moon, Mars)
    cancel out; a sharp chlorophyll step-knee produces a strong positive excess.
    """
    w1, f1 = _valid_slice(wl, iof, 0.706, 0.748)
    w2, f2 = _valid_slice(wl, iof, 0.782, 0.842)
    if len(w1) < 3 or len(w2) < 4:
        return 0.0, 1.0, 0.0

    ref = float(np.median(f2))
    if ref <= 1e-4:
        return 0.0, 1.0, 0.0

    y1 = f1 / ref
    y2 = f2 / ref
    s1, b1 = np.polyfit(w1 - w1.mean(), y1, 1)
    s2, b2 = np.polyfit(w2 - w2.mean(), y2, 1)

    # Residual noise in each segment
    r1 = y1 - (b1 + s1 * (w1 - w1.mean()))
    r2 = y2 - (b2 + s2 * (w2 - w2.mean()))
    sig1 = max(float(np.sqrt(np.sum(r1**2) / max(1, len(w1) - 2))), 0.005)
    sig2 = max(float(np.sqrt(np.sum(r2**2) / max(1, len(w2) - 2))), 0.005)

    var_s1 = sig1**2 / max(float(np.sum((w1 - w1.mean()) ** 2)), 1e-8)
    var_s2 = sig2**2 / max(float(np.sum((w2 - w2.mean()) ** 2)), 1e-8)

    # Convert excess slope (per um) to step amplitude over 0.04 um
    delta_slope = float(s1 - s2)
    step_amp = 0.04 * delta_slope
    sigma_step = 0.04 * float(np.sqrt(var_s1 + var_s2))
    z = step_amp / sigma_step if sigma_step > 0 else 0.0
    return step_amp, sigma_step, float(z)


# ---------------------------------------------------------------------------
# Model A: Matched-Filter Continuum-Removed Band-Depth Detector
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ModelAResult:
    score_a: float
    detected: bool
    band_depths: Dict[str, float]
    band_z: Dict[str, float]
    z_o2: float
    z_h2o: float
    z_ch4: float
    z_co2: float
    z_vre: float


class MatchedFilterBiosigModel:
    """Model A: Local matched-filter band-depth & IUT redox disequilibrium detector."""

    def __init__(self, threshold: float = 2.20) -> None:
        self.threshold = threshold

    def evaluate(self, wl: np.ndarray, iof: np.ndarray) -> ModelAResult:
        depths: Dict[str, float] = {}
        zscores: Dict[str, float] = {}

        for name, spec in BAND_WINDOWS.items():
            d, _sd, z = measure_band_matched_filter(wl, iof, spec)
            depths[name] = d
            zscores[name] = z

        vre_amp, _sv, z_vre = measure_vre_step(wl, iof)
        depths["VRE"] = vre_amp
        zscores["VRE"] = z_vre

        z_o2 = max(0.0, zscores["O2_076"])
        z_h2o = max(0.0, 0.5 * (max(0.0, zscores["H2O_094"]) + max(0.0, zscores["H2O_113"])))
        z_co2 = max(0.0, 0.5 * (max(0.0, zscores["CO2_158"]) + max(0.0, zscores["CO2_201"])))
        # Combine CH4 2.32 and 3.31 um (favoring 3.31 um fundamental which is cleaner from Venus CO 2.35)
        z_ch4_232 = max(0.0, zscores["CH4_232"])
        z_ch4_331 = max(0.0, zscores["CH4_331"])
        z_ch4 = 0.35 * z_ch4_232 + 0.65 * z_ch4_331
        z_vre_pos = max(0.0, z_vre)

        # True Intersection-Union Test (IUT) weakest-link conjunction:
        # Requires ALL THREE of O2-A, H2O, and CH4 to be individually significant
        # (prevents high-SNR single-gas worlds from triggering via sqrt(40 * 0.5)).
        z_iut_atm = min(z_o2, z_h2o, z_ch4)
        z_iut_vre = min(z_o2, z_h2o, z_vre_pos)
        vre_bonus = 0.30 * z_iut_vre if z_iut_vre >= 2.0 else 0.0
        score_a = float(z_iut_atm + vre_bonus)

        return ModelAResult(
            score_a=score_a,
            detected=(score_a >= self.threshold),
            band_depths=depths,
            band_z=zscores,
            z_o2=z_o2,
            z_h2o=z_h2o,
            z_ch4=z_ch4,
            z_co2=z_co2,
            z_vre=z_vre_pos,
        )


# ---------------------------------------------------------------------------
# Model B: Bayesian Spectral-Unmixing / Beer-Lambert RT Disequilibrium Model
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ModelBResult:
    log_bf: float
    detected: bool
    tau_o2: float
    tau_h2o: float
    tau_co2: float
    tau_ch4: float
    amp_vre: float
    best_h0_name: str
    chi2_h1: float
    chi2_h0: float


class BayesianRTModel:
    """Model B: Full-spectrum weighted Beer-Lambert RT unmixing & BIC log-Bayes factor."""

    def __init__(self, threshold: float = 5.0, wl_min: float = 0.706, wl_max: float = 3.52) -> None:
        self.threshold = threshold
        self.wl_min = wl_min
        self.wl_max = wl_max

    def _estimate_log_noise(self, y: np.ndarray) -> np.ndarray:
        """Estimate per-channel noise in log-reflectance via robust local second differences."""
        n = len(y)
        d2 = np.zeros(n)
        d2[1:-1] = (y[:-2] - 2.0 * y[1:-1] + y[2:]) / np.sqrt(6.0)
        d2[0] = d2[1]
        d2[-1] = d2[-2]
        # Rolling MAD over 19-channel window to track SNR variation across 0.7-3.5 um
        sig = np.empty(n)
        half = 9
        for i in range(n):
            lo = max(0, i - half)
            hi = min(n, i + half + 1)
            mad = float(np.median(np.abs(d2[lo:hi])))
            sig[i] = max(1.4826 * mad, 0.008)
        return sig

    def _fit_hypothesis(
        self,
        X_free: np.ndarray,
        X_pos: np.ndarray,
        y: np.ndarray,
        w: np.ndarray,
    ) -> Tuple[float, np.ndarray]:
        """Weighted least squares with unconstrained continuum columns and >=0 physical columns."""
        n_free = X_free.shape[1]
        n_pos = X_pos.shape[1]
        if n_pos > 0:
            A = np.hstack([X_free, X_pos])
            lb = np.concatenate([np.full(n_free, -np.inf), np.zeros(n_pos)])
            ub = np.full(n_free + n_pos, np.inf)
        else:
            A = X_free
            lb = np.full(n_free, -np.inf)
            ub = np.full(n_free, np.inf)

        Aw = A * w[:, None]
        yw = y * w
        res = lsq_linear(Aw, yw, bounds=(lb, ub), method="trf", lsmr_tol="auto")
        chi2 = float(np.sum((Aw @ res.x - yw) ** 2))
        return chi2, res.x

    def evaluate(self, wl: np.ndarray, iof: np.ndarray) -> ModelBResult:
        m = (wl >= self.wl_min) & (wl <= self.wl_max) & np.isfinite(iof) & (iof > 1e-4)
        w_sub = wl[m]
        f_sub = iof[m]
        n = len(w_sub)
        if n < 60:
            return ModelBResult(0.0, False, 0.0, 0.0, 0.0, 0.0, 0.0, "insufficient", 0.0, 0.0)

        y = np.log(f_sub)
        sig_y = self._estimate_log_noise(y)
        # Additional guard: downweight very dark channels where I/F < 5% of median
        f_med = float(np.median(f_sub))
        dark_inflate = np.where(f_sub < 0.05 * f_med, 3.0, 1.0)
        weights = 1.0 / (sig_y * dark_inflate)

        # Degree-5 smooth polynomial continuum in scaled wavelength
        u = (w_sub - 2.1) / 1.4
        X_poly = np.column_stack([u**k for k in range(6)])

        tpl = molecular_templates(w_sub)
        # Note sign convention: absorption enters with -tau * template; VRE enters with +amp * template
        col_o2 = -tpl["O2"][:, None]
        col_h2o = -tpl["H2O"][:, None]
        col_co2 = -tpl["CO2"][:, None]
        col_ch4 = -tpl["CH4"][:, None]
        col_vre = +tpl["VRE"][:, None]
        col_pyx = np.column_stack([-tpl["PYX1"], -tpl["PYX2"]])

        # Four competing abiotic null hypotheses (no simultaneous O2 + CH4/VRE!)
        h0_specs = {
            "H0_bare": (col_pyx, 2),
            "H0_co2_h2o": (np.hstack([col_pyx, col_co2, col_h2o]), 4),
            "H0_o2_only": (np.hstack([col_pyx, col_co2, col_h2o, col_o2]), 5),
            "H0_ch4_only": (np.hstack([col_pyx, col_co2, col_h2o, col_ch4]), 5),
        }

        # Effective sample count accounts for NIMS ~2-channel correlation length
        n_eff = max(20.0, n / 2.0)
        ln_n = float(np.log(n_eff))

        best_h0_lnz = -np.inf
        best_h0_name = "H0_bare"
        best_h0_chi2 = np.inf
        for name, (X_pos, k_pos) in h0_specs.items():
            chi2_0, _ = self._fit_hypothesis(X_poly, X_pos, y, weights)
            lnz_0 = -0.5 * chi2_0 - 0.5 * (6 + k_pos) * ln_n
            if lnz_0 > best_h0_lnz:
                best_h0_lnz = lnz_0
                best_h0_name = name
                best_h0_chi2 = chi2_0

        # H1 Biosphere: simultaneous O2 + H2O + CH4 + VRE (with CO2 + pyroxene nuisance)
        X_pos_h1 = np.hstack([col_pyx, col_co2, col_h2o, col_o2, col_ch4, col_vre])
        chi2_h1, params_h1 = self._fit_hypothesis(X_poly, X_pos_h1, y, weights)
        # Extract physical parameters (indices after 6 poly + 2 pyx)
        tau_co2 = float(params_h1[8])
        tau_h2o = float(params_h1[9])
        tau_o2 = float(params_h1[10])
        tau_ch4 = float(params_h1[11])
        amp_vre = float(params_h1[12])

        lnz_h1 = -0.5 * chi2_h1 - 0.5 * (6 + 7) * ln_n
        raw_log_bf = float(lnz_h1 - best_h0_lnz)

        # Hard physical disequilibrium gate: H1 requires O2 > 0.03 AND H2O > 0.08 AND (CH4 > 0.03 or VRE > 0.03)
        if tau_o2 < 0.03 or tau_h2o < 0.08 or (tau_ch4 < 0.03 and amp_vre < 0.03):
            log_bf = min(raw_log_bf, 0.0)
        else:
            log_bf = raw_log_bf

        return ModelBResult(
            log_bf=log_bf,
            detected=(log_bf >= self.threshold),
            tau_o2=tau_o2,
            tau_h2o=tau_h2o,
            tau_co2=tau_co2,
            tau_ch4=tau_ch4,
            amp_vre=amp_vre,
            best_h0_name=best_h0_name,
            chi2_h1=chi2_h1,
            chi2_h0=best_h0_chi2,
        )


# ---------------------------------------------------------------------------
# Model C: Out-of-Sample Synthetic-Trained Classifier + Wavelength Permutation Test
# ---------------------------------------------------------------------------
def extract_feature_vector(wl: np.ndarray, iof: np.ndarray) -> np.ndarray:
    """Extract 11 physics-informed continuum-removed spectral features for Model C."""
    ma = MatchedFilterBiosigModel().evaluate(wl, iof)
    z_o2 = ma.z_o2
    z_h2o_094 = max(0.0, ma.band_z["H2O_094"])
    z_h2o_113 = max(0.0, ma.band_z["H2O_113"])
    z_co2_158 = max(0.0, ma.band_z["CO2_158"])
    z_co2_201 = max(0.0, ma.band_z["CO2_201"])
    z_ch4_232 = max(0.0, ma.band_z["CH4_232"])
    z_ch4_331 = max(0.0, ma.band_z["CH4_331"])
    z_vre = ma.z_vre

    # Nonlinear IUT disequilibrium weakest-link features
    z_h2o = 0.5 * (z_h2o_094 + z_h2o_113)
    z_ch4 = 0.35 * z_ch4_232 + 0.65 * z_ch4_331
    inter_o2_ch4 = min(z_o2, z_ch4)
    inter_o2_h2o = min(z_o2, z_h2o)
    inter_triple = min(z_o2, z_h2o, max(z_ch4, 0.5 * z_vre))

    return np.array(
        [
            z_o2,
            z_h2o_094,
            z_h2o_113,
            z_co2_158,
            z_co2_201,
            z_ch4_232,
            z_ch4_331,
            z_vre,
            inter_o2_ch4,
            inter_o2_h2o,
            inter_triple,
        ],
        dtype=np.float64,
    )


@dataclass(frozen=True)
class ModelCResult:
    prob_bio: float
    p_perm: float
    detected: bool
    logit: float


class OOSPermutationClassifier:
    """Model C: Strictly synthetic-trained L2-logistic classifier + wavelength-shift permutation test."""

    def __init__(
        self,
        prob_threshold: float = 0.50,
        perm_alpha: float = 0.02,
        n_perm: int = 300,
        l2_reg: float = 1.0,
    ) -> None:
        self.prob_threshold = prob_threshold
        self.perm_alpha = perm_alpha
        self.n_perm = n_perm
        self.l2_reg = l2_reg
        self.mean_: Optional[np.ndarray] = None
        self.std_: Optional[np.ndarray] = None
        self.weights_: Optional[np.ndarray] = None
        self.bias_: float = 0.0

    def fit_synthetic(self, n_train: int = 1200, seed: int = 20261213) -> None:
        """Train strictly on synthetic spectra (ZERO real planetary data ever seen)."""
        rng = np.random.default_rng(seed)
        wl = default_nims_wavelength_grid()
        snrs = [8.0, 15.0, 25.0, 50.0, 100.0]

        X_list: List[np.ndarray] = []
        y_list: List[int] = []

        n_abiotic = n_train // 2
        n_biotic = n_train - n_abiotic

        for i in range(n_abiotic):
            arch = ABIOTIC_ARCHETYPES[i % len(ABIOTIC_ARCHETYPES)]
            snr = snrs[i % len(snrs)]
            s = generate_synthetic_spectrum(wl, arch, snr, rng)
            X_list.append(extract_feature_vector(s.wavelengths, s.iof))
            y_list.append(0)

        for i in range(n_biotic):
            arch = BIOTIC_ARCHETYPES[i % len(BIOTIC_ARCHETYPES)]
            snr = snrs[i % len(snrs)]
            s = generate_synthetic_spectrum(wl, arch, snr, rng)
            X_list.append(extract_feature_vector(s.wavelengths, s.iof))
            y_list.append(1)

        X = np.vstack(X_list)
        y = np.asarray(y_list, dtype=np.float64)

        self.mean_ = X.mean(axis=0)
        self.std_ = np.maximum(X.std(axis=0), 1e-6)
        Xs = (X - self.mean_) / self.std_

        # L2-regularized logistic regression via L-BFGS-B
        n_feat = Xs.shape[1]

        def loss_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
            w = theta[:-1]
            b = theta[-1]
            z = np.clip(Xs @ w + b, -30.0, 30.0)
            p = 1.0 / (1.0 + np.exp(-z))
            loss = float(
                -np.mean(y * np.log(np.clip(p, 1e-12, 1.0)) + (1.0 - y) * np.log(np.clip(1.0 - p, 1e-12, 1.0)))
                + 0.5 * (self.l2_reg / len(y)) * float(np.sum(w**2))
            )
            diff = (p - y) / len(y)
            grad_w = Xs.T @ diff + (self.l2_reg / len(y)) * w
            grad_b = float(np.sum(diff))
            return loss, np.append(grad_w, grad_b)

        res = minimize(loss_and_grad, np.zeros(n_feat + 1), jac=True, method="L-BFGS-B")
        self.weights_ = res.x[:-1]
        self.bias_ = float(res.x[-1])

    def predict_proba(self, wl: np.ndarray, iof: np.ndarray) -> Tuple[float, float]:
        assert self.weights_ is not None and self.mean_ is not None and self.std_ is not None
        fv = extract_feature_vector(wl, iof)
        xs = (fv - self.mean_) / self.std_
        logit = float(np.clip(xs @ self.weights_ + self.bias_, -30.0, 30.0))
        prob = float(1.0 / (1.0 + np.exp(-logit)))
        return prob, logit

    def permutation_pvalue(
        self,
        wl: np.ndarray,
        iof: np.ndarray,
        obs_score: float,
        seed: int = 42,
    ) -> float:
        """Non-parametric circular-shift wavelength permutation test on continuum-removed residuals.

        Tests whether the observed biosignature score could arise by chance alignment
        of random/correlated spectral features with the rest wavelengths of O2/H2O/CH4/VRE.
        """
        m = (wl >= 0.706) & (wl <= 3.55) & np.isfinite(iof) & (iof > 1e-4)
        w_sub = wl[m]
        f_sub = iof[m]
        if len(w_sub) < 60:
            return 1.0

        # Remove smooth degree-5 continuum to isolate absorption/edge residuals
        u = (w_sub - 2.1) / 1.4
        coef = np.polyfit(u, np.log(f_sub), 5)
        cont = np.exp(np.polyval(coef, u))
        ratio = f_sub / cont

        rng = np.random.default_rng(seed)
        n = len(ratio)
        # Exclude tiny shifts near 0 (within +/-12 channels) so real bands aren't self-matched
        valid_shifts = np.arange(15, n - 15)
        n_perm = min(self.n_perm, len(valid_shifts))
        shifts = rng.choice(valid_shifts, size=n_perm, replace=False)

        ge_count = 0
        for sh in shifts:
            perm_iof = cont * np.roll(ratio, int(sh))
            p_perm, _ = self.predict_proba(w_sub, perm_iof)
            if p_perm >= obs_score:
                ge_count += 1

        return float((ge_count + 1) / (n_perm + 1))

    def evaluate(self, wl: np.ndarray, iof: np.ndarray, run_perm: bool = True, perm_seed: int = 42) -> ModelCResult:
        prob, logit = self.predict_proba(wl, iof)
        p_perm = self.permutation_pvalue(wl, iof, prob, seed=perm_seed) if run_perm else 1.0
        detected = (prob >= self.prob_threshold) and ((not run_perm) or (p_perm <= self.perm_alpha))
        return ModelCResult(prob_bio=prob, p_perm=p_perm, detected=detected, logit=logit)
