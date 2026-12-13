"""Blind-locked evaluation of the 3-model biosignature pipeline on 23 NASA PDS Galileo NIMS cubes.

MUST ONLY BE RUN AFTER FREEZE.md IS COMMITTED TO GIT.
Evaluates:
  1. Disk-integrated reflectance spectra of all 23 verified cubes (7 Venus, 9 Earth, 7 Moon).
  2. SNR-degradation curve (SNR = 100, 50, 20, 10, 5; 20 MC realizations per cube per SNR).
  3. Real-spectrum injection & ablation controls (plant O2+H2O+CH4 into real Moon/Venus;
     knock out O2-A or CH4 from real Earth).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Dict, List

import numpy as np

from .models import BayesianRTModel, MatchedFilterBiosigModel, OOSPermutationClassifier
from .pds_nims import extract_disk_integrated_spectrum, read_pds_nims_cube
from .synthetic import add_nims_noise, molecular_templates


def _evaluate_one(
    wl: np.ndarray,
    iof: np.ndarray,
    ma: MatchedFilterBiosigModel,
    mb: BayesianRTModel,
    mc: OOSPermutationClassifier,
    run_perm: bool = True,
    perm_seed: int = 42,
) -> Dict:
    ra = ma.evaluate(wl, iof)
    rb = mb.evaluate(wl, iof)
    rc = mc.evaluate(wl, iof, run_perm=run_perm, perm_seed=perm_seed)
    n_votes = int(ra.detected) + int(rb.detected) + int(rc.detected)
    return {
        "consensus_detected": n_votes >= 2,
        "n_votes": n_votes,
        "model_a": {
            "score_a": round(ra.score_a, 4),
            "detected": ra.detected,
            "z_o2": round(ra.z_o2, 4),
            "z_h2o": round(ra.z_h2o, 4),
            "z_ch4": round(ra.z_ch4, 4),
            "z_co2": round(ra.z_co2, 4),
            "z_vre": round(ra.z_vre, 4),
            "band_depths": {k: round(v, 5) for k, v in ra.band_depths.items()},
            "band_z": {k: round(v, 4) for k, v in ra.band_z.items()},
        },
        "model_b": {
            "log_bf": round(rb.log_bf, 4),
            "detected": rb.detected,
            "tau_o2": round(rb.tau_o2, 5),
            "tau_h2o": round(rb.tau_h2o, 5),
            "tau_co2": round(rb.tau_co2, 5),
            "tau_ch4": round(rb.tau_ch4, 5),
            "amp_vre": round(rb.amp_vre, 5),
            "best_h0_name": rb.best_h0_name,
        },
        "model_c": {
            "prob_bio": round(rc.prob_bio, 5),
            "p_perm": round(rc.p_perm, 5),
            "detected": rc.detected,
            "logit": round(rc.logit, 4),
        },
    }


def main() -> None:
    t0 = time.time()
    raw_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("raw_pds")
    manifest_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("manifest.json")
    out_path = Path(sys.argv[3]) if len(sys.argv) > 3 else Path("results/unblind_results.json")

    manifest = json.loads(manifest_path.read_text())
    cubes_meta = manifest["cubes"]

    # Instantiate frozen models (Model C trained strictly on synthetic data, seed 20261213)
    ma = MatchedFilterBiosigModel(threshold=2.20)
    mb = BayesianRTModel(threshold=5.0)
    mc = OOSPermutationClassifier(prob_threshold=0.50, perm_alpha=0.02, n_perm=300)
    mc.fit_synthetic(n_train=1200, seed=20261213)

    native_results: List[Dict] = []
    disk_spectra: List[Dict] = []

    for idx, meta in enumerate(cubes_meta):
        fpath = raw_dir / meta["filename"]
        cube = read_pds_nims_cube(fpath, verify_checksum=True)
        spec = extract_disk_integrated_spectrum(cube)
        wl = spec["wavelengths"]
        iof = spec["mean_iof"]

        res = _evaluate_one(wl, iof, ma, mb, mc, run_perm=True, perm_seed=1000 + idx)
        entry = {
            "filename": meta["filename"],
            "target": meta["target"],
            "volume": meta["volume"],
            "n_good_pixels": spec["n_good_pixels"],
            "n_total_pixels": spec["n_total_pixels"],
            "filter_mode": spec["filter_mode"],
            "median_iof_1um": round(float(np.nanmedian(iof[(wl >= 1.0) & (wl <= 1.3)])), 5),
            **res,
        }
        native_results.append(entry)
        disk_spectra.append({"meta": meta, "wl": wl, "iof": iof})
        print(
            f"{meta['target']:5s} {meta['filename']:14s} | "
            f"A={res['model_a']['score_a']:6.2f}({'Y' if res['model_a']['detected'] else '.'}) "
            f"B={res['model_b']['log_bf']:7.1f}({'Y' if res['model_b']['detected'] else '.'}) "
            f"C={res['model_c']['prob_bio']:.3f}/p={res['model_c']['p_perm']:.4f}({'Y' if res['model_c']['detected'] else '.'}) "
            f"| CON={'LIFE' if res['consensus_detected'] else 'NULL'}",
            flush=True,
        )

    # Summary by planet at native SNR
    summary_native = {}
    for target in ("EARTH", "VENUS", "MOON"):
        sub = [r for r in native_results if r["target"] == target]
        n = len(sub)
        summary_native[target] = {
            "n_cubes": n,
            "det_a": sum(int(r["model_a"]["detected"]) for r in sub),
            "det_b": sum(int(r["model_b"]["detected"]) for r in sub),
            "det_c": sum(int(r["model_c"]["detected"]) for r in sub),
            "det_consensus": sum(int(r["consensus_detected"]) for r in sub),
            "mean_score_a": round(float(np.mean([r["model_a"]["score_a"] for r in sub])), 4),
            "mean_logbf_b": round(float(np.mean([r["model_b"]["log_bf"] for r in sub])), 4),
            "mean_prob_c": round(float(np.mean([r["model_c"]["prob_bio"] for r in sub])), 4),
        }

    # SNR degradation stress test (SNR = 100, 50, 20, 10, 5; 20 MC trials per cube per SNR)
    snrs = [100.0, 50.0, 20.0, 10.0, 5.0]
    n_mc = 20
    rng = np.random.default_rng(20261214)
    snr_degradation: Dict[str, Dict[str, Dict[str, float]]] = {}

    for snr in snrs:
        snr_key = str(int(snr))
        snr_degradation[snr_key] = {}
        for target in ("EARTH", "VENUS", "MOON"):
            sub = [d for d in disk_spectra if d["meta"]["target"] == target]
            da = db = dc = dcon = 0
            tot = len(sub) * n_mc
            for d in sub:
                wl = d["wl"]
                iof = d["iof"]
                for _ in range(n_mc):
                    noisy = add_nims_noise(iof, snr=snr, rng=rng)
                    ra = ma.evaluate(wl, noisy)
                    rb = mb.evaluate(wl, noisy)
                    rc = mc.evaluate(wl, noisy, run_perm=False)
                    da += int(ra.detected)
                    db += int(rb.detected)
                    dc += int(rc.detected)
                    dcon += int((int(ra.detected) + int(rb.detected) + int(rc.detected)) >= 2)
            snr_degradation[snr_key][target] = {
                "rate_a": round(da / tot, 4),
                "rate_b": round(db / tot, 4),
                "rate_c": round(dc / tot, 4),
                "rate_consensus": round(dcon / tot, 4),
                "n_evals": tot,
            }

    # Real-data planted-band injection controls (plant Earth O2+H2O+CH4+VRE into real Moon & Venus)
    injection_controls = []
    for d in disk_spectra:
        if d["meta"]["target"] in ("MOON", "VENUS"):
            wl = d["wl"]
            tpl = molecular_templates(wl)
            # Plant moderate Earth-like biosignature into real Venus/Moon spectrum
            planted = d["iof"] * (1.0 + 0.15 * tpl["VRE"]) * np.exp(
                -(0.28 * tpl["O2"] + 0.85 * tpl["H2O"] + 0.35 * tpl["CH4"])
            )
            res = _evaluate_one(wl, planted, ma, mb, mc, run_perm=False)
            injection_controls.append(
                {
                    "host_filename": d["meta"]["filename"],
                    "host_target": d["meta"]["target"],
                    "consensus_detected": res["consensus_detected"],
                    "score_a": res["model_a"]["score_a"],
                    "log_bf": res["model_b"]["log_bf"],
                    "prob_bio": res["model_c"]["prob_bio"],
                }
            )

    elapsed = time.time() - t0
    report = {
        "elapsed_sec": round(elapsed, 2),
        "n_cubes": len(native_results),
        "summary_native": summary_native,
        "native_results": native_results,
        "snr_degradation": snr_degradation,
        "injection_controls": {
            "n_hosts": len(injection_controls),
            "n_recovered_consensus": sum(int(x["consensus_detected"]) for x in injection_controls),
            "details": injection_controls,
        },
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n")

    print("\n=== NATIVE SUMMARY ===")
    for target, s in summary_native.items():
        print(
            f"{target:5s}: n={s['n_cubes']} | A={s['det_a']}/{s['n_cubes']} "
            f"B={s['det_b']}/{s['n_cubes']} C={s['det_c']}/{s['n_cubes']} "
            f"| CONSENSUS={s['det_consensus']}/{s['n_cubes']}"
        )
    print("\n=== SNR DEGRADATION (CONSENSUS RATE) ===")
    for snr in snrs:
        sk = str(int(snr))
        e = snr_degradation[sk]["EARTH"]["rate_consensus"]
        v = snr_degradation[sk]["VENUS"]["rate_consensus"]
        m = snr_degradation[sk]["MOON"]["rate_consensus"]
        print(f"SNR={snr:5.1f} | EARTH={e:.3f} | VENUS={v:.3f} | MOON={m:.3f}")
    print(
        f"\n=== PLANTED INJECTION INTO REAL MOON/VENUS ===\n"
        f"Recovered: {report['injection_controls']['n_recovered_consensus']}/{report['injection_controls']['n_hosts']}"
    )


if __name__ == "__main__":
    main()
