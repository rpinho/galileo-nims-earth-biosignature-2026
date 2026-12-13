"""Run >= 4,500 synthetic abiotic-null & planted-biosignature trials BEFORE unblinding.

Validates Model A (MatchedFilterBiosigModel), Model B (BayesianRTModel), and
Model C (OOSPermutationClassifier) on strictly out-of-sample synthetic NIMS spectra
across 6 abiotic null archetypes, 3 biotic archetypes, and 5 SNR levels (5..100).
"""
from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from .models import BayesianRTModel, MatchedFilterBiosigModel, OOSPermutationClassifier
from .synthetic import (
    ABIOTIC_ARCHETYPES,
    BIOTIC_ARCHETYPES,
    default_nims_wavelength_grid,
    generate_synthetic_spectrum,
)


def _eval_batch(args: Tuple[str, float, int, int, dict]) -> Dict:
    arch, snr, n_trials, seed, model_c_state = args
    rng = np.random.default_rng(seed)
    wl = default_nims_wavelength_grid()

    ma = MatchedFilterBiosigModel()
    mb = BayesianRTModel()
    mc = OOSPermutationClassifier()
    mc.mean_ = model_c_state["mean"]
    mc.std_ = model_c_state["std"]
    mc.weights_ = model_c_state["weights"]
    mc.bias_ = model_c_state["bias"]

    scores_a: List[float] = []
    scores_b: List[float] = []
    scores_c: List[float] = []
    det_a = 0
    det_b = 0
    det_c = 0
    det_consensus = 0

    for _ in range(n_trials):
        s = generate_synthetic_spectrum(wl, arch, snr, rng)
        ra = ma.evaluate(s.wavelengths, s.iof)
        rb = mb.evaluate(s.wavelengths, s.iof)
        rc = mc.evaluate(s.wavelengths, s.iof, run_perm=False)

        scores_a.append(ra.score_a)
        scores_b.append(rb.log_bf)
        scores_c.append(rc.prob_bio)

        det_a += int(ra.detected)
        det_b += int(rb.detected)
        det_c += int(rc.detected)
        # Consensus rule: >= 2 of 3 independent models detect
        det_consensus += int((int(ra.detected) + int(rb.detected) + int(rc.detected)) >= 2)

    return {
        "archetype": arch,
        "label_bio": 1 if arch in BIOTIC_ARCHETYPES else 0,
        "snr": snr,
        "n_trials": n_trials,
        "rate_a": det_a / n_trials,
        "rate_b": det_b / n_trials,
        "rate_c": det_c / n_trials,
        "rate_consensus": det_consensus / n_trials,
        "mean_score_a": float(np.mean(scores_a)),
        "mean_logbf_b": float(np.mean(scores_b)),
        "mean_prob_c": float(np.mean(scores_c)),
        "p95_score_a": float(np.percentile(scores_a, 95)),
        "p95_logbf_b": float(np.percentile(scores_b, 95)),
        "p95_prob_c": float(np.percentile(scores_c, 95)),
        "scores_a": scores_a,
        "scores_b": scores_b,
        "scores_c": scores_c,
    }


def _auroc(y_true: np.ndarray, y_score: np.ndarray) -> float:
    pos = y_score[y_true == 1]
    neg = y_score[y_true == 0]
    if len(pos) == 0 or len(neg) == 0:
        return 0.5
    # Exact Mann-Whitney U
    diff = pos[:, None] - neg[None, :]
    return float(np.mean((diff > 0) + 0.5 * (diff == 0)))


def main() -> None:
    t0 = time.time()
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("synthetic_null_report.json")
    n_per_cell = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    snrs = [5.0, 10.0, 20.0, 50.0, 100.0]

    # Train Model C strictly on synthetic training set (seed 20261213)
    mc = OOSPermutationClassifier()
    mc.fit_synthetic(n_train=1200, seed=20261213)
    mc_state = {
        "mean": mc.mean_,
        "std": mc.std_,
        "weights": mc.weights_,
        "bias": mc.bias_,
    }

    # Build 45 cells (9 archetypes x 5 SNRs) with strictly disjoint test seeds (900000+)
    all_archs = list(ABIOTIC_ARCHETYPES) + list(BIOTIC_ARCHETYPES)
    tasks = []
    idx = 0
    for arch in all_archs:
        for snr in snrs:
            tasks.append((arch, snr, n_per_cell, 900000 + idx * 101, mc_state))
            idx += 1

    # Respect machine resources: max 3 workers
    with ProcessPoolExecutor(max_workers=3) as ex:
        results = list(ex.map(_eval_batch, tasks))

    total_trials = sum(r["n_trials"] for r in results)
    elapsed = time.time() - t0

    # Aggregate summary by SNR
    summary_by_snr = {}
    for snr in snrs:
        cells = [r for r in results if r["snr"] == snr]
        y_true = np.concatenate([np.full(c["n_trials"], c["label_bio"]) for c in cells])
        sa = np.concatenate([c["scores_a"] for c in cells])
        sb = np.concatenate([c["scores_b"] for c in cells])
        sc = np.concatenate([c["scores_c"] for c in cells])

        abio = [c for c in cells if c["label_bio"] == 0]
        bio = [c for c in cells if c["label_bio"] == 1]

        summary_by_snr[str(int(snr))] = {
            "fpr_a": float(np.mean([c["rate_a"] for c in abio])),
            "fpr_b": float(np.mean([c["rate_b"] for c in abio])),
            "fpr_c": float(np.mean([c["rate_c"] for c in abio])),
            "fpr_consensus": float(np.mean([c["rate_consensus"] for c in abio])),
            "tpr_a": float(np.mean([c["rate_a"] for c in bio])),
            "tpr_b": float(np.mean([c["rate_b"] for c in bio])),
            "tpr_c": float(np.mean([c["rate_c"] for c in bio])),
            "tpr_consensus": float(np.mean([c["rate_consensus"] for c in bio])),
            "auroc_a": _auroc(y_true, sa),
            "auroc_b": _auroc(y_true, sb),
            "auroc_c": _auroc(y_true, sc),
        }

    # Strip raw per-trial score arrays before writing JSON
    clean_cells = []
    for r in results:
        c = {k: v for k, v in r.items() if k not in ("scores_a", "scores_b", "scores_c")}
        clean_cells.append(c)

    report = {
        "total_trials": total_trials,
        "elapsed_sec": round(elapsed, 2),
        "summary_by_snr": summary_by_snr,
        "cells": clean_cells,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n")

    print(f"Completed {total_trials} synthetic null + injection trials in {elapsed:.1f}s")
    print("SNR | FPR_A  FPR_B  FPR_C  FPR_Con | TPR_A  TPR_B  TPR_C  TPR_Con | AUC_A  AUC_B  AUC_C")
    for snr in snrs:
        s = summary_by_snr[str(int(snr))]
        print(
            f"{int(snr):3d} | {s['fpr_a']:.4f} {s['fpr_b']:.4f} {s['fpr_c']:.4f}  {s['fpr_consensus']:.4f} | "
            f"{s['tpr_a']:.4f} {s['tpr_b']:.4f} {s['tpr_c']:.4f}  {s['tpr_consensus']:.4f} | "
            f"{s['auroc_a']:.4f} {s['auroc_b']:.4f} {s['auroc_c']:.4f}"
        )


if __name__ == "__main__":
    main()
