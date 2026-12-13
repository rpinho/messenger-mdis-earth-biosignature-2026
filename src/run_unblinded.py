#!/usr/bin/env python3
"""Unblinded evaluation of real NASA PDS MESSENGER MDIS WAC 11-filter stacks.

MUST ONLY BE RUN AFTER FREEZE.md IS COMMITTED TO GIT.
Reads manifest.json, extracts disk-integrated 11-filter reflectance spectra for all
21 real planetary stacks (6 Earth, 6 Venus, 6 Mercury, 3 Moon), scores Models A, B, C
using frozen thresholds, runs calibration-floor sensitivity checks (1.0%, 1.5%, 2.5%),
and saves results/real_targets.json + figures/fig1_messenger_vre.png.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from controls import THRESHOLDS, is_detected
from models import IDX_699, IDX_749, IDX_828, WAVELENGTHS_NM, score_all_models
from pds_io import extract_stack_spectrum


def evaluate_real_targets(
    manifest_path: Path = Path("data/metadata/manifest.json"),
    sigma_cal: float = 0.015,
    n_perm: int = 2000,
    seed: int = 20261213,
) -> Dict:
    t0 = time.time()
    manifest = json.loads(manifest_path.read_text())
    rows: List[Dict] = []

    for idx, st in enumerate(manifest["stacks"]):
        stack_files = {
            flt: Path("data/raw") / st["day_dir"] / fname
            for flt, fname in st["files"].items()
        }
        spec = extract_stack_spectrum(stack_files, sigma_cal=sigma_cal)
        R = np.array(spec["R"], dtype=np.float64)
        sR = np.array(spec["sigma_R"], dtype=np.float64)

        r_nir = 0.5 * (R[IDX_749] + R[IDX_828])
        nir_excess_pct = float((r_nir - R[IDX_699]) / max(R[IDX_699], 1e-6) * 100.0)

        scores = score_all_models(R, sR, n_perm=n_perm, seed=seed + idx)
        det = is_detected(scores)

        row = {
            "stack_id": st["stack_id"],
            "target": st["target"],
            "day_dir": st["day_dir"],
            "sequence_name": st["sequence_name"],
            "start_time": st["start_time"],
            "phase_angle": st["phase_angle"],
            "shape": f"{st['lines']}x{st['line_samples']}",
            "regime": spec["regime"],
            "edge_contact": spec["edge_contact"],
            "median_sky_fraction": spec["median_sky_fraction"],
            "median_core_px": spec["median_core_px"],
            "R": spec["R"],
            "sigma_R": spec["sigma_R"],
            "nir_excess_pct": nir_excess_pct,
            "scores": scores,
            "detected": det,
        }
        rows.append(row)

    # Summarize by target body
    by_target: Dict[str, Dict] = {}
    for tgt in sorted(set(r["target"] for r in rows)):
        sub = [r for r in rows if r["target"] == tgt]
        n = len(sub)
        by_target[tgt] = {
            "n_stacks": n,
            "n_det_a": sum(int(r["detected"]["model_a"]) for r in sub),
            "n_det_b": sum(int(r["detected"]["model_b"]) for r in sub),
            "n_det_c": sum(int(r["detected"]["model_c"]) for r in sub),
            "n_det_2of3": sum(int(r["detected"]["consensus_2of3"]) for r in sub),
            "n_det_3of3": sum(int(r["detected"]["consensus_3of3"]) for r in sub),
            "median_nir_excess_pct": float(np.median([r["nir_excess_pct"] for r in sub])),
            "median_t_a": float(np.median([r["scores"]["model_a"]["t_iut"] for r in sub])),
            "median_t_b": float(np.median([r["scores"]["model_b"]["t_b"] for r in sub])),
            "median_t_c": float(np.median([r["scores"]["model_c"]["t_c"] for r in sub])),
            "median_d_h2o": float(np.median([r["scores"]["model_a"]["d_h2o"] for r in sub])),
            "median_vrei": float(np.median([r["scores"]["model_a"]["vrei"] for r in sub])),
        }

    return {
        "sigma_cal": sigma_cal,
        "n_perm": n_perm,
        "seed": seed,
        "thresholds": THRESHOLDS,
        "elapsed_s": time.time() - t0,
        "n_stacks": len(rows),
        "summary_by_target": by_target,
        "stacks": rows,
    }


def make_figure(real_res: Dict, ctrl_res: Dict, out_path: Path) -> None:
    """Create 3-panel publication figure: spectra, model scores, and cloud/SNR threshold curve."""
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=160)
    colors = {
        "EARTH": "#1b9e77",
        "VENUS": "#d95f02",
        "MERCURY": "#7570b3",
        "MOON": "#666666",
    }

    # Panel A: Disk-integrated 11-filter normalized I/F spectra
    ax = axes[0]
    ax.axvspan(698.8, 748.7, color="#c7e9c0", alpha=0.45, label="VRE step (699→749 nm)")
    ax.axvspan(930.0, 964.0, color="#bdd7e7", alpha=0.45, label="H₂O band (947 nm)")
    for tgt in ("EARTH", "VENUS", "MERCURY", "MOON"):
        sub = [r for r in real_res["stacks"] if r["target"] == tgt]
        if not sub:
            continue
        arr = np.array([r["R"] for r in sub])
        med = np.median(arr, axis=0)
        lo = np.min(arr, axis=0)
        hi = np.max(arr, axis=0)
        ax.fill_between(WAVELENGTHS_NM, lo, hi, color=colors[tgt], alpha=0.14)
        ax.plot(
            WAVELENGTHS_NM,
            med,
            "-o",
            color=colors[tgt],
            lw=2.0,
            ms=4.5,
            label=f"{tgt.title()} (n={len(sub)})",
        )
    ax.set_xlabel("MDIS WAC Filter Wavelength (nm)", fontsize=10)
    ax.set_ylabel("Mean-Normalized Disk-Integrated I/F", fontsize=10)
    ax.set_title("A. Real NASA PDS MDIS WAC 11-Filter Spectra", fontsize=11, fontweight="bold")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, loc="upper left", frameon=True)

    # Panel B: Blind Model A (IUT z) vs Model B (Bayesian ΔBIC) on Real Targets
    ax = axes[1]
    for tgt in ("EARTH", "VENUS", "MERCURY", "MOON"):
        sub = [r for r in real_res["stacks"] if r["target"] == tgt]
        if not sub:
            continue
        xs = [r["scores"]["model_a"]["t_iut"] for r in sub]
        ys = [np.clip(r["scores"]["model_b"]["t_b"], -10, 80) for r in sub]
        ax.scatter(
            xs,
            ys,
            s=75,
            color=colors[tgt],
            edgecolor="black",
            linewidth=0.7,
            alpha=0.9,
            label=f"{tgt.title()} (n={len(sub)})",
            zorder=4,
        )
    ax.axvline(THRESHOLDS["model_a_t_iut"], color="#333333", ls="--", lw=1.2, label="Frozen Model A thresh (2.5)")
    ax.axhline(THRESHOLDS["model_b_t_b"], color="#888888", ls=":", lw=1.2, label="Frozen Model B thresh (6.0)")
    ax.set_xlabel("Model A IUT Score  $T_A = \\min(z_{\\mathrm{VREI}}, z_{\\Delta S}, z_{\\mathrm{H_2O}})$", fontsize=9.5)
    ax.set_ylabel("Model B Bayesian IUT  $T_B$ ($\\Delta\\mathrm{BIC}$, clipped at 80)", fontsize=9.5)
    ax.set_title("B. Blind Biosignature Separation (Real Flybys)", fontsize=11, fontweight="bold")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, loc="upper left", frameon=True)

    # Panel C: Cloud-Fraction & Planted-NIR-Excess Detection Threshold Curve (SNR=66.7)
    ax = axes[2]
    cc = ctrl_res["cloud_degradation_curve"]
    fc = [r["cloud_fraction"] * 100.0 for r in cc]
    ax.plot(fc, [r["tpr"]["model_a"] * 100 for r in cc], "-o", color="#1b9e77", lw=2.0, label="Model A (VRE+H₂O IUT)")
    ax.plot(fc, [r["tpr"]["model_b"] * 100 for r in cc], "-s", color="#386cb0", lw=2.0, label="Model B (Bayesian Mixing)")
    ax.plot(fc, [r["tpr"]["consensus_2of3"] * 100 for r in cc], "--^", color="#000000", lw=2.0, label="Consensus (2-of-3)")
    ax.axhline(50.0, color="#999999", ls=":", lw=1.0)
    ax.axhline(90.0, color="#999999", ls=":", lw=1.0)
    ax.set_xlabel("Cloud Cover Fraction (%)  [SNR = 66.7 / 1.5% cal floor]", fontsize=9.5)
    ax.set_ylabel("Biosignature Recovery Rate (%)", fontsize=10)
    ax.set_title("C. Cloud-Fraction Degradation Curve (5,006 Controls)", fontsize=11, fontweight="bold")
    ax.set_ylim(-3, 105)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.5, loc="lower left", frameon=True)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def main() -> None:
    print("Running UNBLINDED analysis on 21 real NASA PDS MESSENGER MDIS WAC stacks...")
    primary = evaluate_real_targets(sigma_cal=0.015, n_perm=2000, seed=20261213)

    # Sensitivity checks at 1.0% and 2.5% calibration uncertainty floor (for GRIEF.md)
    sens_10 = evaluate_real_targets(sigma_cal=0.010, n_perm=1000, seed=20261213)
    sens_25 = evaluate_real_targets(sigma_cal=0.025, n_perm=1000, seed=20261213)

    bundle = {
        "primary_sigma_cal_015": primary,
        "sensitivity_sigma_cal_010": {
            "sigma_cal": 0.010,
            "summary_by_target": sens_10["summary_by_target"],
            "per_stack_scores": [
                {
                    "stack_id": r["stack_id"],
                    "target": r["target"],
                    "t_a": r["scores"]["model_a"]["t_iut"],
                    "t_b": r["scores"]["model_b"]["t_b"],
                    "t_c": r["scores"]["model_c"]["t_c"],
                    "detected": r["detected"],
                }
                for r in sens_10["stacks"]
            ],
        },
        "sensitivity_sigma_cal_025": {
            "sigma_cal": 0.025,
            "summary_by_target": sens_25["summary_by_target"],
            "per_stack_scores": [
                {
                    "stack_id": r["stack_id"],
                    "target": r["target"],
                    "t_a": r["scores"]["model_a"]["t_iut"],
                    "t_b": r["scores"]["model_b"]["t_b"],
                    "t_c": r["scores"]["model_c"]["t_c"],
                    "detected": r["detected"],
                }
                for r in sens_25["stacks"]
            ],
        },
    }

    out_path = Path("results/real_targets.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(bundle, indent=2))

    ctrl_res = json.loads(Path("results/synthetic_controls.json").read_text())
    make_figure(primary, ctrl_res, Path("figures/fig1_messenger_vre.png"))

    print("\n=== UNBLINDED SUMMARY BY TARGET (sigma_cal = 1.5%) ===")
    for tgt, s in primary["summary_by_target"].items():
        print(
            f"  {tgt:8s} (n={s['n_stacks']}): "
            f"Det A={s['n_det_a']}/{s['n_stacks']} "
            f"B={s['n_det_b']}/{s['n_stacks']} "
            f"C={s['n_det_c']}/{s['n_stacks']} "
            f"2of3={s['n_det_2of3']}/{s['n_stacks']} | "
            f"med NIR_ex={s['median_nir_excess_pct']:+5.2f}% "
            f"med H2O={s['median_d_h2o']:+.3f} "
            f"med(T_A,T_B,T_C)=({s['median_t_a']:.2f}, {s['median_t_b']:.2f}, {s['median_t_c']:.2f})"
        )

    print("\n=== PER-STACK BREAKDOWN ===")
    for r in primary["stacks"]:
        ma, mb, mc = r["scores"]["model_a"], r["scores"]["model_b"], r["scores"]["model_c"]
        d = r["detected"]
        print(
            f"  {r['stack_id']:24s} {r['target']:7s} phase={str(r['phase_angle'])[:6]:6s} "
            f"reg={r['regime'][:9]:9s} NIR={r['nir_excess_pct']:+5.2f}% "
            f"VREI={ma['vrei']:+.3f} dS={ma['delta_s']:+.3f} H2O={ma['d_h2o']:+.3f} "
            f"T_A={ma['t_iut']:+5.2f} T_B={mb['t_b']:+6.2f} (chi2r={mb['chi2_red_bio']:.1f}) T_C={mc['t_c']:+5.2f} "
            f"-> A={int(d['model_a'])} B={int(d['model_b'])} C={int(d['model_c'])} 2of3={int(d['consensus_2of3'])}"
        )


if __name__ == "__main__":
    main()
