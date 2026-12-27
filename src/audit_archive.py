#!/usr/bin/env python3
"""Read-only forensic audit of legacy PC-1993 exploratory archive (32,768 rows).

Compares all 4 tasks (results_0..3.json) against exact analytic Jacobian curvature
bias and truncated-Gaussian expectations without redistributing raw legacy rows.
In --verify mode (offline clean-clone), verifies saved data/legacy_archive_summary.json
internally against exact analytic expectations from data/mass_scheme_results.json.

License: Apache-2.0 (Copyright 2026 Xiao Huang / xiaohuang-6)
Refuses python3 -O so runtime assertions remain active.
"""
if not __debug__:
    raise RuntimeError("Refusing to run under python3 -O; assertions must remain active.")

import json
import math
import os
import pathlib
import sys

import numpy as np


def build_summary(jobs_dir: pathlib.Path, mass_res: dict) -> dict:
    m, w = 172.5, 80.4
    eb = (m * m - w * w) / (2.0 * m)
    sig = 0.08 * eb
    jac_bias = -(sig**2) / (2.0 * m)
    exact_base = mass_res["toy_wb_exact_integrals"]["baseline_exact_GeV"]

    tasks = []
    total_rows = 0
    total_neg_a = 0
    total_neg_b = 0
    total_ratio_sign_flip = 0
    total_abs_ratio_gt10 = 0
    max_abs_quad_resid = 0.0

    for t in range(4):
        p = jobs_dir / f"results_{t}.json"
        data = json.loads(p.read_text(encoding="utf-8"))
        assert data["pc"] == 1993 and data["task"] == t
        rows = np.asarray(data["rows"], dtype=np.float64)
        assert rows.shape == (8192, 6)
        u, v, a, b, r, se = rows.T
        delta = b - a
        # Leading linear expectation: eb*0.02*(u-0.5) - 0.5*v*(t+1)
        lin = eb * 0.02 * (u - 0.5) - 0.5 * v * (t + 1)
        # Second-order Jacobian curvature expectation
        vard = (eb * (1.0 + 0.02 * (u - 0.5)) * 0.08) ** 2 + ((v * (t + 1)) ** 2) / 12.0
        ed2 = lin**2 + vard
        quad = lin - (ed2 - sig**2) / (2.0 * m)
        qres = delta - quad
        # Check ratio formula consistency b/a
        r_recomp = np.where(np.abs(a) > 1e-12, b / a, 0.0)
        ratio_max_err = float(np.max(np.abs(r - r_recomp)))
        assert ratio_max_err < 1e-7
        neg_a = int(np.sum(a < 0))
        neg_b = int(np.sum(b < 0))
        flip = int(np.sum(r < 0))
        gt10 = int(np.sum(np.abs(r) > 10.0))
        # Exact standard error check of baseline mean = sig / sqrt(131072)
        expected_a_std = sig / math.sqrt(131072.0)
        z_mean = (float(a.mean()) - exact_base) / (expected_a_std / math.sqrt(len(a)))
        assert abs(z_mean) < 4.0, f"Baseline mean z-score anomaly: {z_mean}"

        # Out-of-window acceptance fraction approximation at 3 sigma (y_lo/y_hi vs eb)
        y_lo = ((m - 25.0) ** 2 - w * w) / (2.0 * m)
        y_hi = ((m + 25.0) ** 2 - w * w) / (2.0 * m)
        dmax = float(t + 1)

        total_rows += len(rows)
        total_neg_a += neg_a
        total_neg_b += neg_b
        total_ratio_sign_flip += flip
        total_abs_ratio_gt10 += gt10
        max_abs_quad_resid = max(max_abs_quad_resid, float(np.max(np.abs(qres))))

        tasks.append({
            "task": t,
            "out_of_cone_max_GeV": dmax,
            "rows": int(len(rows)),
            "a_mean_GeV": round(float(a.mean()), 6),
            "a_mean_zscore_vs_exact": round(float(z_mean), 3),
            "a_std_GeV": round(float(a.std(ddof=1)), 6),
            "expected_a_std_GeV": round(expected_a_std, 6),
            "delta_mean_GeV": round(float(delta.mean()), 6),
            "quad_resid_mean_GeV": round(float(qres.mean()), 6),
            "quad_resid_max_abs_GeV": round(float(np.max(np.abs(qres))), 6),
            "neg_baseline_rows": neg_a,
            "neg_variant_rows": neg_b,
            "ratio_min": round(float(r.min()), 4),
            "ratio_max": round(float(r.max()), 4),
            "ratio_neg_rows": flip,
            "ratio_abs_gt10_rows": gt10,
            "ratio_formula_max_err": float(f"{ratio_max_err:.3e}"),
            "se_median_GeV": float(f"{float(np.median(se)):.5e}"),
            "y_window_GeV": [round(y_lo, 4), round(y_hi, 4)],
        })

    return {
        "source": "jobs/PC-1993/solve.cpp + results_0..3.json (audited read-only, not redistributed)",
        "total_rows": total_rows,
        "eb_rest_frame_GeV": round(eb, 6),
        "sigma_eb_GeV": round(sig, 6),
        "leading_jacobian_bias_GeV": round(jac_bias, 6),
        "exact_truncated_gaussian_baseline_GeV": round(exact_base, 6),
        "total_neg_baseline_rows": total_neg_a,
        "total_neg_variant_rows": total_neg_b,
        "total_ratio_sign_flip_rows": total_ratio_sign_flip,
        "total_abs_ratio_gt10_rows": total_abs_ratio_gt10,
        "max_abs_quad_resid_GeV": round(max_abs_quad_resid, 6),
        "defects_identified": [
            "Zero QCD mass schemes (no MSR/MSbar/1S/PS, no alpha_s running, no renormalon, no CR, no Gamma_t, no shower cutoff Q_0).",
            "Baseline mean biased negative (~ -0.0846 GeV) by nonlinear Wb Jacobian curvature -sigma_Eb^2 / (2 m_t) despite zero input bias.",
            "Out-of-window events (|r - m| >= 25 GeV) filled with 0 instead of excluded, distorting raw mean shift relative to conditional mean.",
            f"Ratio column b/a is numerically unstable and sign-flips across {total_ratio_sign_flip} rows because baseline a < 0 on all {total_neg_a} rows.",
            "Standard error uses population denominator 1/N instead of sample denominator 1/(N-1) (negligible 3.8e-6 relative bias at N=131,072).",
        ],
        "tasks": tasks,
    }


def verify_summary(summary_path: pathlib.Path, mass_res: dict) -> None:
    s = json.loads(summary_path.read_text(encoding="utf-8"))
    assert s["total_rows"] == 32768
    assert s["total_neg_baseline_rows"] == 32768
    assert len(s["tasks"]) == 4
    exact_base = mass_res["toy_wb_exact_integrals"]["baseline_exact_GeV"]
    assert abs(s["exact_truncated_gaussian_baseline_GeV"] - round(exact_base, 6)) < 1e-6
    for row in s["tasks"]:
        assert abs(row["a_mean_zscore_vs_exact"]) < 4.0
        assert abs(row["a_mean_GeV"] - exact_base) < 0.001
        assert row["ratio_formula_max_err"] < 1e-7
    print(
        f"ARCHIVE_AUDIT_OK rows={s['total_rows']} neg_base={s['total_neg_baseline_rows']} "
        f"jac_bias={s['leading_jacobian_bias_GeV']:.6f}GeV "
        f"ratio_flips={s['total_ratio_sign_flip_rows']} abs_gt10={s['total_abs_ratio_gt10_rows']} "
        f"max_qres={s['max_abs_quad_resid_GeV']:.5f}GeV"
    )


def main() -> None:
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    out_path = repo_root / "data" / "legacy_archive_summary.json"
    mass_res = json.loads((repo_root / "data" / "mass_scheme_results.json").read_text(encoding="utf-8"))

    if "--build-summary" in sys.argv:
        jobs_dir_env = os.environ.get("PC1993_JOBS_DIR")
        if not jobs_dir_env:
            raise RuntimeError("PC1993_JOBS_DIR must be set when using --build-summary")
        summary = build_summary(pathlib.Path(jobs_dir_env), mass_res)
        out_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"WROTE {out_path.name} rows={summary['total_rows']} ratio_flips={summary['total_ratio_sign_flip_rows']}")
    elif "--verify" in sys.argv:
        verify_summary(out_path, mass_res)
        jobs_dir_env = os.environ.get("PC1993_JOBS_DIR")
        if jobs_dir_env and pathlib.Path(jobs_dir_env).exists():
            rebuilt = build_summary(pathlib.Path(jobs_dir_env), mass_res)
            saved = json.loads(out_path.read_text(encoding="utf-8"))
            assert rebuilt == saved, "Live legacy archive audit mismatch"
    else:
        verify_summary(out_path, mass_res)


if __name__ == "__main__":
    main()
