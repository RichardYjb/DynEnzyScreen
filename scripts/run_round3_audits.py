#!/usr/bin/env python3
"""
Standalone Reproducible Round-3 / Round-5 Mechanistic & Resampling Audit Script
===============================================================================
Covers derived verification across all archived local receipts using strictly
relative paths (no machine-specific hardcoded paths):
  1. Exhaustive exact whole-trajectory resampling using exact rationals
     (`fractions.Fraction`, zero float tie-breaking artifacts) reading ALL runs
     directly from archived JSON receipts (no hardcoded zeros).
  2. Cumulative radial-cutoff sensitivity (<=3.80 A, <=4.15 A, <=4.50 A),
     per-trajectory inner (<=4.15 A) vs outer (4.15-4.50 A) shell breakdown,
     all 9 leave-one-out (LOO) 2-vs-2 trajectory pairs, and pooled-radial
     weighted conditional orientation comparison (DM vs WT).
  3. Group B variant-level protein-only LEF means (pos192 & total protein mean,
     both trajectory equal-weight and NAC-frame weighted).
  4. PLA2G15 same-distance conditional angle analysis (d <= 3.5 A and post-hoc
     narrow shells 2.90-3.10, 2.80-3.20, 2.95-3.05 A) directly from archived
     `pla2g15_2d_dist_ang.npz`.
  5. Fixed-angle (60-120 deg) single-O vs dual-O control on A67_md1 and exact
     E2M_tail 2-frame NAC records (archived from cluster trajectory extraction).
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
import pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
P2_DIR = ROOT / "results" / "phase2_audits"


def exhaustive_resampling(groups: dict[str, list[Fraction]]) -> dict[str, float]:
    """Exact enumeration over all with-replacement whole-trajectory resamples."""
    keys = ["V70A", "DM", "WT", "H195Q"]
    per_var_means = {}
    for k in keys:
        arr = groups[k]
        m = len(arr)
        per_var_means[k] = [sum(comb, Fraction(0)) / m for comb in itertools.product(arr, repeat=m)]

    total = 1
    for k in keys:
        total *= len(per_var_means[k])

    full4 = dm_gt_wt = v70a_gt_dm = 0
    for mv, md, mw, mq in itertools.product(
        per_var_means["V70A"], per_var_means["DM"], per_var_means["WT"], per_var_means["H195Q"]
    ):
        if mv > md > mw > mq:
            full4 += 1
        if md > mw:
            dm_gt_wt += 1
        if mv > md:
            v70a_gt_dm += 1
    return {
        "total_combinations": total,
        "full_4way_pct": round(full4 / total * 100.0, 2),
        "dm_gt_wt_pct": round(dm_gt_wt / total * 100.0, 2),
        "v70a_gt_dm_pct": round(v70a_gt_dm / total * 100.0, 2),
    }


def compute_cumulative_radial_and_loo(gb_r3: dict) -> dict:
    """Cumulative <=3.80/4.15/4.50 A stats, inner vs outer per-run, and 9 LOO pairs."""
    bins = ["0.00-3.80", "3.80-4.15", "4.15-4.50"]
    out = {}
    bin_totals = {}
    var_keys = [
        ("DM", ["DM_data_md1", "DM_data_md2", "DM_data_md3"]),
        ("WT", ["WT_md1", "WT_md2", "WT_md3"]),
        ("V70A", ["V70A_data_md1", "V70A_data_md2", "V70A_data_md3"]),
        ("H195Q", ["H195Q_data_md1", "H195Q_data_md2", "H195Q_data_md3"]),
    ]
    for var, keys in var_keys:
        n_tot = sum(gb_r3[k]["n_frames"] for k in keys)
        per_bin = {}
        cum_p = cum_d = 0
        cum = {}
        for b in bins:
            bp = sum(gb_r3[k]["narrow_bins"][b]["n_prox"] for k in keys)
            bd = sum(gb_r3[k]["narrow_bins"][b]["n_dual60"] for k in keys)
            per_bin[b] = {"n_prox": bp, "n_dual60": bd, "cond_pct": round(bd / bp * 100.0, 2) if bp else None}
            cum_p += bp
            cum_d += bd
            cutoff = b.split("-")[1]
            cum[f"le_{cutoff}A"] = {
                "n_prox": cum_p,
                "n_dual60": cum_d,
                "cond_pct": round(cum_d / cum_p * 100.0, 2) if cum_p else None,
                "joint_pct": round(cum_d / n_tot * 100.0, 2),
            }
        bin_totals[var] = per_bin
        out[var] = {"n_total_frames": n_tot, "per_bin": per_bin, "cumulative": cum}

    # Per-trajectory inner (<=4.15 A) vs outer (4.15-4.50 A) for ALL 4 Group B variants + 9 DM-vs-WT LOO pairs
    inner_outer = {}
    for var, keys in var_keys:
        rows = []
        for k in keys:
            nb = gb_r3[k]["narrow_bins"]
            ip = nb["0.00-3.80"]["n_prox"] + nb["3.80-4.15"]["n_prox"]
            id6 = nb["0.00-3.80"]["n_dual60"] + nb["3.80-4.15"]["n_dual60"]
            op = nb["4.15-4.50"]["n_prox"]
            od6 = nb["4.15-4.50"]["n_dual60"]
            rows.append({
                "run": k,
                "inner_d60": id6, "inner_prox": ip, "inner_pct": round(id6 / ip * 100.0, 2) if ip else None,
                "outer_d60": od6, "outer_prox": op, "outer_pct": round(od6 / op * 100.0, 2) if op else None,
                "all_d60": id6 + od6, "all_prox": ip + op, "all_pct": round((id6 + od6) / (ip + op) * 100.0, 2),
            })
        inner_outer[var] = rows

    # 9 leave-one-out 2-vs-2 pairs (DM vs WT): conditional AND joint occupancy reversal checks
    loo_counts = {
        "inner_dm_gt_wt": 0,
        "outer_dm_gt_wt": 0,
        "all4p5_dm_gt_wt": 0,
        "joint4p5_dm_gt_wt": 0,
        "joint4p15_dm_lt_wt": 0,
        "joint_reversal_4p5_to_4p15": 0,
        "total_pairs": 9,
    }
    for dm_pair in itertools.combinations(inner_outer["DM"], 2):
        for wt_pair in itertools.combinations(inner_outer["WT"], 2):
            dm_in_d = sum(r["inner_d60"] for r in dm_pair)
            wt_in_d = sum(r["inner_d60"] for r in wt_pair)
            dm_all_d = sum(r["all_d60"] for r in dm_pair)
            wt_all_d = sum(r["all_d60"] for r in wt_pair)
            dm_in = dm_in_d / sum(r["inner_prox"] for r in dm_pair)
            wt_in = wt_in_d / sum(r["inner_prox"] for r in wt_pair)
            dm_out = sum(r["outer_d60"] for r in dm_pair) / sum(r["outer_prox"] for r in dm_pair)
            wt_out = sum(r["outer_d60"] for r in wt_pair) / sum(r["outer_prox"] for r in wt_pair)
            dm_all = dm_all_d / sum(r["all_prox"] for r in dm_pair)
            wt_all = wt_all_d / sum(r["all_prox"] for r in wt_pair)
            if dm_in > wt_in:
                loo_counts["inner_dm_gt_wt"] += 1
            if dm_out > wt_out:
                loo_counts["outer_dm_gt_wt"] += 1
            if dm_all > wt_all:
                loo_counts["all4p5_dm_gt_wt"] += 1
            if dm_all_d > wt_all_d:
                loo_counts["joint4p5_dm_gt_wt"] += 1
            if dm_in_d < wt_in_d:
                loo_counts["joint4p15_dm_lt_wt"] += 1
            if (dm_all_d > wt_all_d) and (dm_in_d < wt_in_d):
                loo_counts["joint_reversal_4p5_to_4p15"] += 1

    # Shared-only sensitivity check (DM md1-2 vs WT md1-3 outer shell)
    sh_dm_d = sum(r["outer_d60"] for r in inner_outer["DM"][:2])
    sh_dm_p = sum(r["outer_prox"] for r in inner_outer["DM"][:2])
    sh_wt_d = sum(r["outer_d60"] for r in inner_outer["WT"])
    sh_wt_p = sum(r["outer_prox"] for r in inner_outer["WT"])
    out["shared_only_outer_shell"] = {
        "DM_md1_md2_hits": sh_dm_d,
        "DM_md1_md2_prox": sh_dm_p,
        "DM_md1_md2_pct": round(sh_dm_d / sh_dm_p * 100.0, 2),
        "WT_md1_md3_hits": sh_wt_d,
        "WT_md1_md3_prox": sh_wt_p,
        "WT_md1_md3_pct": round(sh_wt_d / sh_wt_p * 100.0, 2),
    }

    out["group_b_inner_outer_per_run"] = inner_outer
    out["dm_wt_inner_outer_per_run"] = {"DM": inner_outer["DM"], "WT": inner_outer["WT"]}
    out["dm_wt_loo_2vs2_pairs"] = loo_counts

    w_counts = [bin_totals["DM"][b]["n_prox"] + bin_totals["WT"][b]["n_prox"] for b in bins]
    w_sum = sum(w_counts)
    out["pooled_DM_WT_radial_weighted_cond_pct"] = {
        "weights_prox_counts": dict(zip(bins, w_counts)),
        "total_prox": w_sum,
        "DM": round(sum((w_counts[i] / w_sum) * (bin_totals["DM"][b]["n_dual60"] / bin_totals["DM"][b]["n_prox"] * 100.0) for i, b in enumerate(bins)), 2),
        "WT": round(sum((w_counts[i] / w_sum) * (bin_totals["WT"][b]["n_dual60"] / bin_totals["WT"][b]["n_prox"] * 100.0) for i, b in enumerate(bins)), 2),
    }
    return out


def compute_group_b_lef_means(aud_core: dict, aud_r: dict) -> dict:
    """Group B variant-level pos192 & total protein-only means (equal-weight & NAC-frame weighted)."""
    groups = {
        "V70A": [aud_r[f"V70A_data_md{i}"] for i in (1, 2, 3)],
        "DM": [aud_r[f"DM_data_md{i}"] for i in (1, 2, 3)],
        "WT": [aud_core[f"3U7Q_E2_WT_md{i}"] for i in (1, 2, 3)],
        "H195Q": [aud_r[f"H195Q_data_md{i}"] for i in (1, 2, 3)],
    }
    out = {}
    for var, runs in groups.items():
        ns = np.array([r["symmetry_definitions"]["dual_sym_60_120"]["nac_count"] for r in runs], dtype=float)
        p192 = np.array([r["dual60_120_env_breakdown_eps4"]["pos192_mean"] for r in runs], dtype=float)
        tot = np.array([r["dual60_120_env_breakdown_eps4"]["protein_only_total_mean"] for r in runs], dtype=float)
        loo_eq, loo_fw = [], []
        for drop_i in range(len(runs)):
            keep = [j for j in range(len(runs)) if j != drop_i]
            loo_eq.append(round(float(np.mean(tot[keep])), 2))
            loo_fw.append(round(float(np.sum(ns[keep] * tot[keep]) / np.sum(ns[keep])), 2))
        out[var] = {
            "nac_counts": [int(x) for x in ns],
            "pos192_traj_eq_mean": round(float(np.mean(p192)), 2),
            "pos192_frame_wt_mean": round(float(np.sum(ns * p192) / np.sum(ns)), 2),
            "total_prot_traj_eq_mean": round(float(np.mean(tot)), 2),
            "total_prot_frame_wt_mean": round(float(np.sum(ns * tot) / np.sum(ns)), 2),
            "loo_total_prot_traj_eq": loo_eq,
            "loo_total_prot_frame_wt": loo_fw,
        }
    return out


def compute_pla2g15_conditional(npz_path: pathlib.Path) -> dict:
    """PLA2G15 conditional angle pass rates (d <= 3.5 A and post-hoc narrow distance shells)."""
    z = np.load(npz_path)
    out = {}
    for sid in ("PLA2G15_DPG_md1", "PLA2G15_R22_md1", "PLA2G15_B23_md1", "PLA2G15_B23_md2"):
        d = z[f"{sid}_dist"]
        a = z[f"{sid}_ang"]
        ang_ok = (a >= 90.0) & (a <= 120.0)
        prox = d <= 3.5
        rec = {
            "n_total": int(len(d)),
            "n_prox_le3p5": int(np.sum(prox)),
            "ang_only_pct": round(float(np.mean(ang_ok) * 100.0), 2),
            "joint_nac_pct": round(float(np.mean(prox & ang_ok) * 100.0), 2),
            "cond_le3p5_hits": int(np.sum(prox & ang_ok)),
            "cond_le3p5_pct": round(float(np.sum(prox & ang_ok) / np.sum(prox) * 100.0), 2),
            "posthoc_narrow_shells": {},
        }
        for lo, hi in ((2.90, 3.10), (2.80, 3.20), (2.95, 3.05)):
            m = (d > lo) & (d <= hi)
            hits = int(np.sum(m & ang_ok))
            cnt = int(np.sum(m))
            rec["posthoc_narrow_shells"][f"{lo:.2f}-{hi:.2f}"] = {
                "hits": hits,
                "n_shell": cnt,
                "cond_pct": round(hits / cnt * 100.0, 2) if cnt else None,
            }
        out[sid] = rec
    return out


def estimate_neff_lag498(series: np.ndarray) -> dict:
    """Exact positive-pair FFT ACF estimator matching run_phase2_audits.py (pairs (1,2)..(497,498) for N=2000)."""
    x = np.asarray(series, dtype=np.float64)
    n = len(x)
    if n < 10:
        return {"n": n, "tau_int": 1.0, "n_eff": float(n), "rho1": None}
    xc = x - float(np.mean(x))
    var = float(np.dot(xc, xc))
    if var < 1e-12:
        return {"n": n, "tau_int": 1.0, "n_eff": float(n), "rho1": 0.0}
    max_lag = min(n // 2, 500)
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(xc, n=nfft)
    acf = np.fft.irfft(f * np.conjugate(f), n=nfft)[: max_lag + 1]
    acf /= acf[0]
    tau = 1.0
    for m in range(1, max_lag // 2):
        pair = float(acf[2 * m - 1] + acf[2 * m])
        if pair <= 0.0:
            break
        tau += 2.0 * pair
    tau = max(1.0, tau)
    neff_exact = n / tau
    return {
        "n": n,
        "rho1": round(float(acf[1]), 4),
        "tau_int": round(tau, 2),
        "n_eff": round(neff_exact, 1),
        "n_eff_int": int(np.floor(neff_exact + 0.5)),
    }


def verify_group_b_from_per_frame_npz(npz_path: pathlib.Path, gb_r3: dict, neff_v2_gb: dict) -> dict:
    """Recompute all 12 Group B per-run prox, dual60, narrow bins, bouts & Neff(d, E_prot) from raw per-frame arrays."""
    z = np.load(npz_path)
    runs = (
        "WT_md1", "WT_md2", "WT_md3",
        "V70A_data_md1", "V70A_data_md2", "V70A_data_md3",
        "DM_data_md1", "DM_data_md2", "DM_data_md3",
        "H195Q_data_md1", "H195Q_data_md2", "H195Q_data_md3",
    )
    out = {}
    for k in runs:
        d = z[f"{k}_dist_A"]
        th_o = z[f"{k}_theta_O_deg"]
        th_o1 = z[f"{k}_theta_O1_deg"]
        e_prot = z[f"{k}_E_prot_eps4"]
        prox = d <= 4.50
        d60 = (th_o >= 60.0) & (th_o <= 120.0) & (th_o1 >= 60.0) & (th_o1 <= 120.0)
        idx_p = np.where(prox)[0]
        bouts = 1 + int(np.sum(np.diff(idx_p) > 5)) if len(idx_p) else 0
        b1 = (d <= 3.80)
        b2 = (d > 3.80) & (d <= 4.15)
        b3 = (d > 4.15) & (d <= 4.50)
        nd = estimate_neff_lag498(d)
        ne = estimate_neff_lag498(e_prot)
        nac_mask = prox & d60
        e_prot_nac_med = float(np.median(e_prot[nac_mask])) if np.any(nac_mask) else None
        rec = {
            "n_frames": int(len(d)),
            "n_prox": int(prox.sum()),
            "n_dual60": int(nac_mask.sum()),
            "n_bouts_gap0p5ns": bouts,
            "bin_0_3p80": [int((b1 & d60).sum()), int(b1.sum())],
            "bin_3p80_4p15": [int((b2 & d60).sum()), int(b2.sum())],
            "bin_4p15_4p50": [int((b3 & d60).sum()), int(b3.sum())],
            "E_prot_only_eps4_nac_median_exact": round(e_prot_nac_med, 7) if e_prot_nac_med is not None else None,
            "E_prot_only_eps4_nac_median_2dec": f"{e_prot_nac_med:+.2f}" if e_prot_nac_med is not None else None,
            "neff_dist": nd,
            "neff_E_prot_only": ne,
        }
        assert rec["n_prox"] == gb_r3[k]["n_prox"], f"{k} npz prox mismatch"
        assert rec["n_dual60"] == gb_r3[k]["n_dual60"], f"{k} npz dual60 mismatch"
        assert rec["n_bouts_gap0p5ns"] == gb_r3[k]["n_bouts_gap0p5ns"], f"{k} npz bouts mismatch"
        assert rec["bin_4p15_4p50"] == [gb_r3[k]["narrow_bins"]["4.15-4.50"]["n_dual60"], gb_r3[k]["narrow_bins"]["4.15-4.50"]["n_prox"]]
        assert nd == neff_v2_gb[k]["neff_dist"], f"{k} neff_dist mismatch: {nd} vs {neff_v2_gb[k]['neff_dist']}"
        assert ne == neff_v2_gb[k]["neff_E_prot_only"], f"{k} neff_E_prot mismatch: {ne} vs {neff_v2_gb[k]['neff_E_prot_only']}"
        out[k] = rec
    out["totals_bouts"] = {
        "DM": sum(out[f"DM_data_md{i}"]["n_bouts_gap0p5ns"] for i in (1, 2, 3)),
        "WT": sum(out[f"WT_md{i}"]["n_bouts_gap0p5ns"] for i in (1, 2, 3)),
        "V70A": sum(out[f"V70A_data_md{i}"]["n_bouts_gap0p5ns"] for i in (1, 2, 3)),
        "H195Q": sum(out[f"H195Q_data_md{i}"]["n_bouts_gap0p5ns"] for i in (1, 2, 3)),
    }
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproducible local audit for 3U7Q & PLA2G15 derived statistics.")
    parser.add_argument("--data-dir", type=pathlib.Path, default=P2_DIR, help="Directory containing phase2_audits files.")
    parser.add_argument("--out", type=pathlib.Path, default=None, help="Optional JSON output path (omitted = read-only print).")
    args = parser.parse_args()

    aud_core = json.loads((args.data_dir / "audit_3u7q_sensitivity.json").read_text(encoding="utf-8"))
    aud_u = json.loads((args.data_dir / "audit_3u7q_unfilt_7853.json").read_text(encoding="utf-8"))
    aud_r = json.loads((args.data_dir / "audit_3u7q_retained_s1.json").read_text(encoding="utf-8"))
    aud_r3 = json.loads((args.data_dir / "audit_round3_mechanistic.json").read_text(encoding="utf-8"))
    neff_v2 = json.loads((args.data_dir / "audit_3u7q_neff_v2.json").read_text(encoding="utf-8"))

    def _frac(rec: dict) -> Fraction:
        return Fraction(rec["symmetry_definitions"]["dual_sym_60_120"]["nac_count"], rec["n_frames"])

    # Read ALL 11 Group A & 12 Group B runs directly from archived JSON (zero hardcoded literals!)
    ga = {
        "V70A": [_frac(aud_core["3U7Q_E2_A67_md1"]), _frac(aud_u["3U7Q_E2_A67_unfilt_md2"]), _frac(aud_u["3U7Q_E2_A67_unfilt_md3"])],
        "DM": [_frac(aud_core["3U7Q_E2_DM_md1"]), _frac(aud_core["3U7Q_E2_DM_md2"])],
        "WT": [_frac(aud_core[f"3U7Q_E2_WT_md{i}"]) for i in (1, 2, 3)],
        "H195Q": [_frac(aud_core["3U7Q_E2_Q192_md1"]), _frac(aud_u["3U7Q_E2_Q192_unfilt_md2"]), _frac(aud_u["3U7Q_E2_Q192_unfilt_md3"])],
    }
    gb = {
        "V70A": [_frac(aud_r[f"V70A_data_md{i}"]) for i in (1, 2, 3)],
        "DM": [_frac(aud_r[f"DM_data_md{i}"]) for i in (1, 2, 3)],
        "WT": [_frac(aud_core[f"3U7Q_E2_WT_md{i}"]) for i in (1, 2, 3)],
        "H195Q": [_frac(aud_r[f"H195Q_data_md{i}"]) for i in (1, 2, 3)],
    }

    summary = {
        "exhaustive_resampling": {
            "Group_A_n11": exhaustive_resampling(ga),
            "Group_B_n12": exhaustive_resampling(gb),
        },
        "cumulative_radial_Group_B": compute_cumulative_radial_and_loo(aud_r3["group_b_retained"]),
        "group_b_per_frame_npz_recomputation": verify_group_b_from_per_frame_npz(
            args.data_dir / "3u7q_group_b_per_frame.npz", aud_r3["group_b_retained"], neff_v2["group_b"]
        ),
        "group_b_protein_lef_means_eps4": compute_group_b_lef_means(aud_core, aud_r),
        "pla2g15_conditional_angle_audit": compute_pla2g15_conditional(args.data_dir / "pla2g15_2d_dist_ang.npz"),
        "a67_md1_fixed_angle_control": aud_r3.get("a67_md1_fixed_angle_control", {}),
        "e2m_tail_2nac_exact_eps4": aud_r3.get("e2m_tail_2nac_exact_eps4", {}),
    }

    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"[OK] Saved Round-3/5 derived verification summary -> {args.out}")
    else:
        print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
