#!/usr/bin/env python3
"""
Quantitative Static-vs-Dynamic Ablation & Replicate Aggregator for DynEnzyScreen (v2)
=====================================================================================
Reads `results/benchmark_v1_1/benchmark_details.json` and computes:
  1. Replicate-grouped summaries (mean +/- SD across md1..mdN) with exact raw-count
     pooled dG_conf = -RT ln(sum(hits) / sum(frames));
  2. Static Frame-0 vs Repeated Random Single-Frame (analytical + 10,000 MC draws)
     vs Dynamic NAC-only (>= 15% threshold) screening ablation across all 17 runs.
     NOTE: Explicitly reports that the binary F1 = 1.00 is NAC-only (LEF does not
     participate in the binary NAC gate; LEF provides orthogonal electrostatic
     mechanistic discrimination inside NAC-competent states).
"""
from __future__ import annotations

import json
import math
import pathlib
from collections import defaultdict

import numpy as np

import dynenzy_core as core

# Retrospective class assignment for the 17-run core illustrative comparison
# NOTE: These labels are retrospective groupings (not independent held-out experimental endpoints);
# PLA2G15 R22/B23 are exploratory BMP isomers and AOX1 ETH is a non-reactive saturated 4H-ethyl control.
GROUND_TRUTH = {
    "PLA2G15_DPG_md1":   {"group": "PLA2G15_DPG",   "active_high": True},
    "PLA2G15_R22_md1":   {"group": "PLA2G15_R22",   "active_high": False},
    "PLA2G15_B23_md1":   {"group": "PLA2G15_B23",   "active_high": False},
    "PLA2G15_B23_md2":   {"group": "PLA2G15_B23",   "active_high": False},
    "AOX1_ERL_md1":      {"group": "AOX1_ERL_head", "active_high": False},
    "AOX1_E2M_md1":      {"group": "AOX1_E2M_head", "active_high": False},
    "AOX1_ETH_md1":      {"group": "AOX1_ETH_head", "active_high": False},
    "AOX1_ERL_tail_md1": {"group": "AOX1_ERL_tail", "active_high": True},
    "AOX1_E2M_tail_md1": {"group": "AOX1_E2M_tail", "active_high": False},
    "AOX1_ETH_tail_md1": {"group": "AOX1_ETH_tail", "active_high": False},
    "3U7Q_E2_WT_md1":    {"group": "3U7Q_WT",       "active_high": False},
    "3U7Q_E2_WT_md2":    {"group": "3U7Q_WT",       "active_high": False},
    "3U7Q_E2_WT_md3":    {"group": "3U7Q_WT",       "active_high": False},
    "3U7Q_E2_A67_md1":   {"group": "3U7Q_V70A",     "active_high": True},
    "3U7Q_E2_Q192_md1":  {"group": "3U7Q_H195Q",    "active_high": False},
    "3U7Q_E2_DM_md1":    {"group": "3U7Q_DM",       "active_high": False},
    "3U7Q_E2_DM_md2":    {"group": "3U7Q_DM",       "active_high": False},
}


def _metrics(tp: int, fp: int, tn: int, fn: int):
    n = tp + fp + tn + fn
    acc = (tp + tn) / n if n else 0.0
    prec = tp / (tp + fp) if (tp + fp) else 0.0
    rec = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
    return {
        "TP": int(tp), "FP": int(fp), "TN": int(tn), "FN": int(fn),
        "accuracy": round(acc, 4),
        "precision": round(prec, 4),
        "recall": round(rec, 4),
        "f1": round(f1, 4),
    }


ROOT = pathlib.Path(__file__).resolve().parent


def main() -> int:
    in_path = ROOT / "results" / "benchmark_v1_1" / "benchmark_details.json"
    out_path = ROOT / "results" / "benchmark_v1_1" / "ablation_summary.json"
    data = json.loads(in_path.read_text(encoding="utf-8"))
    systems = data["systems"]

    static_tp = static_fp = static_tn = static_fn = 0
    dyn_tp = dyn_fp = dyn_tn = dyn_fn = 0
    dyn_thresh_pct = 15.0

    grouped = defaultdict(list)
    total_frames = 0
    per_run_truth = []
    per_run_prob = []

    for sid, rec in systems.items():
        if rec.get("status") != "ok" or sid not in GROUND_TRUTH:
            continue
        gt = GROUND_TRUTH[sid]
        ev = rec["evaluation"]
        total_frames += ev["n_frames"]
        _, ch = next(iter(ev["nac_channels"].items()))
        _, ax1 = next(iter(ev["lef_axes"].items()))

        raw_hits = int(ch["nac_count"])
        n_fr = int(ch["n_frames"])
        raw_frac = raw_hits / n_fr
        raw_dg = core.conformational_penalty(raw_frac, temp_k=310.15)

        st_pred = bool(ch["static_frame0_is_nac"])
        dy_pred = bool(raw_frac * 100.0 >= dyn_thresh_pct)
        truth = bool(gt["active_high"])

        per_run_truth.append(truth)
        per_run_prob.append(raw_frac)

        if truth and st_pred: static_tp += 1
        elif (not truth) and st_pred: static_fp += 1
        elif (not truth) and (not st_pred): static_tn += 1
        else: static_fn += 1

        if truth and dy_pred: dyn_tp += 1
        elif (not truth) and dy_pred: dyn_fp += 1
        elif (not truth) and (not dy_pred): dyn_tn += 1
        else: dyn_fn += 1

        nac_e = ax1.get("nac_frames_E_parallel_MV_cm", {}).get("median")
        clean_e = ax1.get("clean_frames_E_parallel_MV_cm", {}).get("median")
        grouped[gt["group"]].append({
            "system_id": sid,
            "family": rec["family"],
            "n_frames": n_fr,
            "nac_count": raw_hits,
            "static_nac": st_pred,
            "nac_pct": round(raw_frac * 100.0, 2),
            "dG_conf_kcal": round(raw_dg, 3) if raw_dg is not None else None,
            "E_par_eps4_clean_med": round(clean_e / 4.0, 3) if clean_e is not None else None,
            "E_par_eps4_nac_med": round(nac_e / 4.0, 3) if nac_e is not None else None,
        })

    # Analytical + Monte Carlo (10,000 draws) repeated random single-frame baseline
    rng = np.random.default_rng(20261223)
    truth_arr = np.array(per_run_truth, dtype=bool)
    prob_arr = np.array(per_run_prob, dtype=np.float64)
    pos_probs = prob_arr[truth_arr]
    neg_probs = prob_arr[~truth_arr]
    p_all_pos_detected = float(np.prod(pos_probs))
    p_miss_all_pos = float(np.prod(1.0 - pos_probs))
    p_miss_at_least_one_pos = 1.0 - p_all_pos_detected

    n_mc = 10000
    draws = rng.random((n_mc, len(prob_arr))) < prob_arr[None, :]
    mc_f1, mc_rec, mc_prec, mc_acc = [], [], [], []
    for k in range(n_mc):
        pred = draws[k]
        tp = int(np.sum(pred & truth_arr))
        fp = int(np.sum(pred & (~truth_arr)))
        tn = int(np.sum((~pred) & (~truth_arr)))
        fn = int(np.sum((~pred) & truth_arr))
        m = _metrics(tp, fp, tn, fn)
        mc_f1.append(m["f1"])
        mc_rec.append(m["recall"])
        mc_prec.append(m["precision"])
        mc_acc.append(m["accuracy"])

    random_single_frame = {
        "n_monte_carlo_draws": n_mc,
        "positive_trajectories_raw_nac_fracs": [round(float(p), 5) for p in pos_probs],
        "prob_detect_all_positives_exact": round(p_all_pos_detected, 4),
        "prob_miss_at_least_one_positive_exact": round(p_miss_at_least_one_pos, 4),
        "prob_miss_all_positives_exact": round(p_miss_all_pos, 4),
        "expected_TP_exact": round(float(np.sum(pos_probs)), 3),
        "expected_FP_exact": round(float(np.sum(neg_probs)), 3),
        "mc_accuracy_mean_sd": [round(float(np.mean(mc_acc)), 4), round(float(np.std(mc_acc, ddof=1)), 4)],
        "mc_precision_mean_sd": [round(float(np.mean(mc_prec)), 4), round(float(np.std(mc_prec, ddof=1)), 4)],
        "mc_recall_mean_sd": [round(float(np.mean(mc_rec)), 4), round(float(np.std(mc_rec, ddof=1)), 4)],
        "mc_f1_mean_sd": [round(float(np.mean(mc_f1)), 4), round(float(np.std(mc_f1, ddof=1)), 4)],
    }

    # Replicate-aggregated table (using exact raw counts for pooled_dG_conf)
    rep_summary = {}
    for gname, items in grouped.items():
        nacs = [x["nac_pct"] for x in items]
        tot_hits = sum(x["nac_count"] for x in items)
        tot_fr = sum(x["n_frames"] for x in items)
        pooled_frac = tot_hits / tot_fr if tot_fr > 0 else 0.0
        pooled_dg = core.conformational_penalty(pooled_frac, temp_k=310.15)
        es_clean = [x["E_par_eps4_clean_med"] for x in items if x["E_par_eps4_clean_med"] is not None]
        es_nac = [x["E_par_eps4_nac_med"] for x in items if x["E_par_eps4_nac_med"] is not None]
        mean_nac = float(np.mean(nacs))
        sd_nac = float(np.std(nacs, ddof=1)) if len(nacs) > 1 else 0.0
        rep_summary[gname] = {
            "family": items[0]["family"],
            "n_replicates": len(items),
            "total_frames": tot_fr,
            "total_nac_hits": tot_hits,
            "pooled_nac_pct": round(pooled_frac * 100.0, 2),
            "nac_pct_mean": round(mean_nac, 2),
            "nac_pct_sd": round(sd_nac, 2),
            "pooled_dG_conf_kcal": round(pooled_dg, 5) if pooled_dg is not None else None,
            "E_par_eps4_clean_med_mean": round(float(np.mean(es_clean)), 3) if es_clean else None,
            "E_par_eps4_nac_med_mean": round(float(np.mean(es_nac)), 3) if es_nac else None,
            "E_par_eps4_nac_med_list": es_nac,
            "static_frame0_yes_count": sum(1 for x in items if x["static_nac"]),
            "any_static_frame0_yes": any(x["static_nac"] for x in items),
        }

    # Retrospective threshold sensitivity sweep (5%, 10%, 15%, 20%, 21%)
    thresh_sweep = {}
    for th in (5.0, 10.0, 15.0, 20.0, 21.0):
        pred_t = (prob_arr * 100.0) >= th
        tp_t = int(np.sum(pred_t & truth_arr))
        fp_t = int(np.sum(pred_t & (~truth_arr)))
        tn_t = int(np.sum((~pred_t) & (~truth_arr)))
        fn_t = int(np.sum((~pred_t) & truth_arr))
        thresh_sweep[f"NAC_ge_{int(th)}pct"] = _metrics(tp_t, fp_t, tn_t, fn_t)

    # Extended rule/cohort sensitivity (17 core vs 21 unfiltered, single-O vs dual-O for 3U7Q)
    p2_dir = ROOT / "results" / "phase2_audits"
    aud_3u7q = json.loads((p2_dir / "audit_3u7q_sensitivity.json").read_text(encoding="utf-8"))
    aud_u7853 = json.loads((p2_dir / "audit_3u7q_unfilt_7853.json").read_text(encoding="utf-8"))
    prob_dual_17 = []
    for sid, rec in systems.items():
        if rec.get("status") != "ok" or sid not in GROUND_TRUTH:
            continue
        if sid in aud_3u7q:
            sd = aud_3u7q[sid]["symmetry_definitions"]["dual_sym_60_120"]
            prob_dual_17.append(sd["nac_count"] / aud_3u7q[sid]["n_frames"])
        else:
            _, ch = next(iter(rec["evaluation"]["nac_channels"].items()))
            prob_dual_17.append(ch["nac_count"] / ch["n_frames"])
    prob_dual_17 = np.array(prob_dual_17, dtype=np.float64)

    extra_truth = np.array([True, True, False, False], dtype=bool)
    extra_s = np.array([aud_u7853[k]["symmetry_definitions"]["orig_O_70_135"]["nac_count"] / aud_u7853[k]["n_frames"]
                        for k in ("3U7Q_E2_A67_unfilt_md2", "3U7Q_E2_A67_unfilt_md3", "3U7Q_E2_Q192_unfilt_md2", "3U7Q_E2_Q192_unfilt_md3")])
    extra_d = np.array([aud_u7853[k]["symmetry_definitions"]["dual_sym_60_120"]["nac_count"] / aud_u7853[k]["n_frames"]
                        for k in ("3U7Q_E2_A67_unfilt_md2", "3U7Q_E2_A67_unfilt_md3", "3U7Q_E2_Q192_unfilt_md2", "3U7Q_E2_Q192_unfilt_md3")])

    def _eval_vec(probs, truth_v, th):
        pr = (probs * 100.0) >= th
        return _metrics(int(np.sum(pr & truth_v)), int(np.sum(pr & (~truth_v))), int(np.sum((~pr) & (~truth_v))), int(np.sum((~pr) & truth_v)))

    rule_cohort_sensitivity = {
        "core17_singleO_15pct": _eval_vec(prob_arr, truth_arr, 15.0),
        "core17_singleO_20pct": _eval_vec(prob_arr, truth_arr, 20.0),
        "core17_dualO_15pct":   _eval_vec(prob_dual_17, truth_arr, 15.0),
        "core17_dualO_20pct":   _eval_vec(prob_dual_17, truth_arr, 20.0),
        "ext21_singleO_15pct":  _eval_vec(np.concatenate([prob_arr, extra_s]), np.concatenate([truth_arr, extra_truth]), 15.0),
        "ext21_dualO_15pct":    _eval_vec(np.concatenate([prob_dual_17, extra_d]), np.concatenate([truth_arr, extra_truth]), 15.0),
        "ext21_dualO_20pct":    _eval_vec(np.concatenate([prob_dual_17, extra_d]), np.concatenate([truth_arr, extra_truth]), 20.0),
    }

    summary = {
        "n_trajectories": len(GROUND_TRUTH),
        "total_frames_analyzed": total_frames,
        "classifier_note": "Retrospective illustrative comparison (Dynamic NAC% only; LEF excluded). Drops from F1=1.00 (17 core) to 0.75 when adding the 4 new unfiltered 3U7Q runs (ext21).",
        "dynamic_high_activity_threshold_pct": dyn_thresh_pct,
        "static_frame0_ablation": _metrics(static_tp, static_fp, static_tn, static_fn),
        "random_single_frame_baseline": random_single_frame,
        "dynamic_nac_only_ablation": _metrics(dyn_tp, dyn_fp, dyn_tn, dyn_fn),
        "retrospective_threshold_sensitivity": thresh_sweep,
        "rule_cohort_sensitivity": rule_cohort_sensitivity,
        "replicate_groups": rep_summary,
    }
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("=== DynEnzyScreen v1.1 Static vs Random-Frame vs Dynamic NAC-Only Ablation ===")
    print(f"Total trajectories: {summary['n_trajectories']} | Total frames: {summary['total_frames_analyzed']}")
    print("Static Frame-0:     ", summary["static_frame0_ablation"])
    print("Random Single-Frame:", {
        "F1": random_single_frame["mc_f1_mean_sd"],
        "Recall": random_single_frame["mc_recall_mean_sd"],
        "P(miss >=1 pos)": random_single_frame["prob_miss_at_least_one_positive_exact"],
        "P(miss all pos)": random_single_frame["prob_miss_all_positives_exact"],
    })
    print("Dynamic NAC>=15%:   ", summary["dynamic_nac_only_ablation"])
    print("\n=== Replicate-Aggregated Groups (CODATA-corrected eps=4) ===")
    for k, v in rep_summary.items():
        print(
            f"  {k:15s} (n={v['n_replicates']}) | NAC={v['nac_pct_mean']:5.2f} ± {v['nac_pct_sd']:4.2f}% "
            f"(pooled {v['total_nac_hits']}/{v['total_frames']}={v['pooled_nac_pct']:5.2f}%, dG={str(v['pooled_dG_conf_kcal']):>6s}) "
            f"| E_nac(eps=4)={v['E_par_eps4_nac_med_mean']} {v['E_par_eps4_nac_med_list']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
