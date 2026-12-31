#!/usr/bin/env python3
"""
Post-Hoc Continuous Angular Deviation & 0.05 A Radial Sub-Bin Audit for 3U7Q Group B
====================================================================================
Recomputes threshold-free continuous side-on angular deviations:
    delta_theta_side = max(|theta_O - 90 deg|, |theta_O1 - 90 deg|)
(where delta_theta_side <= 30 deg is equivalent to the angular component [60, 120] deg
of dual_sym_60_120, while joint occupancy additionally requires d <= d_max)
across the outer shell (4.15 < d <= 4.50 A), seven equal-width 0.05 A sub-bins,
and all 7 x 9 = 63 overlapping within-bin 2-vs-2 leave-one-out combinations
using strictly relative paths from `results/phase2_audits/3u7q_group_b_per_frame.npz`.
No simulations are run; only `outer_shell.csv` and `radial_bins.csv` are written
(or verified read-only when `--verify-only` is passed).
"""
from __future__ import annotations

import argparse
import csv
import pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
DEFAULT_NPZ = ROOT / "results" / "phase2_audits" / "3u7q_group_b_per_frame.npz"
DEFAULT_OUT = ROOT / "results" / "phase2_audits"

VARIANT_RUNS = {
    "WT": ["WT_md1", "WT_md2", "WT_md3"],
    "DM": ["DM_data_md1", "DM_data_md2", "DM_data_md3"],
    "V70A": ["V70A_data_md1", "V70A_data_md2", "V70A_data_md3"],
    "H195Q": ["H195Q_data_md1", "H195Q_data_md2", "H195Q_data_md3"],
}
SUB_BINS = [(k / 100.0, (k + 5) / 100.0) for k in range(415, 450, 5)]


def compute_orientation_audit(npz_path: pathlib.Path = DEFAULT_NPZ) -> dict:
    raw = np.load(npz_path, allow_pickle=False)
    trajs = {}
    for runs in VARIANT_RUNS.values():
        for code in runs:
            d = np.asarray(raw[f"{code}_dist_A"], dtype=np.float64)
            a = np.asarray(raw[f"{code}_theta_O_deg"], dtype=np.float64)
            b = np.asarray(raw[f"{code}_theta_O1_deg"], dtype=np.float64)
            assert len(d) == len(a) == len(b) == 2000 and np.isfinite([d, a, b]).all()
            dev = np.maximum(np.abs(a - 90.0), np.abs(b - 90.0))
            assert np.array_equal(dev <= 30.0, (a >= 60.0) & (a <= 120.0) & (b >= 60.0) & (b <= 120.0))
            trajs[code] = np.column_stack((d, dev))

    def _stats(codes: list[str], lo: float = 4.15, hi: float = 4.50):
        d_all, dev_all = np.vstack([trajs[c] for c in codes]).T
        sel = dev_all[(d_all > lo) & (d_all <= hi)]
        cnt = int(len(sel))
        hit = int(np.sum(sel <= 30.0))
        if cnt == 0:
            return 0, 0, float("nan"), float("nan"), float("nan")
        return hit, cnt, 100.0 * hit / cnt, float(np.median(sel)), float(np.mean(sel))

    assert _stats(VARIANT_RUNS["DM"])[:2] == (224, 442)
    assert _stats(VARIANT_RUNS["WT"])[:2] == (74, 909)

    outer_rows = []
    per_run_outer = {}
    pooled_outer = {}
    for g, codes in VARIANT_RUNS.items():
        for code, lst in [("pooled", codes)] + [(z, [z]) for z in codes]:
            hit, n, p, med, mean = _stats(lst, 4.15, 4.50)
            row = {
                "variant": g,
                "trajectory": code,
                "d_gt_A": 4.15,
                "d_le_A": 4.5,
                "hits": hit,
                "frames": n,
                "pass_percent": round(p, 6) if np.isfinite(p) else "",
                "median_deviation_deg": round(med, 6) if np.isfinite(med) else "",
                "mean_deviation_deg": round(mean, 6) if np.isfinite(mean) else "",
            }
            outer_rows.append(row)
            if code == "pooled":
                pooled_outer[g] = row
            else:
                per_run_outer[code] = row

    bin_rows = []
    pooled_subbins = {g: [] for g in VARIANT_RUNS}
    for lo, hi in SUB_BINS:
        for g, codes in VARIANT_RUNS.items():
            for code, lst in [("pooled", codes)] + [(z, [z]) for z in codes]:
                hit, n, p, med, mean = _stats(lst, lo, hi)
                row = {
                    "variant": g,
                    "trajectory": code,
                    "d_gt_A": lo,
                    "d_le_A": hi,
                    "hits": hit,
                    "frames": n,
                    "pass_percent": round(p, 6) if np.isfinite(p) else "",
                    "median_deviation_deg": round(med, 6) if np.isfinite(med) else "",
                    "mean_deviation_deg": round(mean, 6) if np.isfinite(mean) else "",
                }
                bin_rows.append(row)
                if code == "pooled":
                    pooled_subbins[g].append(row)

    # Assert exact conservation across the 7 sub-bins and 7/7 DM > WT
    for g in VARIANT_RUNS:
        assert sum(r["hits"] for r in pooled_subbins[g]) == pooled_outer[g]["hits"]
        assert sum(r["frames"] for r in pooled_subbins[g]) == pooled_outer[g]["frames"]
    dm_gt_wt_bins = sum(
        1 for rd, rw in zip(pooled_subbins["DM"], pooled_subbins["WT"]) if rd["pass_percent"] > rw["pass_percent"]
    )
    assert dm_gt_wt_bins == 7

    # Programmatically recompute all 7 x 9 = 63 overlapping within-bin 2-vs-2 leave-one-out combinations
    subbin_loo_63 = []
    for lo, hi in SUB_BINS:
        for dm_drop in VARIANT_RUNS["DM"]:
            dm_keep = [c for c in VARIANT_RUNS["DM"] if c != dm_drop]
            dh, dn, dp, dmed, _ = _stats(dm_keep, lo, hi)
            for wt_drop in VARIANT_RUNS["WT"]:
                wt_keep = [c for c in VARIANT_RUNS["WT"] if c != wt_drop]
                wh, wn, wp, wmed, _ = _stats(wt_keep, lo, hi)
                subbin_loo_63.append({
                    "d_gt_A": lo,
                    "d_le_A": hi,
                    "dm_omitted": dm_drop,
                    "wt_omitted": wt_drop,
                    "dm_hits": dh,
                    "dm_frames": dn,
                    "dm_pass_pct": round(dp, 6),
                    "dm_median_dev_deg": round(dmed, 6),
                    "wt_hits": wh,
                    "wt_frames": wn,
                    "wt_pass_pct": round(wp, 6),
                    "wt_median_dev_deg": round(wmed, 6),
                    "diff_pp": round(dp - wp, 6),
                })
    assert len(subbin_loo_63) == 63
    n_loo63_dm_gt_wt = sum(1 for r in subbin_loo_63 if r["dm_pass_pct"] > r["wt_pass_pct"])
    n_loo63_med_lt = sum(1 for r in subbin_loo_63 if r["dm_median_dev_deg"] < r["wt_median_dev_deg"])
    assert n_loo63_dm_gt_wt == 63 and n_loo63_med_lt == 63
    min_loo63 = min(subbin_loo_63, key=lambda r: r["diff_pp"])

    # Post-hoc hit-distance summary (unsplit d <= 4.50 A dual-O hits) & 14-boundary split sensitivity (3.80..4.45 A)
    hit_dist_summary = {}
    hit_dists_by_run = {}
    for g in ("V70A", "DM", "WT", "H195Q"):
        hit_dist_summary[g] = {}
        for code in VARIANT_RUNS[g]:
            d_c, dev_c = trajs[code].T
            hd = d_c[(d_c <= 4.50) & (dev_c <= 30.0)]
            hit_dists_by_run[code] = hd
            hit_dist_summary[g][code] = {
                "hits": int(len(hd)),
                "min_A": round(float(np.min(hd)), 4),
                "q25_A": round(float(np.percentile(hd, 25)), 4),
                "median_A": round(float(np.median(hd)), 4),
                "q75_A": round(float(np.percentile(hd, 75)), 4),
                "max_A": round(float(np.max(hd)), 4),
            }

    split_grid = [round(k / 100.0, 2) for k in range(380, 450, 5)]
    radial_split_14 = []
    for sp in split_grid:
        v_pcts = [
            100.0 * float(np.sum(hit_dists_by_run[c] > sp)) / len(hit_dists_by_run[c])
            for c in VARIANT_RUNS["V70A"]
        ]
        d_pcts = [
            100.0 * float(np.sum(hit_dists_by_run[c] > sp)) / len(hit_dists_by_run[c])
            for c in VARIANT_RUNS["DM"]
        ]
        gap = min(d_pcts) - max(v_pcts)
        radial_split_14.append({
            "split_A": sp,
            "v70a_pcts": [round(x, 6) for x in v_pcts],
            "dm_pcts": [round(x, 6) for x in d_pcts],
            "v70a_min_pct": round(min(v_pcts), 2),
            "v70a_max_pct": round(max(v_pcts), 2),
            "dm_min_pct": round(min(d_pcts), 2),
            "dm_max_pct": round(max(d_pcts), 2),
            "min_dm_minus_max_v70a_pp": round(gap, 6),
        })
    assert len(radial_split_14) == 14 and all(r["min_dm_minus_max_v70a_pp"] > 0 for r in radial_split_14)

    # Post-hoc upper-cutoff sensitivity (4.15..4.50 A in 0.05 A steps; fixed inner split 4.15 A & dual-O [60, 120] deg)
    upper_grid = [round(k / 100.0, 2) for k in range(415, 451, 5)]
    upper_cutoff_8 = []
    ang_ok_dists = {}
    for g in ("V70A", "DM", "WT"):
        for code in VARIANT_RUNS[g]:
            d_c, dev_c = trajs[code].T
            ang_ok_dists[code] = d_c[dev_c <= 30.0]
    for up in upper_grid:
        v_sel = [ang_ok_dists[c][ang_ok_dists[c] <= up] for c in VARIANT_RUNS["V70A"]]
        d_sel = [ang_ok_dists[c][ang_ok_dists[c] <= up] for c in VARIANT_RUNS["DM"]]
        w_sel = [ang_ok_dists[c][ang_ok_dists[c] <= up] for c in VARIANT_RUNS["WT"]]
        v_hits, d_hits, w_hits = sum(len(x) for x in v_sel), sum(len(x) for x in d_sel), sum(len(x) for x in w_sel)
        v_sh = [100.0 * float(np.mean(x > 4.15)) if len(x) else 0.0 for x in v_sel]
        d_sh = [100.0 * float(np.mean(x > 4.15)) if len(x) else 0.0 for x in d_sel]
        upper_cutoff_8.append({
            "upper_A": up,
            "v70a_hits": int(v_hits),
            "dm_hits": int(d_hits),
            "wt_hits": int(w_hits),
            "v70a_joint_pct": round(v_hits / 60.0, 6),
            "dm_joint_pct": round(d_hits / 60.0, 6),
            "wt_joint_pct": round(w_hits / 60.0, 6),
            "v70a_outer_shares_pct": [round(x, 6) for x in v_sh],
            "dm_outer_shares_pct": [round(x, 6) for x in d_sh],
            "min_dm_minus_max_v70a_pp": round(min(d_sh) - max(v_sh), 6) if up > 4.15 else None,
        })
    assert [upper_cutoff_8[0]["v70a_hits"], upper_cutoff_8[0]["dm_hits"], upper_cutoff_8[0]["wt_hits"]] == [171, 29, 60]
    assert [upper_cutoff_8[-2]["v70a_hits"], upper_cutoff_8[-2]["dm_hits"], upper_cutoff_8[-2]["wt_hits"]] == [256, 200, 126]
    assert [upper_cutoff_8[-1]["v70a_hits"], upper_cutoff_8[-1]["dm_hits"], upper_cutoff_8[-1]["wt_hits"]] == [263, 253, 134]
    assert all(r["min_dm_minus_max_v70a_pp"] > 0 for r in upper_cutoff_8[1:])

    return {
        "outer_rows": outer_rows,
        "bin_rows": bin_rows,
        "per_run_outer": per_run_outer,
        "pooled_outer": pooled_outer,
        "pooled_subbins": pooled_subbins,
        "equal_bin_mean_pass_pct": {
            g: round(float(np.mean([r["pass_percent"] for r in pooled_subbins[g]])), 2) for g in ("DM", "WT")
        },
        "subbin_loo_63": subbin_loo_63,
        "subbin_loo_summary": {
            "total_combinations": 63,
            "dm_pass_gt_wt_count": n_loo63_dm_gt_wt,
            "dm_med_lt_wt_count": n_loo63_med_lt,
            "min_margin_pp": round(min_loo63["diff_pp"], 2),
            "min_margin_case": min_loo63,
        },
        "hit_dist_summary": hit_dist_summary,
        "radial_split_14": radial_split_14,
        "upper_cutoff_8": upper_cutoff_8,
    }


def write_csvs(res: dict, out_dir: pathlib.Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    fields = [
        "variant", "trajectory", "d_gt_A", "d_le_A", "hits", "frames",
        "pass_percent", "median_deviation_deg", "mean_deviation_deg",
    ]
    for fname, rows in (("outer_shell.csv", res["outer_rows"]), ("radial_bins.csv", res["bin_rows"])):
        with (out_dir / fname).open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description="Continuous outer-shell angular deviation & 0.05 A sub-bin audit.")
    ap.add_argument("--npz", type=pathlib.Path, default=DEFAULT_NPZ)
    ap.add_argument("--out-dir", type=pathlib.Path, default=DEFAULT_OUT)
    ap.add_argument("--verify-only", action="store_true", help="Do not write CSVs; verify in-memory only.")
    args = ap.parse_args()

    res = compute_orientation_audit(args.npz)
    if not args.verify_only:
        write_csvs(res, args.out_dir)
        print(f"[OK] Wrote {args.out_dir / 'outer_shell.csv'} & {args.out_dir / 'radial_bins.csv'}")
    dm_meds = [round(res["per_run_outer"][f"DM_data_md{i}"]["median_deviation_deg"], 1) for i in (1, 2, 3)]
    wt_meds = [round(res["per_run_outer"][f"WT_md{i}"]["median_deviation_deg"], 1) for i in (1, 2, 3)]
    print(f"[OK] Outer-shell median deviations: DM={dm_meds} deg vs WT={wt_meds} deg | Eq-bin pass%: {res['equal_bin_mean_pass_pct']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
