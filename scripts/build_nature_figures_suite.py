#!/usr/bin/env python3
"""
Build Unified De-AI'd Pure-Academic Nature-Portfolio Figure Suite (Figures 1–6 & Figure S1)
===========================================================================================
Outputs to: E:\\Post\\DynEnzyScreen\\manuscript\\figures\\nature_edition\\
  - fig1_nature.png  : 6-panel (a-f) 3U7Q encounter discovery (with 9 LOO lines) + 3-enzyme transfer
  - fig2_nature.png  : 6-panel (a-f) Nitrogenase 3U7Q shell, steric-null, J(R), ECDF & reweighting
  - fig3_nature.png  : 3-panel (a-c) Human PLA2G15 attack geometry, LEF & exact residue closure
  - fig4_nature.png  : 3-panel (a-c) Human AOX1 pose occupancy, dual-probe medians & close-frame drivers
  - fig5_nature.png  : 3-section (a-c) Cross-enzyme single-frame volatility, phase maps & bipolar drivers
  - fig6_nature.png  : 4-panel (a-d) IsPETase 8-stage pre-MD relaxation & bound-state carbonyl fields
  - figS1_nature.png : 4-panel (a-d) Explicit 5 Å and 8 Å active-site water-shell LEF ablation

De-AI Pure-Academic Standards (Origin / GraphPad Prism / PyMOL + Adobe Illustrator):
  - Pure print black (#000000) 0.75 pt L-axes, 3.0 pt outward ticks, titles, and data labels.
  - Muted print-ink ColorBrewer palette with crisp 0.50-0.60 pt black bar/marker outlines.
  - Zero pastel cards, zero rainbow-matched text numbers, zero verbose prose boxes inside plots.
  - Leaves existing ACS Catalysis manuscript/figures and DOCX files 100% untouched.
"""
from __future__ import annotations

import csv
import json
import math
import pathlib
import shutil
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

import plot_fig1_nature_deai

OUT_DIR = ROOT / "manuscript" / "figures" / "nature_edition"
OUT_DIR.mkdir(parents=True, exist_ok=True)

DETAILS = ROOT / "results" / "benchmark_v1_1" / "benchmark_details.json"
WAT_JSON = ROOT / "results" / "benchmark_v1_1" / "water_ablation_summary.json"
AUD_3U7Q = ROOT / "results" / "phase2_audits" / "audit_3u7q_sensitivity.json"
AUD_R3 = ROOT / "results" / "phase2_audits" / "audit_round3_mechanistic.json"
AUD_AOX1 = ROOT / "results" / "phase2_audits" / "audit_aox1_cofactors.json"
AUD_PLA = ROOT / "results" / "phase2_audits" / "audit_pla2g15_2d.json"
AUD_V23 = ROOT / "results" / "phase2_audits" / "audit_v23_blind_review.json"
NPZ_PLA = ROOT / "results" / "phase2_audits" / "pla2g15_2d_dist_ang.npz"
NPZ_GB = ROOT / "results" / "phase2_audits" / "3u7q_group_b_per_frame.npz"
CSV_OUTER = ROOT / "results" / "phase2_audits" / "outer_shell.csv"
PET_JSON = ROOT / "results" / "external_petase_v1" / "external_petase_mechanistic_summary.json"
PET_AUD = ROOT / "results" / "phase2_audits" / "audit_petase_details.json"

EPS = 4.0
RT310 = 0.0019872041 * 310.15

# Classic Print-Ink Academic Palette (100% unified with fig1_nature_deai.py)
BLACK = "#000000"
CHARCOAL = "#1a1a1a"
DARK_GRAY = "#4d4d4d"
MID_GRAY = "#8c8c8c"
LIGHT_GRAY = "#d9d9d9"
PALE_GRAY = "#e6e8eb"

INK_NAVY = "#2166ac"       # ColorBrewer deep blue
INK_SKY = "#92c5de"        # ColorBrewer muted light blue
INK_PALE_BLUE = "#d1e5f0"  # Soft print blue fill
INK_SAGE = "#4d9268"       # Muted academic sage green
INK_PALE_SAGE = "#cce3d4"  # Soft print sage fill
INK_VERMILION = "#c84b31"  # Print vermilion / brick red
INK_CORAL = "#e39c85"      # Muted soft terracotta
INK_PALE_SAND = "#f4d8cd"  # Soft print terracotta fill
INK_OCHRE = "#c97b2b"      # Warm academic ochre
INK_PLUM = "#6a51a3"       # Muted ColorBrewer academic purple
INK_PALE_PLUM = "#cbc3e3"  # Soft print purple fill
INK_SLATE = "#6e7f8d"      # Neutral steel-gray


def fmt_minus(s: str) -> str:
    return s.replace("-", "\u2212")


def apply_academic_rc() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8.6,
        "axes.linewidth": 0.75,
        "axes.edgecolor": BLACK,
        "axes.labelcolor": BLACK,
        "xtick.color": BLACK,
        "ytick.color": BLACK,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.major.width": 0.75,
        "ytick.major.width": 0.75,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def tag_panel(ax, letter: str, title: str = "", x_let: float = -0.14, y: float = 1.055, x_tit: float = 0.0) -> None:
    """Pure-black Nature panel letter + concise pure-black header."""
    ax.text(x_let, y, letter, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=12.2, fontweight="bold", color=BLACK)
    if title:
        ax.text(x_tit, y + 0.004, title, transform=ax.transAxes, ha="left", va="bottom",
                fontsize=9.6, fontweight="bold", color=BLACK)


def _save(fig, fname: str) -> None:
    p = OUT_DIR / fname
    fig.savefig(p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    im = Image.open(p)
    print(f"[OK] {p} ({im.size[0]} x {im.size[1]} px)")


def _bouts_outer_share(dist: np.ndarray, hit_mask: np.ndarray, outer_hit_mask: np.ndarray, min_gap: int = 5) -> list[float]:
    idx = np.flatnonzero(dist <= 4.50)
    if len(idx) == 0:
        return []
    splits = np.where(np.diff(idx) > min_gap)[0] + 1
    shares = []
    for g in np.split(idx, splits):
        nh = int(np.sum(hit_mask[g]))
        if nh > 0:
            shares.append(100.0 * float(np.sum(outer_hit_mask[g])) / nh)
    return shares


# ==============================================================================
# FIGURE 2 (De-AI Nature Edition): Nitrogenase 3U7Q 6-Panel Diagnostics (a-f)
# ==============================================================================
def make_fig2_nature(npz_gb, aud_v23: dict, outer_rows: list[dict]) -> None:
    apply_academic_rc()
    fig = plt.figure(figsize=(10.20, 8.85), dpi=300, facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.06], wspace=0.28)
    gs_l = gs[0, 0].subgridspec(3, 1, height_ratios=[1.02, 0.84, 1.02], hspace=0.46)
    gs_r = gs[0, 1].subgridspec(3, 1, height_ratios=[0.96, 0.90, 1.12], hspace=0.46)

    gb_keys = [
        ["V70A_data_md1", "V70A_data_md2", "V70A_data_md3"],
        ["DM_data_md1", "DM_data_md2", "DM_data_md3"],
        ["WT_md1", "WT_md2", "WT_md3"],
        ["H195Q_data_md1", "H195Q_data_md2", "H195Q_data_md3"],
    ]
    v_labels = ["V70A", "V70A/H195Q", "WT", "H195Q"]
    v_cols = [INK_SAGE, INK_NAVY, INK_SLATE, INK_VERMILION]
    v_fills = [INK_PALE_SAGE, INK_PALE_BLUE, PALE_GRAY, INK_PALE_SAND]

    def get_run(rk: str):
        d = npz_gb[f"{rk}_dist_A"].astype(float)
        a1 = npz_gb[f"{rk}_theta_O_deg"].astype(float)
        a2 = npz_gb[f"{rk}_theta_O1_deg"].astype(float)
        e = npz_gb[f"{rk}_E_prot_eps4"].astype(float)
        ang_ok = (a1 >= 60.0) & (a1 <= 120.0) & (a2 >= 60.0) & (a2 <= 120.0)
        return d, ang_ok, e

    # --- a: Outer-shell pass rate ---
    ax_a = fig.add_subplot(gs_l[0, 0])
    xg = np.arange(len(v_labels))
    rot_ref = aud_v23["rotational_null_group_b"]
    ax_a.axhline(47.6, color=MID_GRAY, ls="--", lw=0.85, zorder=1, label="Free SO(3) (~47.6%)")
    xtick_a = []
    for iv, (vn, keys, col, fc) in enumerate(zip(v_labels, gb_keys, v_cols, v_fills)):
        n_sh = sum(rot_ref[k]["outer"]["n_shell"] for k in keys)
        n_hi = sum(rot_ref[k]["outer"]["n_hits"] for k in keys)
        pool_p = 100.0 * n_hi / n_sh
        obs_r = [rot_ref[k]["outer"]["obs_pass_pct"] for k in keys]
        ste_r = [rot_ref[k]["outer"]["steric_2p4A_ref_pass_pct"] for k in keys]
        xtick_a.append(f"{vn}\n({n_hi}/{n_sh})")

        ax_a.bar(iv, pool_p, width=0.46, color=fc, edgecolor=BLACK, lw=0.60, zorder=2)
        offs = np.array([-0.12, 0.0, 0.12])
        ax_a.scatter(iv + offs, obs_r, s=36, color=col, edgecolor=BLACK, lw=0.60, zorder=5,
                     label="Observed MD" if iv == 1 else None)
        ax_a.scatter(iv + offs, ste_r, s=36, marker="^", facecolors="white", edgecolors=BLACK, lw=0.85, zorder=4,
                     label="Steric null (2.4 Å)" if iv == 1 else None)
        ax_a.text(iv, max(max(obs_r), pool_p) + 2.8, f"{pool_p:.1f}%",
                  ha="center", va="bottom", fontsize=8.3, color=BLACK)

    ax_a.set_xticks(xg); ax_a.set_xticklabels(xtick_a, fontsize=8.1)
    ax_a.set_ylim(0, 76); ax_a.set_ylabel("Outer pass rate (%)")
    tag_panel(ax_a, "a", "Outer-shell pass rate", x_let=-0.15)
    ax_a.legend(frameon=False, fontsize=8.0, loc="upper right", labelspacing=0.22, handletextpad=0.3)

    # --- b: Side-on angular deviation ---
    ax_b = fig.add_subplot(gs_l[1, 0])
    dm_runs = sorted(float(r["median_deviation_deg"]) for r in outer_rows if r["variant"] == "DM" and r["trajectory"] != "pooled")
    wt_runs = sorted(float(r["median_deviation_deg"]) for r in outer_rows if r["variant"] == "WT" and r["trajectory"] != "pooled")
    dm_pool_row = next(r for r in outer_rows if r["variant"] == "DM" and r["trajectory"] == "pooled")
    wt_pool_row = next(r for r in outer_rows if r["variant"] == "WT" and r["trajectory"] == "pooled")

    ax_b.axvspan(0.0, 30.0, color="#f2f6fa", alpha=1.0, zorder=0)
    ax_b.axvline(30.0, color=CHARCOAL, linestyle="--", lw=0.80, zorder=1)
    ax_b.axhline(1.0, color=LIGHT_GRAY, lw=0.65, zorder=1)
    ax_b.axhline(0.0, color=LIGHT_GRAY, lw=0.65, zorder=1)

    dm_ys = [1.0, 0.88, 1.12]
    wt_ys = [0.0, 0.0, 0.0]
    ax_b.scatter(dm_runs, dm_ys, s=42, color=INK_NAVY, edgecolor=BLACK, lw=0.65, zorder=5)
    ax_b.scatter(wt_runs, wt_ys, s=42, color=INK_SLATE, edgecolor=BLACK, lw=0.65, zorder=5)
    for val, yv, (dx, dy, va_m) in zip(dm_runs, dm_ys, [(-9, 7, "bottom"), (9, -8, "top"), (10, 6, "bottom")]):
        ax_b.annotate(f"{val:.1f}°", (val, yv), xytext=(dx, dy), textcoords="offset points",
                      ha="center", va=va_m, fontsize=8.2, color=BLACK)
    for val, yv, (dx, dy, va_m) in zip(wt_runs, wt_ys, [(-4, 7, "bottom"), (2, -10, "top"), (0, 7, "bottom")]):
        ax_b.annotate(f"{val:.1f}°", (val, yv), xytext=(dx, dy), textcoords="offset points",
                      ha="center", va=va_m, fontsize=8.2, color=BLACK)
    ax_b.text(15.0, -0.54, "≤30° window", ha="center", va="bottom", fontsize=8.0, color=DARK_GRAY)
    ax_b.set_xlim(-2.0, 90.0); ax_b.set_xticks([0, 15, 30, 45, 60, 75, 90])
    ax_b.set_ylim(-0.64, 1.64); ax_b.set_yticks([0.0, 1.0])
    ax_b.set_yticklabels([f"WT\n({wt_pool_row['hits']}/{wt_pool_row['frames']})",
                          f"V70A/H195Q\n({dm_pool_row['hits']}/{dm_pool_row['frames']})"], fontsize=8.1)
    ax_b.set_xlabel("Outer-shell median $\\Delta\\theta_{\\mathrm{side}}$ (°)")
    tag_panel(ax_b, "b", "Side-on angular deviation", x_let=-0.15)

    # --- c: Outer-shell hit share ---
    ax_c = fig.add_subplot(gs_l[2, 0])
    xtick_c = []
    for iv, (vn, keys, col, fc) in enumerate(zip(v_labels, gb_keys, v_cols, v_fills)):
        tot_h, out_h, run_sh, bout_sh_all = 0, 0, [], []
        for rk in keys:
            d, ang_ok, _ = get_run(rk)
            hit = (d <= 4.50) & ang_ok
            ohit = (d > 4.15) & hit
            nh, no = int(np.sum(hit)), int(np.sum(ohit))
            tot_h += nh; out_h += no
            run_sh.append(100.0 * no / nh)
            bout_sh_all.extend(_bouts_outer_share(d, hit, ohit, min_gap=5))
        pool_sh = 100.0 * out_h / tot_h
        bout_mean = float(np.mean(bout_sh_all))
        xtick_c.append(f"{vn}\n({out_h}/{tot_h})")
        ax_c.bar(iv, pool_sh, width=0.46, color=fc, edgecolor=BLACK, lw=0.60, zorder=2,
                 label="Frame-weighted" if iv == 0 else None)
        offs = np.array([-0.12, 0.0, 0.12])
        ax_c.scatter(iv + offs, run_sh, s=36, color=col, edgecolor=BLACK, lw=0.60, zorder=5)
        ax_c.scatter([iv], [bout_mean], s=44, marker="s", facecolors="white", edgecolors=BLACK, lw=1.05, zorder=6,
                     label="Encounter-weighted" if iv == 0 else None)
        ax_c.text(iv, max(max(run_sh), pool_sh, bout_mean) + 3.0, f"{pool_sh:.1f}%",
                  ha="center", va="bottom", fontsize=8.3, color=BLACK)

    ax_c.set_xticks(xg); ax_c.set_xticklabels(xtick_c, fontsize=8.1)
    ax_c.set_ylim(0, 115); ax_c.set_ylabel("Outer share of hits (%)")
    tag_panel(ax_c, "c", "Outer-shell hit share", x_let=-0.15)
    ax_c.legend(frameon=False, fontsize=8.0, loc="lower right", handletextpad=0.3)

    # --- d: Cumulative occupancy J(R) ---
    ax_d = fig.add_subplot(gs_r[0, 0])
    rs_grid = np.round(np.arange(4.15, 4.66, 0.05), 2)
    ax_d.axvspan(4.50, 4.65, color="#f5f6f7", alpha=1.0, zorder=0, label="Post-hoc >4.50 Å")
    ax_d.axvline(4.50, color=BLACK, ls="--", lw=0.85, zorder=2)

    jr_at_4p50: dict[str, float] = {}
    for vn, disp_n, keys, col in [("V70A", "V70A", gb_keys[0], INK_SAGE), ("DM", "V70A/H195Q", gb_keys[1], INK_NAVY), ("WT", "WT", gb_keys[2], INK_SLATE)]:
        d_all, a_all = [], []
        for rk in keys:
            d, ang_ok, _ = get_run(rk)
            d_all.append(d); a_all.append(ang_ok)
            ax_d.plot(rs_grid, [100.0 * float(np.mean((d <= r) & ang_ok)) for r in rs_grid],
                      color=col, lw=0.70, alpha=0.35, zorder=3)
        dc, ac = np.concatenate(d_all), np.concatenate(a_all)
        jr_pool = [100.0 * float(np.mean((dc <= r) & ac)) for r in rs_grid]
        jr_at_4p50[vn] = 100.0 * float(np.mean((dc <= 4.50) & ac))
        ax_d.plot(rs_grid, jr_pool, "-o", markersize=3.6, markeredgecolor=BLACK, markeredgewidth=0.45,
                  color=col, lw=1.60, label=f"{disp_n} pooled", zorder=5)

    ax_d.annotate(f"4.50 Å ({jr_at_4p50['V70A']:.2f}% vs {jr_at_4p50['DM']:.2f}%)",
                  xy=(4.50, 0.5 * (jr_at_4p50["V70A"] + jr_at_4p50["DM"])), xytext=(4.20, 6.7),
                  fontsize=8.2, color=BLACK,
                  arrowprops=dict(arrowstyle="-", color=BLACK, lw=0.65))
    ax_d.set_xlim(4.14, 4.66); ax_d.set_ylim(0, 12.6)
    ax_d.set_xlabel("Distance cutoff $R$ (Å)"); ax_d.set_ylabel("Joint occupancy $J(R)$ (%)")
    tag_panel(ax_d, "d", "Cumulative occupancy", x_let=-0.14)
    ax_d.legend(frameon=False, fontsize=8.0, loc="upper left", ncol=2, columnspacing=0.6)

    # --- e: Hit-distance ECDF ---
    ax_e = fig.add_subplot(gs_r[1, 0])
    ax_e.axvline(4.15, color=BLACK, ls="--", lw=0.85, zorder=2)
    ax_e.text(4.135, 0.90, "4.15 Å", ha="right", va="center", fontsize=8.2, color=BLACK)

    for vn, disp_n, keys, col, ls_r in [("V70A", "V70A", gb_keys[0], INK_SAGE, "-"), ("DM", "V70A/H195Q", gb_keys[1], INK_NAVY, "-"), ("WT", "WT", gb_keys[2], INK_SLATE, ":")]:
        nh_runs = [int(np.sum((get_run(rk)[0] <= 4.50) & get_run(rk)[1])) for rk in keys]
        n_lo, n_hi = min(nh_runs), max(nh_runs)
        for idx_k, rk in enumerate(keys):
            d, ang_ok, _ = get_run(rk)
            hd = np.sort(d[(d <= 4.50) & ang_ok])
            y_cdf = np.arange(1, len(hd) + 1) / len(hd)
            ax_e.step(hd, y_cdf, where="post", color=col, lw=1.40 if vn != "WT" else 1.15,
                      ls=ls_r, alpha=0.90, label=f"{disp_n} ($n$ = {n_lo}–{n_hi})" if idx_k == 0 else None)

    ax_e.set_xlim(3.40, 4.52); ax_e.set_ylim(0, 1.05)
    ax_e.set_xlabel("Aligned Fe2–C distance $d$ (Å)"); ax_e.set_ylabel("Cumulative hit fraction")
    tag_panel(ax_e, "e", "Hit-distance distribution", x_let=-0.14)
    ax_e.legend(frameon=False, fontsize=8.0, loc="upper left", labelspacing=0.22)

    # --- f: Shell-stratified electric field ---
    ax_f = fig.add_subplot(gs_r[2, 0])
    subsets = [
        ("All hits", lambda d, a: (d <= 4.50) & a),
        ("Inner ≤4.15 Å", lambda d, a: (d <= 4.15) & a),
        ("Outer 4.15–4.50 Å", lambda d, a: (d > 4.15) & (d <= 4.50) & a),
    ]
    xs_f = np.arange(len(subsets))
    wf = 0.33
    sub_counts = [[0, 0] for _ in subsets]

    for iv_f, (vn, keys, col, fc, shift) in enumerate([
        ("V70A", gb_keys[0], INK_SAGE, INK_PALE_SAGE, -wf / 2),
        ("V70A/H195Q", gb_keys[1], INK_NAVY, INK_PALE_BLUE, +wf / 2),
    ]):
        fw_means, eq_pre_means, bout_means = [], [], []
        hit_d_list, hit_e_list, run_w_list, bout_w_list = [], [], [], []
        for rk in keys:
            d_r, ang_r, e_r = get_run(rk)
            hit_r = (d_r <= 4.50) & ang_r
            nh_r = int(np.sum(hit_r))
            ix_p = np.flatnonzero(d_r <= 4.50)
            b_id = np.zeros(len(d_r), dtype=int)
            b_id[ix_p] = np.cumsum(np.r_[True, np.diff(ix_p) > 5])
            wb_r = 1.0 / np.bincount(b_id[hit_r])[b_id[hit_r]]
            wr_r = np.full(nh_r, 1.0 / nh_r, dtype=float)
            hit_d_list.append(d_r[hit_r]); hit_e_list.append(e_r[hit_r])
            run_w_list.append(wr_r); bout_w_list.append(wb_r)

        hd_all = np.concatenate(hit_d_list); he_all = np.concatenate(hit_e_list)
        rw_all = np.concatenate(run_w_list); bw_all = np.concatenate(bout_w_list)

        for isub, (_, mfn) in enumerate(subsets):
            vals_cat = []
            for idx_r, rk in enumerate(keys):
                d, ang_ok, e = get_run(rk)
                ev = e[mfn(d, ang_ok)]
                vals_cat.append(ev)
                ax_f.scatter([isub + shift + (idx_r - 1) * 0.055], [float(np.mean(ev))],
                             s=28, color=col, edgecolor=BLACK, lw=0.55, zorder=5)
            vc = np.concatenate(vals_cat)
            sub_counts[isub][iv_f] = len(vc)
            fw_means.append(float(np.mean(vc)))
            sm_mask = np.ones(len(hd_all), dtype=bool) if isub == 0 else (hd_all <= 4.15 if isub == 1 else hd_all > 4.15)
            eq_pre_means.append(float(np.average(he_all[sm_mask], weights=rw_all[sm_mask])))
            bout_means.append(float(np.average(he_all[sm_mask], weights=bw_all[sm_mask])))

        ax_f.bar(xs_f + shift, fw_means, width=wf, color=fc, edgecolor=BLACK, lw=0.60, zorder=2, label=f"{vn} frame")
        ax_f.scatter(xs_f + shift - 0.045, eq_pre_means, s=38, marker="D", facecolors="white", edgecolors=BLACK, lw=0.95, zorder=6,
                     label="Equal-run" if iv_f == 1 else None)
        ax_f.scatter(xs_f + shift + 0.045, bout_means, s=40, marker="s", facecolors=INK_VERMILION, edgecolors=BLACK, lw=0.70, zorder=7,
                     label="Encounter" if iv_f == 1 else None)

    ax_f.axhline(0, color=BLACK, lw=0.65)
    ax_f.set_xticks(xs_f)
    ax_f.set_xticklabels([f"{subsets[i][0]}\n({sub_counts[i][0]} vs {sub_counts[i][1]})" for i in range(len(subsets))], fontsize=8.1)
    ax_f.set_ylim(-9.8, 7.2)
    ax_f.set_yticks([-7.5, -5.0, -2.5, 0.0, 2.5, 5.0])
    ax_f.set_yticklabels(["\u22127.5", "\u22125.0", "\u22122.5", "0.0", "2.5", "5.0"])
    ax_f.set_ylabel("Protein $E_\\parallel$ (MV/cm)")
    tag_panel(ax_f, "f", "Shell-stratified electric field", x_let=-0.14)
    ax_f.legend(frameon=False, fontsize=8.0, loc="lower center", ncol=2, columnspacing=0.7, handletextpad=0.25)

    _save(fig, "fig2_nature.png")


# ==============================================================================
# FIGURE 3 (De-AI Nature Edition): Human PLA2G15 3-Panel Mechanism (a-c)
# ==============================================================================
def make_fig3_nature(systems: dict, aud_pla: dict, npz_pla, aud_v23: dict) -> None:
    apply_academic_rc()
    sids = ["PLA2G15_DPG_md1", "PLA2G15_R22_md1", "PLA2G15_B23_md1", "PLA2G15_B23_md2"]
    short = ["DPG\n(sn-1)", "R22\n(sn-2)", "B23_1\n(sn-3')", "B23_2\n(sn-3')"]
    cols = [INK_NAVY, INK_SKY, INK_CORAL, INK_VERMILION]

    fig = plt.figure(figsize=(10.40, 4.30), dpi=300, facecolor="white")
    gs = fig.add_gridspec(1, 4, width_ratios=[1.16, 1.00, 0.14, 1.24], wspace=0.34)

    ax = fig.add_subplot(gs[0, 0])
    # Restrained academic shading: pale neutral blue NAC box + subtle sand 2.9-3.1 A band
    ax.add_patch(plt.Rectangle((2.5, 90.0), 1.0, 30.0, facecolor="#eef4f8", edgecolor="none", zorder=0))
    ax.axvspan(2.90, 3.10, color="#f6efe2", alpha=0.85, zorder=0)
    ax.axvline(3.5, color=CHARCOAL, linestyle="--", lw=0.75, zorder=1)
    ax.axhline(90.0, color=CHARCOAL, linestyle="--", lw=0.75, zorder=1)
    ax.text(3.00, 27.5, "2.9–3.1 Å", ha="center", va="bottom", fontsize=7.9, color=DARK_GRAY, zorder=6)

    for sid, lbl, c in zip(sids, short, cols):
        dd, aa = npz_pla[f"{sid}_dist"], npz_pla[f"{sid}_ang"]
        ax.scatter(dd[::4], aa[::4], s=4.5, color=c, alpha=0.18, edgecolors="none", zorder=2)
        ap = aud_pla[sid]
        d_obj, a_obj = ap["dist_summary_A"], ap["ang_summary_deg"]
        d_med, d_lo, d_hi = d_obj["median"], d_obj["p25"], d_obj["p75"]
        a_med, a_lo, a_hi = a_obj["median"], a_obj["p25"], a_obj["p75"]
        ax.errorbar(d_med, a_med, xerr=[[d_med - d_lo], [d_hi - d_med]], yerr=[[a_med - a_lo], [a_hi - a_med]],
                    fmt="o", markersize=6.6, color=c, ecolor=BLACK, elinewidth=0.95, capsize=2.4,
                    markeredgecolor=BLACK, markeredgewidth=0.65, zorder=5)
        offs = {"PLA2G15_DPG_md1": (12, 14), "PLA2G15_R22_md1": (13, -16),
                "PLA2G15_B23_md1": (-28, -40), "PLA2G15_B23_md2": (-52, -24)}[sid]
        ax.annotate(f"{lbl.splitlines()[0]} ({ap['nac_pct']:.1f}%)", (d_med, a_med), xytext=offs, textcoords="offset points",
                    fontsize=8.1, color=BLACK, arrowprops=dict(arrowstyle="-", color=BLACK, lw=0.55), zorder=6)

    ax.text(2.55, 109.0, "NAC ($d \\leq 3.5$ Å, 90°–120°)", fontsize=8.0, color=BLACK)
    ax.set_xlim(2.5, 4.65); ax.set_ylim(25.0, 118.0)
    ax.set_xlabel("$d(\\mathrm{Ser165:O\\gamma\\cdots C_{carb}})$ (Å)")
    ax.set_ylabel("Attack angle $\\theta(\\mathrm{O\\gamma\\cdots C=O})$ (°)")
    tag_panel(ax, "a", "Attack geometry", x_let=-0.16)

    ax2 = fig.add_subplot(gs[0, 1])
    x = np.arange(len(sids)); w = 0.35
    att_s = [systems[s]["evaluation"]["lef_axes"]["attack_OG_to_C"]["clean_frames_E_parallel_MV_cm"] for s in sids]
    co_s  = [systems[s]["evaluation"]["lef_axes"]["carbonyl_C_to_O"]["clean_frames_E_parallel_MV_cm"] for s in sids]
    att_med = [d["median"] / EPS for d in att_s]
    att_err = [[(d["median"] - d["p25"]) / EPS for d in att_s], [(d["p75"] - d["median"]) / EPS for d in att_s]]
    co_med  = [d["median"] / EPS for d in co_s]
    co_err  = [[(d["median"] - d["p25"]) / EPS for d in co_s], [(d["p75"] - d["median"]) / EPS for d in co_s]]

    ax2.bar(x - w / 2, att_med, w, yerr=att_err, capsize=2.3, error_kw=dict(lw=0.85, capthick=0.85, ecolor=BLACK),
            color=INK_NAVY, edgecolor=BLACK, lw=0.55, label="Attack ($\\mathrm{O\\gamma\\to C}$)")
    ax2.bar(x + w / 2, co_med,  w, yerr=co_err,  capsize=2.3, error_kw=dict(lw=0.85, capthick=0.85, ecolor=BLACK),
            color=INK_VERMILION, edgecolor=BLACK, lw=0.55, label="Carbonyl ($\\mathrm{C\\to O}$)")
    for xi, v, lo in zip(x + w / 2, co_med, co_err[0]):
        ax2.text(xi, v - lo - 0.5, fmt_minus(f"{v:.1f}"), ha="center", va="top", fontsize=8.1, color=BLACK)
    ax2.axhline(0, color=BLACK, lw=0.65)
    ax2.set_xticks(x); ax2.set_xticklabels(short, fontsize=8.1)
    ax2.set_ylim(-24.8, 3.0)
    ax2.set_yticks([-20, -15, -10, -5, 0])
    ax2.set_yticklabels(["\u221220", "\u221215", "\u221210", "\u22125", "0"])
    ax2.set_ylabel("Protein $E_\\parallel$ (MV/cm)")
    tag_panel(ax2, "b", "Projected electric field", x_let=-0.20)
    ax2.legend(frameon=False, fontsize=8.1, loc="lower left")

    ax3 = fig.add_subplot(gs[0, 3])
    pla_bb = aud_v23["bb_sc_pla2g15"]
    dpg_res = pla_bb["PLA2G15_DPG_md1"]["residues"]
    ash_bb_pct = round(100.0 * dpg_res["ASH13"]["bb_mean"] / dpg_res["ASH13"]["whole_mean"])
    met_bb_pct = round(100.0 * dpg_res["MET166"]["bb_mean"] / dpg_res["MET166"]["whole_mean"])
    key_res = ["ASH13", "MET166", "ASP327", "HID359", "ARG214", "HIE164", "OTHER"]
    disp_lbls = [f"ASH13 ({ash_bb_pct}% BB)", f"MET166 ({met_bb_pct}% BB)", "ASP327", "HID359", "ARG214", "HIE164", "Other res."]
    yy = np.arange(len(key_res)); h = 0.19
    for off, sid, lbl, c in zip((-1.5 * h, -0.5 * h, 0.5 * h, 1.5 * h), sids, short, cols):
        rmap = aud_pla[sid]["carbonyl_oxyanion_residues_eps4"]
        vals = [rmap[r]["all_clean_eps4_mean"] for r in key_res[:-1]] + [pla_bb[sid]["other_included_residues_mean"]]
        bars_p = ax3.barh(yy + off, vals, h, color=c, edgecolor=BLACK, lw=0.45, label=lbl.splitlines()[0])
        bars_p[-1].set_hatch("//")
    ax3.axvline(0, color=BLACK, lw=0.65)
    ax3.axhline(5.5, color=MID_GRAY, ls="--", lw=0.65)
    ax3.set_yticks(yy); ax3.set_yticklabels(disp_lbls, fontsize=8.1); ax3.invert_yaxis()
    ax3.set_xlim(-8.0, 5.0)
    ax3.set_xticks([-7.5, -5.0, -2.5, 0.0, 2.5, 5.0])
    ax3.set_xticklabels(["\u22127.5", "\u22125.0", "\u22122.5", "0.0", "2.5", "5.0"])
    ax3.set_xlabel("Whole-residue mean $E_\\parallel(\\mathrm{C\\to O})$ (MV/cm)")
    tag_panel(ax3, "c", "Residue contributions", x_let=-0.30)
    ax3.legend(frameon=False, fontsize=8.0, loc="upper right", labelspacing=0.2)

    _save(fig, "fig3_nature.png")


# ==============================================================================
# FIGURE 4 (De-AI Nature Edition): Human AOX1 3-Panel Branching & Dual-Probe (a-c)
# ==============================================================================
def make_fig4_nature(systems: dict, aud_aox: dict, aud_v23: dict) -> None:
    apply_academic_rc()
    sids = ["AOX1_ERL_md1", "AOX1_ETH_md1", "AOX1_E2M_md1", "AOX1_ERL_tail_md1", "AOX1_E2M_tail_md1", "AOX1_ETH_tail_md1"]
    short = ["ERL\nhead", "ETH*\nhead", "E2M\nhead", "ERL\ntail", "E2M\ntail", "ETH*\ntail"]
    cols = [LIGHT_GRAY, LIGHT_GRAY, LIGHT_GRAY, INK_VERMILION, INK_SLATE, INK_OCHRE]

    fig = plt.figure(figsize=(10.40, 4.30), dpi=300, facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.16, 1.24, 1.14], wspace=0.36)

    ax = fig.add_subplot(gs[0, 0])
    x = np.arange(len(sids))
    nacs = [next(iter(systems[s]["evaluation"]["nac_channels"].values()))["nac_pct"] for s in sids]
    dg300 = [aud_aox[s]["dG_conf_300K_kcal"] for s in sids]
    bars = ax.bar(x, nacs, color=cols, edgecolor=BLACK, lw=0.55)
    bars[5].set_hatch("//")
    ax.axvline(2.5, color=MID_GRAY, linestyle="--", lw=0.75)
    ax.text(1.0, 29.2, "Preset head\n(all 0%)", ha="center", va="top", fontsize=8.1, color=DARK_GRAY)
    ax.text(4.0, 29.2, "Tail-in pose\n(ETH* = control)", ha="center", va="top", fontsize=8.1, color=BLACK)
    for xi, v, dg in zip(x, nacs, dg300):
        lbl_v = f"{v:.1f}%" if v >= 1 else (f"{v:.2f}%" if v > 0 else "0%")
        dg_txt = f"\n({dg:.2f})" if dg is not None else ""
        x_sh = -0.07 if xi == 4 else (0.07 if xi == 5 else 0.0)
        ax.text(xi + x_sh, v + 0.5, lbl_v + dg_txt, ha="center", va="bottom", fontsize=8.1, color=BLACK)
    ax.set_xticks(x); ax.set_xticklabels(short, fontsize=8.1)
    ax.set_ylim(0, 31.5); ax.set_ylabel("Window occupancy (%)")
    tag_panel(ax, "a", "Pose occupancy", x_let=-0.16)

    ax2 = fig.add_subplot(gs[0, 1])
    tails = ["AOX1_ERL_tail_md1", "AOX1_E2M_tail_md1", "AOX1_ETH_tail_md1"]
    t_lbl = ["ERL_t\n($n$ = 442)", "E2M_t\n($n$ = 2†)", "ETH_t*\n($n$ = 25)"]
    xt = np.arange(len(tails)); w = 0.19

    mid_p = [aud_aox[s]["axes"]["alkyne_SO_to_CET"]["protein_only_nac_eps4"]["median"] for s in tails]
    mid_c = [aud_aox[s]["axes"]["alkyne_SO_to_CET"]["with_cofactors_nac_eps4"]["median"] for s in tails]
    cet_p = [aud_aox[s]["axes"]["alkyne_probe_CET"]["protein_only_nac_eps4"]["median"] for s in tails]
    cet_c = [aud_aox[s]["axes"]["alkyne_probe_CET"]["with_cofactors_nac_eps4"]["median"] for s in tails]

    for xi in (0, 2):
        ax2.bar(xi - 1.5 * w, mid_p[xi], w, color=INK_PALE_SAND, edgecolor=BLACK, lw=0.50, label="Midpoint (prot)" if xi == 0 else None)
        ax2.bar(xi - 0.5 * w, mid_c[xi], w, color=INK_VERMILION, edgecolor=BLACK, lw=0.50, label="Midpoint (+cof)" if xi == 0 else None)
        ax2.bar(xi + 0.5 * w, cet_p[xi], w, color=INK_SKY,       edgecolor=BLACK, lw=0.50, label="CET (prot)" if xi == 0 else None)
        ax2.bar(xi + 1.5 * w, cet_c[xi], w, color=INK_NAVY,      edgecolor=BLACK, lw=0.50, hatch="//", label="CET (+cof)" if xi == 0 else None)
        ax2.text(xi - 0.55 * w, mid_c[xi] + 0.22, f"{mid_c[xi]:.2f}", ha="center", va="bottom", fontsize=8.0, color=BLACK)
        ax2.text(xi + 1.55 * w, cet_c[xi] + 0.22, f"{cet_c[xi]:.2f}", ha="center", va="bottom", fontsize=8.0, color=BLACK)

    e2m_recs = aud_v23["aox1_tail_details"]["AOX1_E2M_tail_md1"]["per_hit_records"]
    for x_pt, pts, col_pt in [
        (1 - 1.5 * w, [r["mid_prot_only"] for r in e2m_recs], INK_PALE_SAND),
        (1 - 0.5 * w, [r["mid_with_cof"] for r in e2m_recs], INK_VERMILION),
        (1 + 0.5 * w, [r["cet_prot_only"] for r in e2m_recs], INK_SKY),
        (1 + 1.5 * w, [r["cet_with_cof"] for r in e2m_recs], INK_NAVY),
    ]:
        ax2.plot([x_pt, x_pt], pts, color=CHARCOAL, lw=1.0, zorder=4)
        ax2.scatter([x_pt, x_pt], pts, s=26, color=col_pt, edgecolor=BLACK, lw=0.65, zorder=5)
    ax2.text(1 + 0.8 * w, 7.25, "$n$ = 2†", ha="center", va="bottom", fontsize=8.1, color=BLACK)

    ax2.axhline(0, color=BLACK, lw=0.65)
    ax2.set_xticks(xt); ax2.set_xticklabels(t_lbl, fontsize=8.1)
    ax2.set_ylim(-0.6, 9.6); ax2.set_ylabel("Window median $E_\\parallel$ (MV/cm)")
    tag_panel(ax2, "b", "Dual-probe field medians", x_let=-0.15)
    ax2.legend(frameon=False, fontsize=7.9, loc="upper left", ncol=2, columnspacing=0.5, handletextpad=0.25)

    ax3 = fig.add_subplot(gs[0, 2])
    key_res = ["ARG921", "ARG848", "GLU882", "GLY808", "LYS893", "FES1339*", "LYS779", "GLU1270"]
    yy = np.arange(len(key_res)); h = 0.25
    for off, sid, col, lbl in zip((-h, 0.0, h), tails, [INK_VERMILION, INK_SLATE, INK_OCHRE], ["ERL_t", "E2M_t", "ETH_t*"]):
        full_map = systems[sid]["evaluation"]["lef_axes"]["alkyne_SO_to_CET"]["residue_mean_close_clean_MV_cm"]
        vals = [full_map[r.rstrip("*")] / EPS for r in key_res]
        bars_c = ax3.barh(yy + off, vals, h, color=col, edgecolor=BLACK, lw=0.45, label=lbl)
        bars_c[5].set_hatch("//")
    ax3.axvline(0, color=BLACK, lw=0.65)
    ax3.set_yticks(yy); ax3.set_yticklabels(key_res, fontsize=8.1); ax3.invert_yaxis()
    ax3.set_xlim(-9.2, 6.0)
    ax3.set_xticks([-5, 0, 5])
    ax3.set_xticklabels(["\u22125", "0", "5"])
    ax3.set_xlabel("Close-frame mean $E_\\parallel$ (MV/cm)")
    tag_panel(ax3, "c", "Close-frame residue fields", x_let=-0.24)
    ax3.legend(frameon=False, fontsize=8.0, loc="upper left")

    _save(fig, "fig4_nature.png")


# ==============================================================================
# FIGURE 5 (De-AI Nature Edition): Cross-Enzyme Volatility, Phase Maps & Drivers
# ==============================================================================
def make_fig5_nature(systems: dict, aud_pla: dict, aud_3u7q: dict, aud_v23: dict) -> None:
    apply_academic_rc()
    fam_cols = {"PLA2G15": INK_NAVY, "AOX1": INK_VERMILION, "3U7Q_Nitrogenase": INK_SAGE}
    ok_ids = [sid for sid, rec in systems.items() if rec["status"] == "ok"]

    fig = plt.figure(figsize=(10.65, 8.60), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.18, 0.94], width_ratios=[1.04, 1.32], hspace=0.44, wspace=0.26)

    # --- a: Single-frame hit probability ---
    ax_a = fig.add_subplot(gs[0, 0])
    y_pos = np.arange(len(ok_ids))
    nac_vals, q_mins, q_maxs, cols, labels, static_flags = [], [], [], [], [], []
    for sid in ok_ids:
        rec = systems[sid]
        fam = rec["family"]
        ev = rec["evaluation"]
        _, ch = next(iter(ev["nac_channels"].items()))
        if fam == "PLA2G15":
            val = aud_pla[sid]["nac_pct"]
            qs = aud_pla[sid]["quarters_nac_pct"]
            st_f = bool(ch["static_frame0_is_nac"])
        elif fam == "AOX1":
            val = ch["nac_pct"]
            qs = aud_v23["aox1_quarters"][sid]
            st_f = bool(ch["static_frame0_is_nac"])
        else:
            a3 = aud_3u7q[sid]
            sd = a3["symmetry_definitions"]["dual_sym_60_120"]
            val = round(100.0 * sd["nac_count"] / a3["n_frames"], 2)
            qs = [q["dual60_120_nac_pct"] for q in a3["quarters_convergence"]]
            u7q_key = sid.replace("3U7Q_E2_", "") if "WT_" in sid else sid
            st_f = bool(aud_v23["unified_3u7q_runs"][u7q_key]["frame0_is_dual60"])
        nac_vals.append(val); q_mins.append(min(qs)); q_maxs.append(max(qs))
        static_flags.append(st_f)
        cols.append(fam_cols[fam])
        short = (sid.replace("PLA2G15_", "PLA:").replace("AOX1_", "AOX:").replace("3U7Q_E2_", "3U7Q:")
                 .replace("_md1", "").replace("_md2", "_2").replace("_md3", "_3"))
        if "ETH" in sid:
            short += "*"
        labels.append(short)

    ax_a.barh(y_pos, nac_vals, color=cols, edgecolor=BLACK, linewidth=0.50)
    for idx, (val, qlo, qhi) in enumerate(zip(nac_vals, q_mins, q_maxs)):
        if qhi > 0:
            ax_a.plot([qlo, qhi], [idx, idx], color=BLACK, lw=1.0, zorder=4)
            ax_a.plot([qlo, qlo], [idx - 0.18, idx + 0.18], color=BLACK, lw=0.85, zorder=4)
            ax_a.plot([qhi, qhi], [idx - 0.18, idx + 0.18], color=BLACK, lw=0.85, zorder=4)

    prev_fam = None
    for idx, sid in enumerate(ok_ids):
        fam = systems[sid]["family"]
        if prev_fam is not None and fam != prev_fam:
            ax_a.axhline(idx - 0.5, color=LIGHT_GRAY, linestyle="--", linewidth=0.70)
        prev_fam = fam
    ax_a.set_yticks(y_pos); ax_a.set_yticklabels(labels, fontsize=8.0); ax_a.invert_yaxis()
    ax_a.set_xlabel("Single-frame hit probability $p_i$ (%)")
    ax_a.set_xlim(0, 90.0)
    tag_panel(ax_a, "a", "Single-frame hit probability", x_let=-0.24, y=1.15)

    for idx, (val, qhi, is_st) in enumerate(zip(nac_vals, q_maxs, static_flags)):
        marker = "[F0]" if is_st else ""
        mcol = INK_VERMILION if is_st else BLACK
        ax_a.text(max(val, qhi) + 0.9, idx, f"{val:.1f}% {marker}".rstrip(), va="center", fontsize=8.0,
                  color=mcol, fontweight="bold" if is_st else "normal")

    ch_dpg = next(iter(systems["PLA2G15_DPG_md1"]["evaluation"]["nac_channels"].values()))
    p_dpg = ch_dpg["nac_count"] / systems["PLA2G15_DPG_md1"]["evaluation"]["n_frames"]
    ch_erl = next(iter(systems["AOX1_ERL_tail_md1"]["evaluation"]["nac_channels"].values()))
    p_erl = ch_erl["nac_count"] / systems["AOX1_ERL_tail_md1"]["evaluation"]["n_frames"]
    p_a67 = aud_3u7q["3U7Q_E2_A67_md1"]["symmetry_definitions"]["dual_sym_60_120"]["nac_count"] / aud_3u7q["3U7Q_E2_A67_md1"]["n_frames"]
    miss_ge1 = 100.0 * (1.0 - p_dpg * p_erl * p_a67)
    miss_all3 = 100.0 * ((1.0 - p_dpg) * (1.0 - p_erl) * (1.0 - p_a67))

    ax_a.text(
        0.985, 0.81,
        f"[F0] = Frame-0 hit (0/3 high-$p_i$)\nMiss ≥1 of 3: {miss_ge1:.2f}%\nMiss all 3: {miss_all3:.2f}%\nWhiskers: Q1–Q4 range",
        transform=ax_a.transAxes, ha="right", va="top", fontsize=7.9, color=CHARCOAL,
    )

    # --- b: Family-faceted phase maps ---
    b_gs = gs[0, 1].subgridspec(1, 3, wspace=0.18)
    facets = [
        ("PLA2G15", "PLA2G15\n(O$\\gamma$→C, prot)", (-13.2, -3.5), [-10, -5], {
            "DPG_md1": (6, -3), "R22_md1": (6, -12), "B23_md1": (6, 7), "B23_md2": (6, -14),
        }),
        ("AOX1", "AOX1\n(□ head C2, ○ SO→CET)", (-10.5, 14.5), [-10, 0, 10], {
            "ERL_md1": (-10, -14), "E2M_md1": (-14, -14), "ETH_md1": (-10, 9),
            "ERL_tail_md1": (5, -4), "ETH_tail_md1": (5, -2), "E2M_tail_md1": (5, -3),
        }),
        ("3U7Q_Nitrogenase", "3U7Q\n(CO$_2$:C, prot)", (-10.6, 8.2), [-10, 0], {
            "A67_md1": (-34, -14), "WT_md1": (-22, -13), "DM_md2": (10, -2),
            "DM_md1": (6, -4), "WT_md2": (6, -4), "WT_md3": (6, 6), "Q192_md1": (-10, -14),
        }),
    ]
    for f_idx, (fam, f_title, xlims, xticks_f, offs) in enumerate(facets):
        ax_f = fig.add_subplot(b_gs[0, f_idx])
        col = fam_cols[fam]
        for sid in ok_ids:
            rec = systems[sid]
            if rec["family"] != fam:
                continue
            ev = rec["evaluation"]
            _, ch = next(iter(ev["nac_channels"].items()))
            _, ax1 = next(iter(ev["lef_axes"].items()))
            short = (sid.replace("PLA2G15_", "").replace("AOX1_", "").replace("3U7Q_E2_", "")
                     .replace("_md1", "").replace("_md2", "_2").replace("_md3", "_3").replace("_tail", "_t"))
            key_off = sid.replace("PLA2G15_", "").replace("AOX1_", "").replace("3U7Q_E2_", "")
            dx, dy = offs.get(key_off, (5, 2))
            mk = "s" if (fam == "AOX1" and "tail" not in sid) else "o"

            if fam == "3U7Q_Nitrogenase":
                a3 = aud_3u7q[sid]; sd = a3["symmetry_definitions"]["dual_sym_60_120"]
                f_d = sd["nac_count"] / a3["n_frames"]
                x, y = sd["E_prot_only_eps4_nac_median"], -RT310 * math.log(f_d)
                ax_f.scatter([x], [y], s=46, marker=mk, color=col, edgecolor=BLACK, lw=0.65, zorder=4)
            else:
                dg = ch["dG_conf_kcal"]
                e_src = ax1.get("nac_frames_E_parallel_MV_cm")
                fb_src = ax1.get("clean_frames_E_parallel_MV_cm") or ax1["all_frames_E_parallel_MV_cm"]
                if dg is not None and e_src and e_src["median"] is not None:
                    x, y = e_src["median"] / EPS, dg
                    ax_f.scatter([x], [y], s=46, marker=mk, color=col, edgecolor=BLACK, lw=0.65, zorder=4)
                elif fb_src["median"] is not None:
                    x, y = fb_src["median"] / EPS, 5.2
                    ax_f.scatter([x], [y], s=46, marker=mk, facecolors="white", edgecolors=col, lw=1.35, zorder=4)
                else:
                    continue
            ax_f.annotate(short, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=8.0, color=BLACK,
                          arrowprops=dict(arrowstyle="-", color=BLACK, lw=0.50) if abs(dx) > 15 or abs(dy) > 10 else None, zorder=5)

        ax_f.axhline(5.2, color=MID_GRAY, linestyle=":", lw=0.75)
        ax_f.axvline(0.0, color=MID_GRAY, linestyle=":", lw=0.75)
        ax_f.set_xlim(*xlims); ax_f.set_ylim(-0.2, 5.95)
        ax_f.set_xticks(xticks_f)
        ax_f.set_xticklabels([fmt_minus(str(t)) for t in xticks_f])
        ax_f.set_title(f_title, fontsize=8.2, fontweight="bold", color=BLACK, pad=4)
        ax_f.set_xlabel("$E_\\parallel$ (MV/cm)")
        if f_idx == 0:
            ax_f.set_ylabel("$-RT\\ln f$ (kcal/mol, 310 K)")
            tag_panel(ax_f, "b", "Occupancy–field maps", x_let=-0.26, y=1.15, x_tit=0.0)
            ax_f.scatter([], [], s=34, color=CHARCOAL, edgecolor=BLACK, lw=0.6, label="Hit median")
            ax_f.scatter([], [], s=34, facecolors="white", edgecolors=CHARCOAL, lw=1.2, label="0-hit cap (5.2)")
            ax_f.legend(frameon=False, fontsize=7.8, loc="center right", handletextpad=0.2)
        else:
            ax_f.set_yticklabels([])

    # --- c: Top residue field drivers ---
    showcase = [
        ("PLA2G15_DPG_md1", "PLA2G15 · DPG\n(NAC, prot)"),
        ("AOX1_ERL_tail_md1", "AOX1 · ERL_t\n(NAC, +cof)"),
        ("3U7Q_E2_WT_md1", "3U7Q · WT1\n(dual-O, prot)"),
        ("3U7Q_E2_A67_md1", "3U7Q · V70A\n(dual-O, prot)"),
    ]
    sub_gs = gs[1, :].subgridspec(1, 4, wspace=0.58)
    u7q_top = aud_v23["u7q_dual60_top_residues"]
    for k, (sid, title) in enumerate(showcase):
        ax_c = fig.add_subplot(sub_gs[0, k])
        if sid in u7q_top:
            comb = u7q_top[sid]["top_pos"] + u7q_top[sid]["top_neg"][::-1]
            r_names = [r["residue"] for r in comb]; r_vals = [r["mean_eps4"] for r in comb]
        else:
            ev = systems[sid]["evaluation"]; _, ax1 = next(iter(ev["lef_axes"].items()))
            comb = (ax1.get("nac_top_positive_residues") or ax1["top_positive_residues"])[:4] + \
                   (ax1.get("nac_top_negative_residues") or ax1["top_negative_residues"])[:4][::-1]
            r_names = [r["residue"] for r in comb]; r_vals = [r["mean_E_parallel_MV_cm"] / EPS for r in comb]
        r_cols = [INK_NAVY if v >= 0 else INK_VERMILION for v in r_vals]
        yy = np.arange(len(r_names))
        ax_c.barh(yy, r_vals, color=r_cols, edgecolor=BLACK, linewidth=0.45)
        ax_c.axvline(0.0, color=BLACK, linewidth=0.65)
        ax_c.set_yticks(yy); ax_c.set_yticklabels(r_names, fontsize=8.0); ax_c.invert_yaxis()
        ax_c.set_xlabel("$E_\\parallel$ (MV/cm)")
        ax_c.set_title(title, fontsize=8.2, fontweight="bold", color=BLACK, pad=4)
        if k == 0:
            tag_panel(ax_c, "c", "Top residue electric-field drivers", x_let=-0.42, y=1.18, x_tit=0.0)

    _save(fig, "fig5_nature.png")


# ==============================================================================
# FIGURE 6 (De-AI Nature Edition): Monomeric IsPETase Pre-MD & Bound-State (a-d)
# ==============================================================================
def make_fig6_nature() -> None:
    apply_academic_rc()
    s = json.loads(PET_JSON.read_text(encoding="utf-8"))
    r3 = json.loads(AUD_R3.read_text(encoding="utf-8"))["petase_angle_audit"]
    v23_stg = json.loads(AUD_V23.read_text(encoding="utf-8"))["ispetase_stages"]
    pet_aud = json.loads(PET_AUD.read_text(encoding="utf-8"))
    vs = s["variants"]

    ORDER = ["WT", "ThermoPETase", "DuraPETase", "FAST_PETase"]
    LABELS = ["WT\n(6EQE)", "Thermo\n(6IJ6)", "Dura\n(6KY5)", "FAST\n(7SH6)"]
    SHORT = ["WT", "Thermo", "Dura", "FAST"]
    COLS = [INK_SLATE, INK_NAVY, INK_OCHRE, INK_PLUM]

    fig = plt.figure(figsize=(10.20, 7.60), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 2, hspace=0.40, wspace=0.28)
    x = np.arange(len(ORDER))

    # --- a: Pre-MD angle relaxation ---
    ax_a = fig.add_subplot(gs[0, 0])
    stg_keys = ["initial_solv_inpcrd", "min1_rst7", "min2_rst7", "heat_rst7", "eq1a_rst7", "eq1_rst7", "eq2_rst7", "prod_frame0"]
    stg_lbls = ["Init", "Min1", "Min2", "Heat", "Eq1a", "Eq1", "Eq2", "Frame 0"]
    xs = np.arange(len(stg_keys))
    ax_a.axhspan(90.0, 118.0, color="#eef4f0", alpha=1.0, zorder=0, label="90°–120° window")
    ax_a.axhline(90.0, color=CHARCOAL, ls="--", lw=0.80, zorder=1)

    markers = ["o", "s", "^", "D"]
    for k, sl, col, mk in zip(ORDER, SHORT, COLS, markers):
        angs, dists = [], []
        for sk in stg_keys:
            rec = pet_aud[f"IsPETase_{k}"]["prod_frame0"] if sk == "prod_frame0" else v23_stg[k][sk]
            angs.append(rec["ang_OG_C09_O10_deg"])
            dists.append(rec["d_OG_C09_A"])
        d_f0 = dists[-1]
        ax_a.plot(xs, angs, marker=mk, markersize=4.8, markeredgecolor=BLACK, markeredgewidth=0.45,
                  lw=1.40, color=col, label=f"{sl} (Fr 0: {d_f0:.1f} Å)", zorder=4)
        for xi_pt, (aa, dd) in enumerate(zip(angs, dists)):
            if dd > 5.0:
                ax_a.scatter([xi_pt], [aa], s=82, facecolors="none", edgecolors=INK_VERMILION, lw=1.35, zorder=6)

    m2_angs = [v23_stg[k]["min2_rst7"]["ang_OG_C09_O10_deg"] for k in ORDER]
    m2_dists = [v23_stg[k]["min2_rst7"]["d_OG_C09_A"] for k in ORDER]
    ax_a.annotate(f"Min2: {min(m2_angs):.1f}°–{max(m2_angs):.1f}°\n($d$ = {min(m2_dists):.2f}–{max(m2_dists):.2f} Å)",
                  xy=(2, max(m2_angs)), xytext=(0.15, 103.5),
                  fontsize=8.0, color=BLACK,
                  arrowprops=dict(arrowstyle="-", color=BLACK, lw=0.60))
    ax_a.annotate("Open ring: $d > 5$ Å", xy=(7, 83.7),
                  xytext=(4.25, 106.5), fontsize=8.0, color=INK_VERMILION,
                  arrowprops=dict(arrowstyle="-", color=INK_VERMILION, lw=0.65))

    ax_a.set_xticks(xs); ax_a.set_xticklabels(stg_lbls, fontsize=8.1)
    ax_a.set_ylim(21, 118); ax_a.set_ylabel("Attack angle $\\theta(\\mathrm{O\\gamma\\cdots C09=O10})$ (°)")
    tag_panel(ax_a, "a", "Pre-MD angle relaxation", x_let=-0.14)
    ax_a.legend(frameon=False, fontsize=7.9, loc="lower left", ncol=2, columnspacing=0.6, handletextpad=0.3)

    # --- b: Production occupancy ---
    ax_b = fig.add_subplot(gs[0, 1])
    w = 0.27
    strict_nac = [vs[k]["strict_nac_pct"] for k in ORDER]
    prod_c09 = [vs[k]["productive_C09_5A_pct"] for k in ORDER]
    cleft_6a = [vs[k]["cleft_retention_6A_pct"] for k in ORDER]
    cleft_fills = [PALE_GRAY, INK_PALE_BLUE, INK_PALE_SAND, INK_PALE_PLUM]

    ax_b.bar(x - w, strict_nac, w, color=INK_VERMILION, edgecolor=BLACK, lw=0.55, label="Strict NAC ($d \\leq 3.5$ Å, 90°–120°)")
    ax_b.bar(x,     prod_c09,   w, color=COLS, edgecolor=BLACK, lw=0.55, label="Bound C09 ($d \\leq 5.0$ Å)")
    ax_b.bar(x + w, cleft_6a,   w, color=cleft_fills, edgecolor=BLACK, lw=0.55, hatch="//", label="Cleft ($d_{\\min} \\leq 6.0$ Å)")
    for xi, v0, v1, v2, k in zip(x, strict_nac, prod_c09, cleft_6a, ORDER):
        amax = r3[k]["ang_le5_max"]
        if xi == 0:
            ax_b.text(xi - w / 2, 0.5, "0%", ha="center", va="bottom", fontsize=7.9, color=DARK_GRAY)
        else:
            ax_b.text(xi - w - 0.02, v0 + 0.5, "0%", ha="center", va="bottom", fontsize=7.9, color=DARK_GRAY)
            ax_b.text(xi - 0.08, v1 + 0.6, f"{v1:.1f}%\n(≤{amax:.1f}°)", ha="center", va="bottom", fontsize=7.8, color=BLACK)
        ax_b.text(xi + w + (0.09 if xi in (1, 2) else 0.04), v2 + 0.5, f"{v2:.1f}%", ha="center", va="bottom", fontsize=8.0, color=BLACK)

    ax_b.text(0.02, 0.95, "Strict NAC: 0 / 4,000 frames  (124 frames ≤5 Å, max $\\theta$ = 81.2°)",
              transform=ax_b.transAxes, ha="left", va="top", fontsize=7.9, color=BLACK)
    ax_b.set_xticks(x); ax_b.set_xticklabels(LABELS, fontsize=8.1)
    ax_b.set_ylim(0, 30.5); ax_b.set_ylabel("50 ns MD occupancy (%)")
    tag_panel(ax_b, "b", "Production occupancy", x_let=-0.14)
    ax_b.legend(frameon=False, fontsize=7.9, loc="upper left", bbox_to_anchor=(0.0, 0.85))

    # --- c: Bound-state median field ---
    ax_c = fig.add_subplot(gs[1, 0])
    w2 = 0.34
    ax_c.axvline(0.5, color=MID_GRAY, linestyle="--", lw=0.75)
    att_e = [vs[k]["bound_C09_LEF_attack_eps4"] if vs[k]["bound_C09_LEF_attack_eps4"] is not None else 0.0 for k in ORDER]
    co_e  = [vs[k]["bound_C09_LEF_CO_eps4"] if vs[k]["bound_C09_LEF_CO_eps4"] is not None else vs[k]["flipped_C03_LEF_CO_eps4"] for k in ORDER]
    ax_c.bar(x[1:] - w2 / 2, att_e[1:], w2, color=INK_NAVY, edgecolor=BLACK, lw=0.55, label="Attack ($\\mathrm{O\\gamma\\to C09}$)")
    ax_c.bar(x[1:] + w2 / 2, co_e[1:],  w2, color=INK_VERMILION, edgecolor=BLACK, lw=0.55, label="Carbonyl ($\\mathrm{C09\\to O10}$)")
    ax_c.bar(0, co_e[0], w2, color=INK_PALE_SAND, edgecolor=BLACK, lw=0.55, hatch="//", label="WT flipped C03*")
    ax_c.axhline(0, color=BLACK, lw=0.65)
    ax_c.text(0, co_e[0] - 0.8, fmt_minus(f"{co_e[0]:.1f}*"), ha="center", va="top", fontsize=8.1, color=BLACK)
    for xi, va_v, vc_v in zip(x[1:], att_e[1:], co_e[1:]):
        ax_c.text(xi - w2 / 2, va_v - 0.8, fmt_minus(f"{va_v:.1f}"), ha="center", va="top", fontsize=8.1, color=BLACK)
        ax_c.text(xi + w2 / 2, vc_v - 0.8, fmt_minus(f"{vc_v:.1f}"), ha="center", va="top", fontsize=8.1, color=BLACK)
    ax_c.set_xticks(x); ax_c.set_xticklabels(LABELS, fontsize=8.1)
    ax_c.set_ylim(-27.5, 4.5)
    ax_c.set_yticks([-25, -20, -15, -10, -5, 0])
    ax_c.set_yticklabels(["\u221225", "\u221220", "\u221215", "\u221210", "\u22125", "0"])
    ax_c.set_ylabel("Bound-state median $E_\\parallel$ (MV/cm)")
    tag_panel(ax_c, "c", "Bound-state electric field", x_let=-0.14)
    ax_c.legend(frameon=False, fontsize=8.0, loc="lower left")

    # --- d: Whole-residue carbonyl drivers ---
    ax_d = fig.add_subplot(gs[1, 1])
    res_keys = [("PDB_87", "Tyr87 (oxy)"), ("PDB_161", "Met161 (oxy)"), ("PDB_86", "Gly86 (BB)"),
                ("PDB_206", "Asp206 (triad)"), ("PDB_237", "His237 (triad)"), ("PDB_159", "pos159 (W/H*)")]
    yy = np.arange(len(res_keys)); bh = 0.24
    for off, k, sl, col in zip((-bh, 0.0, bh), ORDER[1:], SHORT[1:], COLS[1:]):
        hmap = vs[k]["homologous_residues_eps4"]
        gly86 = next((r["val"] for r in vs[k]["top_neg_CO_eps4"] if r["residue"] == "GLY53"), 0.0)
        vals = [gly86 if rk == "PDB_86" else (hmap[rk]["bound_le5A_eps4_mean"] or 0.0) for rk, _ in res_keys]
        ax_d.barh(yy + off, vals, bh, color=col, edgecolor=BLACK, lw=0.45, label=sl)
    ax_d.axvline(0, color=BLACK, lw=0.65)
    ax_d.set_yticks(yy); ax_d.set_yticklabels([rl for _, rl in res_keys], fontsize=8.1); ax_d.invert_yaxis()
    ax_d.set_xlim(-8.2, 6.2)
    ax_d.set_xticks([-8, -6, -4, -2, 0, 2, 4, 6])
    ax_d.set_xticklabels(["\u22128", "\u22126", "\u22124", "\u22122", "0", "2", "4", "6"])
    ax_d.set_xlabel("Bound whole-residue mean $E_\\parallel(\\mathrm{C09\\to O10})$ (MV/cm)")
    tag_panel(ax_d, "d", "Whole-residue carbonyl drivers", x_let=-0.24)
    ax_d.legend(frameon=False, fontsize=8.0, loc="upper right")

    _save(fig, "fig6_nature.png")


# ==============================================================================
# FIGURE S1 (De-AI Nature Edition): Explicit 5 Å & 8 Å Water-Shell LEF Ablation
# ==============================================================================
def make_figS1_nature() -> None:
    apply_academic_rc()
    data = json.loads(WAT_JSON.read_text(encoding="utf-8"))
    v23_d = json.loads(AUD_V23.read_text(encoding="utf-8"))
    cases = {c["id"]: c for c in data["cases"]}
    order = [
        ("PLA2G15_DPG_md1", "PLA2G15 · DPG\n(C=O mid)"),
        ("AOX1_ERL_tail_md1", "AOX1 · ERL\n(CET end)"),
        ("3U7Q_E2_WT_md1", "3U7Q · WT1\n(CO$_2$:C)"),
        ("3U7Q_E2_A67_md1", "3U7Q · V70A\n(CO$_2$:C)"),
    ]

    fig = plt.figure(figsize=(10.60, 7.85), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 2, hspace=0.44, wspace=0.28)
    x = np.arange(len(order))
    w = 0.25

    def _plot_ablation_bars(ax, subset_key: str, let: str, title: str):
        p_m = [cases[k][subset_key]["E_env_only_eps4_median"] for k, _ in order]
        w5  = [cases[k][subset_key]["E_env_plus_5A_wat_eps4_median"] for k, _ in order]
        w8  = [cases[k][subset_key]["E_env_plus_8A_wat_eps4_median"] for k, _ in order]
        ns  = [cases[k][subset_key]["n"] for k, _ in order]

        ax.bar(x - w, p_m, w, color="#1d4e73",     edgecolor=BLACK, lw=0.55, label="Dry protein-only")
        ax.bar(x,     w5,  w, color="#67a3c9",     edgecolor=BLACK, lw=0.55, label="Protein + 5 Å water")
        ax.bar(x + w, w8,  w, color=INK_PALE_BLUE, edgecolor=BLACK, lw=0.55, label="Protein + 8 Å water")
        ax.axhline(0, color=BLACK, lw=0.65)

        for xi, v0, v5, v8 in zip(x, p_m, w5, w8):
            for off, v in ((-w, v0), (0.0, v5), (w, v8)):
                va = "bottom" if v >= 0 else "top"
                crowd = (off == 0.0 and v < 0 and (abs(v - v0) < 1.3 or abs(v - v8) < 1.3))
                dy = 0.45 if v >= 0 else (-2.05 if crowd else -0.45)
                x_sh = -0.05 if (off == -w and abs(v5 - v0) < 1.3 and v < 0) else (0.05 if (off == w and abs(v5 - v8) < 1.3 and v < 0) else 0.0)
                ax.text(xi + off + x_sh, v + dy, fmt_minus(f"{v:.1f}"), ha="center", va=va, fontsize=7.9, color=BLACK)

        ax.set_xticks(x)
        ax.set_xticklabels([f"{lbl}\n($n$ = {n})" for (_, lbl), n in zip(order, ns)], fontsize=8.0)
        ax.set_ylim(-24.8, 17.8)
        ax.set_yticks([-20, -15, -10, -5, 0, 5, 10, 15])
        ax.set_yticklabels(["\u221220", "\u221215", "\u221210", "\u22125", "0", "5", "10", "15"])
        ax.set_ylabel("Protein-mask median $E_\\parallel$ (MV/cm)")
        tag_panel(ax, let, title, x_let=-0.14)
        ax.legend(frameon=False, fontsize=7.9, loc="lower right")

    # --- a: All-clean stride-10 frames ---
    ax_a = fig.add_subplot(gs[0, 0])
    _plot_ablation_bars(ax_a, "protein_only_all_clean", "a", "All-clean stride-10 frames")
    sp_a67 = v23_d.get("water_spot10_details", {}).get("3U7Q_E2_A67_md1", [])
    fb_1600 = next((r.get("n_fullbox_le8A") for r in sp_a67 if r.get("raw_traj_frame_0based") == 1600), 65)
    fb_1800 = next((r.get("n_fullbox_le8A") for r in sp_a67 if r.get("raw_traj_frame_0based") == 1800), 67)
    ax_a.annotate(f"Bulk-dissociated frames 1600, 1800\n($d > 52$ Å; full-box {fb_1600}, {fb_1800} vs 35, 37)",
                  xy=(3 + w + 0.03, 0.05), xytext=(1.68, 11.2), fontsize=7.8, color=BLACK,
                  arrowprops=dict(arrowstyle="-", color=BLACK, lw=0.60))

    # --- b: NAC-clean stride-10 frames ---
    ax_b = fig.add_subplot(gs[0, 1])
    _plot_ablation_bars(ax_b, "protein_only_nac_clean", "b", "NAC-clean stride-10 frames")
    # Place annotation cleanly above AOX1 bar top without crossing '8.8'
    ax_b.annotate("100% sign agreement;\n+3.98 → +8.77 MV/cm ($\\rho_8$ = 0.26)",
                  xy=(1 + w + 0.06, 10.9), xytext=(1.62, 12.8), fontsize=7.8, color=BLACK,
                  arrowprops=dict(arrowstyle="-", color=BLACK, lw=0.60))

    # --- c: Local <=8 A hydration counts ---
    ax_c = fig.add_subplot(gs[1, 0])
    nw5 = [cases[k]["protein_only_nac_clean"]["n_wat_5A_mean"] for k, _ in order]
    nw8 = [cases[k]["protein_only_nac_clean"]["n_wat_8A_mean"] for k, _ in order]
    ax_c.bar(x - 0.18, nw5, 0.34, color=INK_NAVY, edgecolor=BLACK, lw=0.55, label="Water ≤ 5 Å (NAC)")
    ax_c.bar(x + 0.18, nw8, 0.34, color=INK_SKY,  edgecolor=BLACK, lw=0.55, label="Water ≤ 8 Å (NAC)")
    for xi, v5, v8 in zip(x, nw5, nw8):
        ax_c.text(xi - 0.18, v5 + 0.28, f"{v5:.2f}", ha="center", va="bottom", fontsize=8.0, color=BLACK)
        ax_c.text(xi + 0.18, v8 + 0.28, f"{v8:.1f}", ha="center", va="bottom", fontsize=8.0, color=BLACK)
    ax_c.set_xticks(x)
    ax_c.set_xticklabels([lbl for _, lbl in order], fontsize=8.0)
    ax_c.set_ylim(0, 15.2)
    ax_c.set_ylabel("Mean explicit waters (NAC)")
    tag_panel(ax_c, "c", "Local active-site hydration (0/131 truncated)", x_let=-0.14)
    ax_c.legend(frameon=False, fontsize=8.0, loc="upper left")

    # --- d: Rank correlation vs frame-wise sign agreement ---
    ax_d = fig.add_subplot(gs[1, 1])
    rho5 = [cases[k]["protein_only_nac_clean"]["spearman_env_vs_plus5A"] for k, _ in order]
    rho8 = [cases[k]["protein_only_nac_clean"]["spearman_env_vs_plus8A"] for k, _ in order]
    fw5  = [cases[k]["protein_only_nac_clean"]["framewise_sign_agreement_5A_pct"] / 100.0 for k, _ in order]
    fw8  = [cases[k]["protein_only_nac_clean"]["framewise_sign_agreement_8A_pct"] / 100.0 for k, _ in order]
    ww = 0.195
    ax_d.bar(x - 1.5 * ww, rho5, ww, color=INK_NAVY,      edgecolor=BLACK, lw=0.50, label="Spearman $\\rho_5$")
    ax_d.bar(x - 0.5 * ww, rho8, ww, color=INK_SKY,       edgecolor=BLACK, lw=0.50, label="Spearman $\\rho_8$")
    ax_d.bar(x + 0.5 * ww, fw5,  ww, color=INK_SAGE,      edgecolor=BLACK, lw=0.50, label="Sign agree (+5 Å)")
    ax_d.bar(x + 1.5 * ww, fw8,  ww, color=INK_PALE_SAGE, edgecolor=BLACK, lw=0.50, label="Sign agree (+8 Å)")

    # Anchor labels strictly outside tall adjacent bar walls so zero digits touch vertical edges!
    for xi, r5, r8, f5, f8 in zip(x, rho5, rho8, fw5, fw8):
        y_r8 = max(r5, r8) + 0.025 if abs(r5 - r8) < 0.09 else r8 + 0.025
        if f5 > r8 + 0.04:
            ax_d.text(xi - 0.022, y_r8, f"{r8:.2f}", ha="right", va="bottom", fontsize=7.6, color=BLACK)
        else:
            ax_d.text(xi - 0.5 * ww, y_r8, f"{r8:.2f}", ha="center", va="bottom", fontsize=7.6, color=BLACK)
        if f5 > f8 + 0.04:
            ax_d.text(xi + ww + 0.022, f8 + 0.025, f"{f8 * 100:.0f}%", ha="left", va="bottom", fontsize=7.6, color=BLACK)
        else:
            ax_d.text(xi + 1.5 * ww, f8 + 0.025, f"{f8 * 100:.0f}%", ha="center", va="bottom", fontsize=7.6, color=BLACK)

    ax_d.set_xticks(x)
    ax_d.set_xticklabels([lbl for _, lbl in order], fontsize=8.0)
    ax_d.set_ylim(0, 1.38)
    ax_d.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2])
    ax_d.set_ylabel("Spearman $\\rho$ or sign agreement")
    tag_panel(ax_d, "d", "Rank correlation and sign agreement", x_let=-0.14)
    ax_d.legend(frameon=False, fontsize=7.9, loc="upper center", ncol=2, columnspacing=0.9)

    _save(fig, "figS1_nature.png")


def main() -> int:
    # 1. De-AI Figure 1 -> officially promoted to fig1_nature.png
    plot_fig1_nature_deai.main()
    shutil.copy2(OUT_DIR / "fig1_nature_deai.png", OUT_DIR / "fig1_nature.png")
    print(f"[OK] Promoted de-AI Figure 1 -> {OUT_DIR / 'fig1_nature.png'}")

    # Load verified datasets for Figures 2-6 & Figure S1
    systems = json.loads(DETAILS.read_text(encoding="utf-8"))["systems"]
    aud_3u7q = json.loads(AUD_3U7Q.read_text(encoding="utf-8"))
    aud_aox = json.loads(AUD_AOX1.read_text(encoding="utf-8"))
    aud_pla = json.loads(AUD_PLA.read_text(encoding="utf-8"))
    aud_v23 = json.loads(AUD_V23.read_text(encoding="utf-8"))
    npz_pla = np.load(NPZ_PLA)
    npz_gb = np.load(NPZ_GB)
    with CSV_OUTER.open("r", encoding="utf-8") as fh:
        outer_rows = list(csv.DictReader(fh))

    make_fig2_nature(npz_gb, aud_v23, outer_rows)
    make_fig3_nature(systems, aud_pla, npz_pla, aud_v23)
    make_fig4_nature(systems, aud_aox, aud_v23)
    make_fig5_nature(systems, aud_pla, aud_3u7q, aud_v23)
    make_fig6_nature()
    make_figS1_nature()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
