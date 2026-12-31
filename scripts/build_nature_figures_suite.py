"""Render Figures 3, 4, 6 and S1 from the paper's archived audit outputs.
The main release driver calls separate current sources for 1, 2 and 5.
"""
from __future__ import annotations

import csv
import json
import math
import pathlib
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))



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

# Shared figure palette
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
# FIGURE 4: Human AOX1 3-Panel Branching & Dual-Probe (a-c)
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
    t_lbl = [f"{name}\n($n$ = {aud_aox[sid]['nac_count']})"
             for name, sid in zip(("ERL", "E2M", "ETH*"), tails)]
    xt = np.arange(len(tails)); w = 0.19

    mid_p = [aud_aox[s]["axes"]["alkyne_SO_to_CET"]["protein_only_nac_eps4"]["median"] for s in tails]
    mid_c = [aud_aox[s]["axes"]["alkyne_SO_to_CET"]["with_cofactors_nac_eps4"]["median"] for s in tails]
    cet_p = [aud_aox[s]["axes"]["alkyne_probe_CET"]["protein_only_nac_eps4"]["median"] for s in tails]
    cet_c = [aud_aox[s]["axes"]["alkyne_probe_CET"]["with_cofactors_nac_eps4"]["median"] for s in tails]

    for xi in (0, 2):
        ax2.bar(xi - 1.5 * w, mid_c[xi], w, color=INK_VERMILION, edgecolor=BLACK, lw=0.50, label="Midpoint (+cof)" if xi == 0 else None)
        ax2.bar(xi - 0.5 * w, mid_p[xi], w, color=INK_PALE_SAND, edgecolor=BLACK, lw=0.50, label="Midpoint (prot)" if xi == 0 else None)
        ax2.bar(xi + 0.5 * w, cet_p[xi], w, color=INK_SKY,       edgecolor=BLACK, lw=0.50, label="CET (prot)" if xi == 0 else None)
        ax2.bar(xi + 1.5 * w, cet_c[xi], w, color=INK_NAVY,      edgecolor=BLACK, lw=0.50, hatch="//", label="CET (+cof)" if xi == 0 else None)
        # The archived IQR is Q3 minus Q1. Display its width directly, since
        # the two quartiles cannot be inferred from a median and an IQR.
        for offset, axis in [(-1.5, "alkyne_SO_to_CET"), (1.5, "alkyne_probe_CET")]:
            sample = aud_aox[tails[xi]]["axes"][axis]["with_cofactors_nac_eps4"]
            assert sample["n"] == aud_aox[tails[xi]]["nac_count"]
            label = f"{sample['median']:.2f}\n({sample['iqr']:.2f})"
            ax2.text(xi + offset*w, sample["median"] + 0.17, label,
                     ha="center", va="bottom", fontsize=8.0, linespacing=1.05, color=BLACK)

    e2m_recs = aud_v23["aox1_tail_details"]["AOX1_E2M_tail_md1"]["per_hit_records"]
    for x_pt, pts, col_pt in [
        (1 - 1.5 * w, [r["mid_with_cof"] for r in e2m_recs], INK_VERMILION),
        (1 - 0.5 * w, [r["mid_prot_only"] for r in e2m_recs], INK_PALE_SAND),
        (1 + 0.5 * w, [r["cet_prot_only"] for r in e2m_recs], INK_SKY),
        (1 + 1.5 * w, [r["cet_with_cof"] for r in e2m_recs], INK_NAVY),
    ]:
        # Offset near-identical observations horizontally so both are visible.
        dx = 0.057 if abs(pts[1] - pts[0]) < 0.25 else 0
        coords = [x_pt - dx, x_pt + dx]
        ax2.plot(coords, pts, color=CHARCOAL, lw=0.85, zorder=4)
        ax2.scatter(coords, pts, s=23, color=col_pt, edgecolor=BLACK, lw=0.65, zorder=5)

    ax2.axhline(0, color=BLACK, lw=0.65)
    ax2.set_xlim(-0.60, 2.60)
    ax2.set_xticks(xt); ax2.set_xticklabels(t_lbl, fontsize=8.1)
    ax2.set_ylim(-0.6, 9.6); ax2.set_ylabel("Median $E_\\parallel$ (IQR), MV/cm")
    tag_panel(ax2, "b", "Tail-in field medians", x_let=-0.15)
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
# FIGURE S1: Explicit 5 Å & 8 Å Water-Shell LEF Ablation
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



def main():
    def load(p):
        return json.loads(p.read_text(encoding='utf-8'))
    systems = load(DETAILS)['systems']
    audit = load(AUD_V23)
    with np.load(NPZ_PLA,allow_pickle=False) as pla:
        make_fig3_nature(systems, load(AUD_PLA), pla, audit)
    make_fig4_nature(systems, load(AUD_AOX1), audit)
    make_fig6_nature()
    make_figS1_nature()

if __name__ == "__main__":
    main()
