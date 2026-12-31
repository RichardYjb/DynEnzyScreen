#!/usr/bin/env python3
"""
Generate De-AI'd Classic Nature / Origin+Illustrator+PyMOL Edition of Figure 1
==============================================================================
Eliminates all LLM/web-infographic visual tells:
  1. Removes the pastel 4-card workflow banner, circular 1-4 badges, and synthetic cos(x) wave.
  2. Removes all web-dashboard grey divider rules, right-aligned metadata pills, and oversized KPI numbers.
  3. Unifies all panel headers, axes, tick marks, and structural labels to pure print black (#000000 / #111111).
  4. Replaces floating borderless widget bars with genuine L-framed scientific axes (0.75 pt black spines,
     outward ticks, 0.55 pt black-outlined bars in muted print-ink tones).
  5. Plots all 9 actual paired leave-one-out (2 vs 2) lines directly in Panel c instead of a text footer card.
  6. Annotates exact interatomic distances (Å) directly on the PyMOL active sites and removes the toy ball legend.
"""
from __future__ import annotations

import pathlib
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import plot_figure1_architecture as base

ASSETS = ROOT / "manuscript" / "figures" / "pymol_assets"
OUT_PNG = ROOT / "manuscript" / "figures" / "nature_edition" / "fig1_nature_deai.png"

# Classic print-ink palette (Origin / Illustrator / ColorBrewer academic tones, ZERO neon web-UI colors)
BLACK = "#000000"
CHARCOAL = "#1a1a1a"
DARK_GRAY = "#4d4d4d"
MID_GRAY = "#8c8c8c"
LIGHT_GRAY = "#d9d9d9"

# Muted academic print inks
INK_NAVY = "#2166ac"      # classic ColorBrewer deep blue
INK_SKY = "#92c5de"       # muted light blue
INK_SAGE = "#66a682"      # understated academic sage green
INK_SAND = "#f3e5d8"      # subtle warm paper tint for trajectory window
INK_VERMILION = "#c84b31" # print vermilion / brick red
INK_OCHRE = "#b85d19"     # muted warm ochre
INK_SLATE = "#6e7f8d"     # neutral steel-gray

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
})


def _pdb_dist(pdb_path: pathlib.Path, resi1: int, name1: str, resi2: int | None, name2: str, resn2: str | None = None) -> float:
    c1 = c2 = None
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        aname = line[12:16].strip()
        rname = line[17:20].strip()
        rseq = int(line[22:26].strip())
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        if rseq == resi1 and aname == name1:
            c1 = xyz
        if resi2 is not None and rseq == resi2 and aname == name2:
            c2 = xyz
        elif resn2 is not None and rname == resn2 and aname == name2:
            c2 = xyz
    if c1 is None or c2 is None:
        raise RuntimeError(f"Missing atom in {pdb_path}: {c1}, {c2}")
    return float(np.linalg.norm(c1 - c2))


def _compute_loo_pairs(sv: dict, sd: dict) -> tuple[list[tuple[float, float]], list[tuple[float, float]]]:
    eq_pairs, pl_pairs = [], []
    for i in range(3):
        for j in range(3):
            vi = [m for m in range(3) if m != i]
            dj = [m for m in range(3) if m != j]
            df_e = float(np.mean([sv["run_fw"][m] for m in vi]) - np.mean([sd["run_fw"][m] for m in dj]))
            db_e = float(np.mean([sv["run_bw"][m] for m in vi]) - np.mean([sd["run_bw"][m] for m in dj]))
            eq_pairs.append((df_e, db_e))

            df_p = float(np.concatenate([sv["hit_efs"][m] for m in vi]).mean() -
                         np.concatenate([sd["hit_efs"][m] for m in dj]).mean())
            db_p = float(np.mean([x for m in vi for x in sv["bout_means"][m]]) -
                         np.mean([x for m in dj for x in sd["bout_means"][m]]))
            pl_pairs.append((df_p, db_p))
    return eq_pairs, pl_pairs


def style_l_axis(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.75)
    ax.spines["bottom"].set_linewidth(0.75)
    ax.spines["left"].set_color(BLACK)
    ax.spines["bottom"].set_color(BLACK)


def main() -> int:
    dat = base._compute_3u7q_fig1_data()
    sv, sd = dat["sv"], dat["sd"]
    eq_pairs, pl_pairs = _compute_loo_pairs(sv, sd)

    d_pla = _pdb_dist(ASSETS / "PLA2G15_DPG_nac.pdb", 165, "OG", 380, "C25")
    d_aox = _pdb_dist(ASSETS / "AOX1_ERL_tail_nac.pdb", 2682, "SO", 2685, "CET")
    d_pet = _pdb_dist(ROOT / "external_petase" / "aligned_inputs" / "FAST_PETase_complex.pdb", 160, "OG", None, "C09", resn2="HMT")

    # Compact, tightly proportioned full-width 2-column Nature plate
    FW, FH = 10.10, 9.85
    fig = plt.figure(figsize=(FW, FH), dpi=300, facecolor="white")
    bg = fig.add_axes([0, 0, 1, 1], zorder=1)
    bg.set_xlim(0, 1)
    bg.set_ylim(0, 1)
    bg.axis("off")

    # =========================================================================
    # PANEL a: Nitrogenase CO2 encounter geometry & radial shell partitioning
    # =========================================================================
    bg.text(0.016, 0.978, "a", ha="left", va="center", fontsize=12.5, fontweight="bold", color=BLACK)
    bg.text(0.038, 0.978, "Nitrogenase CO$_2$ encounter geometry",
            ha="left", va="center", fontsize=10.2, fontweight="bold", color=BLACK)

    # Left structure: V70A (standard academic header, zero dashboard KPI counters)
    bg.text(0.075, 0.948, f"V70A   ({sv['hit_pct']:.2f}% aligned, $n$ = {sv['tot_hits']}/{sv['tot_frames']:,})",
            ha="left", va="center", fontsize=8.9, fontweight="bold", color=BLACK)

    v70a_lbls = [
        (0.14, 0.75, "His195", BLACK),
        (0.41, 0.88, "Ala70", BLACK),
        (0.16, 0.50, "CO$_2$", BLACK),
        (0.36, 0.42, "3.99 Å", BLACK),
        (0.80, 0.03, "FeMo-co", BLACK),
    ]
    ax_va = base.place_pymol(fig, [0.082, 0.712, 0.362, 0.228], FW, FH, "pymol_3u7q_v70a.png",
                             v70a_lbls, roi=(0.12, 0.02, 0.99, 0.97), lbl_fs=8.7)
    ax_va.annotate("Fe2", xy=(0.48, 0.32), xytext=(0.17, 0.22),
                   ha="center", va="center", fontsize=8.7, color=BLACK,
                   arrowprops=dict(arrowstyle="-", color=BLACK, lw=0.65))

    # Right structure: V70A/H195Q
    bg.text(0.548, 0.948, f"V70A/H195Q   ({sd['hit_pct']:.2f}% aligned, $n$ = {sd['tot_hits']}/{sd['tot_frames']:,})",
            ha="left", va="center", fontsize=8.9, fontweight="bold", color=BLACK)

    dm_lbls = [
        (0.16, 0.65, "Gln195", BLACK),
        (0.42, 0.88, "Ala70", BLACK),
        (0.58, 0.77, "CO$_2$", BLACK),
        (0.57, 0.55, "4.39 Å", BLACK),
        (0.80, 0.03, "FeMo-co", BLACK),
    ]
    ax_dm = base.place_pymol(fig, [0.555, 0.712, 0.362, 0.228], FW, FH, "pymol_3u7q_dm.png",
                             dm_lbls, roi=(0.12, 0.02, 0.99, 0.97), lbl_fs=8.7)
    ax_dm.annotate("Fe2", xy=(0.48, 0.33), xytext=(0.24, 0.40),
                   ha="center", va="center", fontsize=8.7, color=BLACK,
                   arrowprops=dict(arrowstyle="-", color=BLACK, lw=0.65))

    # Genuine framed horizontal stacked bar plot for radial shell breakdown (Origin/Matplotlib style)
    ax_sh = fig.add_axes([0.145, 0.635, 0.560, 0.056], zorder=5)
    y_sh = np.array([1, 0])
    in_vals = [sv["in_pct"], sd["in_pct"]]
    out_vals = [sv["out_pct"], sd["out_pct"]]
    ax_sh.barh(y_sh, in_vals, height=0.62, color=INK_SKY, edgecolor=BLACK, lw=0.6, label="Inner ($d \\leq 4.15$ Å)")
    ax_sh.barh(y_sh, out_vals, left=in_vals, height=0.62, color=INK_NAVY, edgecolor=BLACK, lw=0.6, label="Outer ($4.15 < d \\leq 4.50$ Å)")
    ax_sh.text(sv["in_pct"] / 2, 1, f"{sv['in_pct']:.1f}%", ha="center", va="center", fontsize=8.4, fontweight="bold", color=BLACK)
    ax_sh.text(sv["in_pct"] + sv["out_pct"] / 2, 1, f"{sv['out_pct']:.1f}%", ha="center", va="center", fontsize=8.4, fontweight="bold", color="white")
    ax_sh.text(sd["in_pct"] / 2, 0, f"{sd['in_pct']:.1f}%", ha="center", va="center", fontsize=8.1, fontweight="bold", color=BLACK)
    ax_sh.text(sd["in_pct"] + sd["out_pct"] / 2, 0, f"{sd['out_pct']:.1f}%", ha="center", va="center", fontsize=8.4, fontweight="bold", color="white")
    ax_sh.set_yticks(y_sh)
    ax_sh.set_yticklabels(["V70A", "V70A/H195Q"], fontsize=8.6)
    ax_sh.set_xlim(0, 100)
    ax_sh.set_ylim(-0.55, 1.55)
    ax_sh.set_xticks([0, 25, 50, 75, 100])
    ax_sh.set_xlabel("Radial shell composition of aligned frames (%)", fontsize=8.6, labelpad=2)
    style_l_axis(ax_sh)
    ax_sh.legend(frameon=False, fontsize=8.3, loc="center left", bbox_to_anchor=(1.03, 0.5), labelspacing=0.35)

    # =========================================================================
    # PANEL b: V70A run 3 trajectory & 17-encounter weight distribution
    # =========================================================================
    bg.text(0.016, 0.578, "b", ha="left", va="center", fontsize=12.5, fontweight="bold", color=BLACK)
    bg.text(0.038, 0.578, "Residence-time asymmetry (V70A, run 3)",
            ha="left", va="center", fontsize=10.2, fontweight="bold", color=BLACK)

    ax_tr = fig.add_axes([0.066, 0.440, 0.395, 0.116], zorder=5)
    t_ns, d3, hit3, bid3, last_b = dat["t_ns"], dat["d3"], dat["hit3"], dat["bid3"], dat["last_b"]
    ax_tr.axvspan(dat["start_ns"], 200.0, ymin=0.17, ymax=1.0, facecolor=INK_SAND, alpha=0.80, zorder=1)
    ax_tr.axvline(dat["start_ns"], color=INK_VERMILION, ls="--", lw=0.85, zorder=4)
    ax_tr.axhline(4.50, color=BLACK, ls=":", lw=0.85, zorder=3)
    ax_tr.plot(t_ns, d3, color="#1f3a52", lw=0.50, zorder=2)
    ax_tr.text(133.0, 6.95, f"Final encounter (> {dat['start_ns']:.1f} ns, {dat['last_nh']} hits)",
               ha="center", va="center", fontsize=8.3, color=INK_VERMILION, fontweight="bold", zorder=6)

    early_t = t_ns[hit3 & (bid3 != last_b)]
    final_t = t_ns[hit3 & (bid3 == last_b)]
    ax_tr.vlines(early_t, 2.12, 2.72, color=INK_NAVY, lw=0.75, zorder=4)
    ax_tr.vlines(final_t, 2.12, 2.72, color=INK_VERMILION, lw=0.75, zorder=4)
    ax_tr.axhline(2.85, color=LIGHT_GRAY, lw=0.6, zorder=2)

    ax_tr.set_xlim(0, 200)
    ax_tr.set_ylim(2.0, 7.65)
    ax_tr.set_xticks([0, 50, 100, 150, 200])
    ax_tr.set_yticks([3, 4, 5, 6, 7])
    ax_tr.set_xlabel("Time (ns)", fontsize=8.6, labelpad=2)
    ax_tr.set_ylabel("Fe2–C (Å)", fontsize=8.6, labelpad=4, y=0.58)
    ax_tr.text(-4.5, 2.42, "Hits", ha="right", va="center", fontsize=8.0, color=DARK_GRAY)
    style_l_axis(ax_tr)

    # Genuine framed horizontal axis for 17-bout weight distribution across pooled V70A
    ax_wb = fig.add_axes([0.095, 0.338, 0.300, 0.056], zorder=5)
    b_counts = sv["bout_counts"]
    n_bouts = len(b_counts)
    cur_x = 0.0
    for idx_b, cnt in enumerate(b_counts):
        w_pct = 100.0 * cnt / sv["tot_hits"]
        fc = INK_VERMILION if idx_b == n_bouts - 1 else "#c6d4e1"
        ax_wb.barh([1], [w_pct], left=[cur_x], height=0.60, color=fc, edgecolor=BLACK, lw=0.40)
        cur_x += w_pct
    for idx_b in range(n_bouts):
        w_pct = 100.0 / n_bouts
        fc = INK_VERMILION if idx_b == n_bouts - 1 else "#c6d4e1"
        ax_wb.barh([0], [w_pct], left=[idx_b * w_pct], height=0.60, color=fc, edgecolor=BLACK, lw=0.40)

    ax_wb.set_yticks([1, 0])
    ax_wb.set_yticklabels(["Frame", "Encounter"], fontsize=8.5)
    ax_wb.set_xlim(0, 100)
    ax_wb.set_ylim(-0.55, 1.55)
    ax_wb.set_xticks([0, 25, 50, 75, 100])
    ax_wb.set_xlabel("Pooled V70A weight allocation (%)", fontsize=8.5, labelpad=2)
    style_l_axis(ax_wb)
    ax_wb.text(102.5, 1, f"45.6% ({dat['last_nh']}/{sv['tot_hits']})", ha="left", va="center", fontsize=8.3, color=INK_VERMILION, fontweight="bold")
    ax_wb.text(102.5, 0, f"5.9% (1/{n_bouts})", ha="left", va="center", fontsize=8.3, color=INK_VERMILION, fontweight="bold")

    # =========================================================================
    # PANEL c: Electric-field contrast with REAL 9 leave-one-out curves plotted!
    # =========================================================================
    bg.text(0.514, 0.578, "c", ha="left", va="center", fontsize=12.5, fontweight="bold", color=BLACK)
    bg.text(0.536, 0.578, "Active-site electric-field difference (V70A − V70A/H195Q)",
            ha="left", va="center", fontsize=10.2, fontweight="bold", color=BLACK)

    for idx_sub, (x_ax, sub_title, pairs, v_fw, v_bw, show_y) in enumerate([
        (0.558, "Equal trajectory weights", eq_pairs, dat["eq_fw"], dat["eq_bw"], True),
        (0.782, "Pooled trajectories",      pl_pairs, dat["pl_fw"], dat["pl_bw"], False),
    ]):
        ax_sub = fig.add_axes([x_ax, 0.338, 0.186, 0.210], zorder=5)
        ax_sub.axhline(0.0, color=MID_GRAY, ls="--", lw=0.75, zorder=1)

        # Plot all 9 paired single-run omission (2 vs 2) trajectories directly as real data!
        for k_p, (y0, y1) in enumerate(pairs):
            ax_sub.plot([0, 1], [y0, y1], color="#b0b7bf", lw=0.80, zorder=2,
                        label="Leave-1-out ($n$ = 9)" if k_p == 0 else None)
            ax_sub.scatter([0, 1], [y0, y1], s=16, facecolors="white", edgecolors="#7b848f", lw=0.65, zorder=3)

        # Full 3 vs 3 primary comparison
        ax_sub.plot([0, 1], [v_fw, v_bw], color=BLACK, lw=1.65, zorder=5, label="All runs (3 vs 3)")
        ax_sub.scatter([0], [v_fw], s=44, color=INK_NAVY, edgecolor=BLACK, lw=0.7, zorder=6)
        ax_sub.scatter([1], [v_bw], s=44, marker="s", color=INK_VERMILION, edgecolor=BLACK, lw=0.7, zorder=6)

        ax_sub.text(-0.11, v_fw, f"+{v_fw:.2f}", ha="right", va="center", fontsize=8.5, fontweight="bold", color=BLACK)
        ax_sub.text(1.11, v_bw, f"\u2212{abs(v_bw):.2f}", ha="left", va="center", fontsize=8.5, fontweight="bold", color=INK_VERMILION)

        ax_sub.set_xlim(-0.54, 1.54)
        ax_sub.set_ylim(-5.5, 8.2)
        ax_sub.set_xticks([0, 1])
        ax_sub.set_xticklabels(["Frame", "Encounter"], fontsize=8.6)
        ax_sub.set_yticks([-4, -2, 0, 2, 4, 6, 8])
        if show_y:
            ax_sub.set_yticklabels(["\u22124", "\u22122", "0", "+2", "+4", "+6", "+8"], fontsize=8.4)
            ax_sub.set_ylabel("$\\Delta E_{\\mathrm{prot}}$ (MV/cm)", fontsize=8.8, labelpad=3)
        else:
            ax_sub.set_yticklabels([])
        ax_sub.set_title(sub_title, fontsize=8.8, fontweight="bold", color=BLACK, pad=5)
        style_l_axis(ax_sub)
        if idx_sub == 0:
            ax_sub.legend(frameon=False, fontsize=7.9, loc="lower left", handlelength=1.4, handletextpad=0.4)

    # =========================================================================
    # BOTTOM ROW (d, e, f): Cross-Enzyme Diagnostic Benchmark (100% pure black titles + real axes)
    # =========================================================================
    # --- d: Human PLA2G15 ---
    bg.text(0.016, 0.270, "d", ha="left", va="center", fontsize=12.5, fontweight="bold", color=BLACK)
    bg.text(0.038, 0.270, "Human PLA2G15", ha="left", va="center", fontsize=10.2, fontweight="bold", color=BLACK)

    pla_lbls = [
        (0.28, 0.86, "Ser165", BLACK),
        (0.28, 0.13, "DPG", BLACK),
    ]
    ax_pla = base.place_pymol(fig, [0.020, 0.130, 0.295, 0.126], FW, FH, "pymol_pla2g15.png",
                              pla_lbls, roi=(0.03, 0.00, 0.96, 1.00), lbl_fs=8.6)
    ax_pla.annotate(f"{d_pla:.2f} Å", xy=(0.54, 0.65), xytext=(0.45, 0.29),
                    ha="center", va="center", fontsize=8.6, fontweight="bold", color=BLACK,
                    arrowprops=dict(arrowstyle="-", color=BLACK, lw=0.60))

    ax_d = fig.add_axes([0.074, 0.046, 0.215, 0.068], zorder=5)
    yd = np.array([2, 1, 0]); vd = [20.56, 6.69, 2.62]
    ax_d.barh(yd, vd, height=0.58, color=[INK_NAVY, INK_SKY, LIGHT_GRAY], edgecolor=BLACK, lw=0.55)
    for yi, v in zip(yd, vd):
        ax_d.text(v + 0.8, yi, f"{v:.1f}%", ha="left", va="center", fontsize=8.3, color=BLACK)
    ax_d.set_yticks(yd); ax_d.set_yticklabels(["DPG", "R22", "B23"], fontsize=8.5)
    ax_d.set_xlim(0, 28.0); ax_d.set_ylim(-0.55, 2.55)
    ax_d.set_xticks([0, 10, 20])
    ax_d.set_xlabel("Attack-window occupancy (%)", fontsize=8.5, labelpad=2)
    style_l_axis(ax_d)

    # --- e: Human AOX1 ---
    bg.text(0.352, 0.270, "e", ha="left", va="center", fontsize=12.5, fontweight="bold", color=BLACK)
    bg.text(0.374, 0.270, "Human AOX1", ha="left", va="center", fontsize=10.2, fontweight="bold", color=BLACK)

    aox_lbls = [
        (0.14, 0.05, "FES1339", BLACK),
        (0.43, 0.14, "Moco", BLACK),
        (0.78, 0.87, "ERL", BLACK),
        (0.55, 0.35, f"{d_aox:.2f} Å", BLACK),
    ]
    base.place_pymol(fig, [0.352, 0.130, 0.300, 0.126], FW, FH, "pymol_aox1.png",
                     aox_lbls, roi=(0.14, 0.25, 0.73, 0.83), lbl_fs=8.6)

    ax_e = fig.add_axes([0.412, 0.046, 0.215, 0.068], zorder=5)
    ye = np.array([1, 0]); ve = [22.1, 1.4]
    ax_e.barh(ye, ve, height=0.52, color=[INK_VERMILION, LIGHT_GRAY], edgecolor=BLACK, lw=0.55)
    for yi, v in zip(ye, ve):
        ax_e.text(v + 0.8, yi, f"{v:.1f}%", ha="left", va="center", fontsize=8.3, color=BLACK)
    ax_e.set_yticks(ye); ax_e.set_yticklabels(["ERL", "ETH*"], fontsize=8.5)
    ax_e.set_xlim(0, 28.0); ax_e.set_ylim(-0.55, 1.55)
    ax_e.set_xticks([0, 10, 20])
    ax_e.set_xlabel("Tail-in window occupancy (%)", fontsize=8.5, labelpad=2)
    style_l_axis(ax_e)

    # --- f: FAST-PETase ---
    bg.text(0.686, 0.270, "f", ha="left", va="center", fontsize=12.5, fontweight="bold", color=BLACK)
    bg.text(0.708, 0.270, "FAST-PETase", ha="left", va="center", fontsize=10.2, fontweight="bold", color=BLACK)

    pet_lbls = [
        (0.30, 0.86, "Ser160", BLACK),
        (0.76, 0.17, "HEMT", BLACK),
        (0.44, 0.46, f"{d_pet:.2f} Å", BLACK),
    ]
    base.place_pymol(fig, [0.684, 0.130, 0.300, 0.126], FW, FH, "pymol_ispetase.png",
                     pet_lbls, roi=(0.04, 0.03, 0.94, 0.99), lbl_fs=8.6)

    ax_f = fig.add_axes([0.750, 0.046, 0.215, 0.068], zorder=5)
    yf = np.array([2, 1, 0]); vf = [90.63, 68.90, 67.03]
    ax_f.barh(yf, vf, height=0.58, color=[INK_SAGE, "#b8c4d0", INK_SLATE], edgecolor=BLACK, lw=0.55)
    ax_f.axvline(90.0, color=INK_VERMILION, ls="--", lw=0.85)
    for yi, v in zip(yf, vf):
        ax_f.text(v + 2.5, yi, f"{v:.1f}°", ha="left", va="center", fontsize=8.3, color=BLACK)
    ax_f.set_yticks(yf); ax_f.set_yticklabels(["Initial", "Min2", "Frame 0"], fontsize=8.5)
    ax_f.set_xlim(0, 118.0); ax_f.set_ylim(-0.55, 2.55)
    ax_f.set_xticks([0, 30, 60, 90])
    ax_f.set_xlabel("Pre-MD attack angle $\\theta$ (°)", fontsize=8.5, labelpad=2)
    style_l_axis(ax_f)

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    im = Image.open(OUT_PNG)
    print(f"[OK] {OUT_PNG} ({im.size[0]} x {im.size[1]} px)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
