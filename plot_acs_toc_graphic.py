#!/usr/bin/env python3
"""
Generate Official ACS Catalysis TOC Graphic (exact 3.25 in x 1.75 in = 975 x 525 px @ 300 dpi) — v29.0
======================================================================================================
De-AI Pure-Academic Fused A+B Layout:
  - Left half: Clean 2x2 unified-CPK PyMOL active-site grid of ALL FOUR enzyme classes (32 MD runs):
      3U7Q (FeMo-co, 65% in vs 89% out), Human PLA2G15 (0.05 A slices, BB field),
      Human AOX1 (probe & [2Fe-2S] offset), and IsPETase (Min2 angle loss 68.9 deg).
  - Top-right: Real 0-200 ns V70A run 3 Fe2-C trajectory (120 hits > 66.1 ns) + Frame (45.6%) vs
      Bout (1/17, 5.9%) weight collapse bars.
  - Bottom-right: Pure-black ΔE_prot (V70A - DM, MV/cm, eps = 4) reversal axis:
      Equal-run (9/9 drop): +1.22 -> -1.04 MV/cm; Pooled (3/9 flip): +2.47 -> -2.47 MV/cm.
"""
from __future__ import annotations

import pathlib
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import FancyArrowPatch
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

NPZ_GB = ROOT / "results" / "phase2_audits" / "3u7q_group_b_per_frame.npz"
ASSETS = ROOT / "manuscript" / "figures" / "pymol_assets"
SUB_DIR = ROOT / "manuscript" / "acs_catalysis_submission"
OUT_PNG = SUB_DIR / "TOC_Graphic_ACSCatalysis.png"
OUT_TIF = SUB_DIR / "TOC_Graphic_ACSCatalysis.tif"

BLACK = "#000000"
DARK_GRAY = "#4d4d4d"
MID_GRAY = "#8c8c8c"
LIGHT_GRAY = "#d9d9d9"

INK_NAVY = "#2166ac"
INK_SAND = "#f3e5d8"
INK_VERMILION = "#c84b31"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
})


def _load_toc_metrics() -> dict:
    npz = np.load(NPZ_GB)
    v_keys = ["V70A_data_md1", "V70A_data_md2", "V70A_data_md3"]
    d_keys = ["DM_data_md1", "DM_data_md2", "DM_data_md3"]

    def stats_for(keys: list[str]):
        all_e, run_means, run_bout_means, bout_means, bout_counts = [], [], [], [], []
        n_in, n_out = 0, 0
        r3_d = None
        r3_start_ns = 0.0
        for k in keys:
            dist = npz[f"{k}_dist_A"].astype(float)
            a1 = npz[f"{k}_theta_O_deg"].astype(float)
            a2 = npz[f"{k}_theta_O1_deg"].astype(float)
            ef = npz[f"{k}_E_prot_eps4"].astype(float)
            hit = (dist <= 4.50) & (a1 >= 60.0) & (a1 <= 120.0) & (a2 >= 60.0) & (a2 <= 120.0)
            n_in += int(np.sum(hit & (dist <= 4.15)))
            n_out += int(np.sum(hit & (dist > 4.15)))
            all_e.append(ef[hit])
            run_means.append(float(np.mean(ef[hit])))
            ix = np.flatnonzero(dist <= 4.50)
            bid = np.zeros(len(dist), dtype=int)
            bid[ix] = np.cumsum(np.r_[True, np.diff(ix) > 5])
            hb = np.unique(bid[hit])
            rb = [float(np.mean(ef[hit & (bid == b)])) for b in hb]
            bc = [int(np.sum(hit & (bid == b))) for b in hb]
            run_bout_means.append(float(np.mean(rb)))
            bout_means.extend(rb)
            bout_counts.extend(bc)
            if k == "V70A_data_md3":
                r3_d = dist
                r3_start_ns = float(np.flatnonzero(bid == hb[-1])[0]) * 0.1
        tot = n_in + n_out
        return {
            "tot_hits": tot,
            "in_pct": 100.0 * n_in / tot,
            "out_pct": 100.0 * n_out / tot,
            "fw": float(np.mean(np.concatenate(all_e))),
            "rw": float(np.mean(run_means)),
            "rb": float(np.mean(run_bout_means)),
            "bw": float(np.mean(bout_means)),
            "bout_counts": bout_counts,
            "r3_d": r3_d,
            "r3_start_ns": r3_start_ns,
        }

    sv, sd = stats_for(v_keys), stats_for(d_keys)
    return {
        "sv": sv,
        "v_in": sv["in_pct"],
        "v_out": sv["out_pct"],
        "d_in": sd["in_pct"],
        "d_out": sd["out_pct"],
        "d_fw": sv["fw"] - sd["fw"],
        "d_rw": sv["rw"] - sd["rw"],
        "d_rb": sv["rb"] - sd["rb"],
        "d_bw": sv["bw"] - sd["bw"],
        "t_ns": np.arange(len(sv["r3_d"])) * 0.1,
        "d3": sv["r3_d"],
        "start_ns": sv["r3_start_ns"],
    }


def _load_crop(name: str, box_frac: tuple[float, float, float, float], white_alpha: bool = True) -> np.ndarray:
    im = Image.open(ASSETS / name).convert("RGBA")
    w, h = im.size
    x0, y0, x1, y1 = int(w * box_frac[0]), int(h * box_frac[1]), int(w * box_frac[2]), int(h * box_frac[3])
    arr = np.asarray(im.crop((x0, y0, x1, y1))).copy()
    if white_alpha:
        is_w = (arr[..., 0] > 246) & (arr[..., 1] > 246) & (arr[..., 2] > 246)
        arr[..., 3] = np.where(is_w, 0, 255)
    return arr


def _place_img(ax, arr: np.ndarray, box: tuple[float, float, float, float], zorder: int = 3) -> None:
    x0, x1, y0, y1 = box
    bw, bh = x1 - x0, y1 - y0
    ih, iw = arr.shape[:2]
    ar_img = iw / ih
    ar_box = bw / bh
    if ar_img > ar_box:
        nh = bw / ar_img
        cy = 0.5 * (y0 + y1)
        ext = [x0, x1, cy - nh / 2, cy + nh / 2]
    else:
        nw = bh * ar_img
        cx = 0.5 * (x0 + x1)
        ext = [cx - nw / 2, cx + nw / 2, y0, y1]
    ax.imshow(arr, extent=ext, aspect="auto", zorder=zorder)


def main() -> int:
    m = _load_toc_metrics()
    fig = plt.figure(figsize=(3.25, 1.75), dpi=300, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 3.25)
    ax.set_ylim(0, 1.75)
    ax.axis("off")

    # === LEFT HALF (x = 0.03..1.73): 2x2 PyMOL Active-Site Grid of ALL FOUR Enzyme Systems ===
    ax.text(0.88, 1.665, "Four enzyme systems · 32 MD runs", ha="center", va="center",
            fontsize=5.8, fontweight="bold", color=BLACK)

    ax.plot([0.88, 0.88], [0.06, 1.56], color=LIGHT_GRAY, lw=0.60, zorder=2)
    ax.plot([0.04, 1.72], [0.81, 0.81], color=LIGHT_GRAY, lw=0.60, zorder=2)

    img_u7q = _load_crop("pymol_3u7q_dm.png", (0.14, 0.08, 0.98, 0.95), white_alpha=True)
    _place_img(ax, img_u7q, (0.05, 0.85, 0.92, 1.44), zorder=3)
    ax.text(0.05, 1.51, "3U7Q (FeMo-co)", ha="left", va="center", fontsize=5.2, fontweight="bold", color=BLACK)
    ax.text(0.45, 0.865, f"{m['v_in']:.0f}% in vs {m['d_out']:.0f}% out", ha="center", va="center", fontsize=4.7, color=DARK_GRAY)

    img_pla = _load_crop("pymol_pla2g15.png", (0.06, 0.02, 0.94, 0.98), white_alpha=True)
    _place_img(ax, img_pla, (0.91, 1.71, 0.92, 1.44), zorder=3)
    ax.text(0.92, 1.51, "Human PLA2G15", ha="left", va="center", fontsize=5.2, fontweight="bold", color=BLACK)
    ax.text(1.31, 0.865, "0.05 Å · BB field", ha="center", va="center", fontsize=4.7, color=DARK_GRAY)

    img_aox = _load_crop("pymol_aox1.png", (0.15, 0.25, 0.74, 0.84), white_alpha=True)
    _place_img(ax, img_aox, (0.05, 0.85, 0.16, 0.68), zorder=3)
    ax.text(0.05, 0.745, "Human AOX1", ha="left", va="center", fontsize=5.2, fontweight="bold", color=BLACK)
    ax.text(0.45, 0.095, "Probe · [2Fe-2S]", ha="center", va="center", fontsize=4.7, color=DARK_GRAY)

    img_pet = _load_crop("pymol_ispetase.png", (0.06, 0.04, 0.92, 0.98), white_alpha=True)
    _place_img(ax, img_pet, (0.91, 1.71, 0.16, 0.68), zorder=3)
    ax.text(0.92, 0.745, "IsPETase", ha="left", va="center", fontsize=5.2, fontweight="bold", color=BLACK)
    ax.text(1.31, 0.095, "Min2 loss (68.9°)", ha="center", va="center", fontsize=4.7, color=DARK_GRAY)

    # Vertical main divider
    ax.plot([1.77, 1.77], [0.06, 1.69], color=BLACK, lw=0.70, zorder=2)

    # === TOP-RIGHT: Real V70A Trajectory + Weight Collapse ===
    ax.text(2.53, 1.665, "Encounter weighting (3U7Q)", ha="center", va="center",
            fontsize=5.7, fontweight="bold", color=BLACK)

    ax_tr = fig.add_axes([2.02 / 3.25, 1.32 / 1.75, 1.11 / 3.25, 0.275 / 1.75], zorder=5)
    t_ns, d3 = m["t_ns"], m["d3"]
    ax_tr.axvspan(m["start_ns"], 200.0, facecolor=INK_SAND, alpha=0.92, zorder=1)
    ax_tr.axvline(m["start_ns"], color=INK_VERMILION, ls="--", lw=0.65, zorder=3)
    ax_tr.axhline(4.50, color=BLACK, ls=":", lw=0.60, zorder=3)
    ax_tr.plot(t_ns[::2], d3[::2], color="#1f3a52", lw=0.42, zorder=2)
    ax_tr.text(135, 6.45, "120 hits (>66 ns)", ha="center", va="center", fontsize=4.7, fontweight="bold", color=INK_VERMILION)
    ax_tr.set_xlim(0, 200); ax_tr.set_ylim(3.0, 7.6)
    ax_tr.set_xticks([0, 100, 200]); ax_tr.set_xticklabels(["0", "100", "200 ns"], fontsize=4.5, color=BLACK)
    ax_tr.set_yticks([4, 6]); ax_tr.set_yticklabels(["4", "6"], fontsize=4.5, color=BLACK)
    ax_tr.tick_params(length=1.8, width=0.55, pad=1.0)
    ax_tr.set_ylabel("Fe2–C", fontsize=4.6, color=BLACK, labelpad=1.2)
    for sp in ("top", "right"): ax_tr.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax_tr.spines[sp].set_linewidth(0.60); ax_tr.spines[sp].set_color(BLACK)

    ax_wb = fig.add_axes([2.02 / 3.25, 0.99 / 1.75, 1.11 / 3.25, 0.215 / 1.75], zorder=5)
    b_counts = m["sv"]["bout_counts"]
    n_bouts = len(b_counts)
    cx = 0.0
    for idx_b, cnt in enumerate(b_counts):
        wp = 100.0 * cnt / m["sv"]["tot_hits"]
        fc = INK_VERMILION if idx_b == n_bouts - 1 else "#d6e0ea"
        ax_wb.barh([1], [wp], left=[cx], height=0.64, color=fc, edgecolor=BLACK if idx_b == n_bouts - 1 else "#8a99a8", lw=0.32)
        cx += wp
    for idx_b in range(n_bouts):
        wp = 100.0 / n_bouts
        fc = INK_VERMILION if idx_b == n_bouts - 1 else "#d6e0ea"
        ax_wb.barh([0], [wp], left=[idx_b * wp], height=0.64, color=fc, edgecolor=BLACK if idx_b == n_bouts - 1 else "#8a99a8", lw=0.32)
    halo_w = [pe.withStroke(linewidth=1.5, foreground="white")]
    ax_wb.text(77.0, 1, "45.6%", ha="center", va="center", fontsize=4.7, fontweight="bold", color="white")
    ax_wb.text(46.0, 0, f"1/{n_bouts} ({100.0 / n_bouts:.1f}%)", ha="center", va="center", fontsize=4.7, fontweight="bold", color=BLACK, path_effects=halo_w)
    ax_wb.set_yticks([1, 0]); ax_wb.set_yticklabels(["Frame", "Bout"], fontsize=4.7, color=BLACK)
    ax_wb.set_xlim(0, 100); ax_wb.set_ylim(-0.55, 1.55); ax_wb.set_xticks([])
    ax_wb.tick_params(length=0, pad=1.8)
    for sp in ("top", "right", "bottom"): ax_wb.spines[sp].set_visible(False)
    ax_wb.spines["left"].set_linewidth(0.60); ax_wb.spines["left"].set_color(BLACK)

    # Horizontal divider on right
    ax.plot([1.83, 3.21], [0.94, 0.94], color=LIGHT_GRAY, lw=0.65, zorder=2)

    # === BOTTOM-RIGHT: ΔE_prot Reversal Axis ===
    xm = 2.53
    halo = [pe.withStroke(linewidth=1.8, foreground="white")]
    ax.text(xm, 0.875, "$\\Delta E_{\\mathrm{prot}}$ (V70A − DM, MV/cm)", ha="center", va="center",
            fontsize=5.35, fontweight="bold", color=BLACK)

    zx = xm + 0.01
    sc = 0.56 / 3.0
    ya_bot, ya_top = 0.195, 0.785
    ax.plot([zx, zx], [ya_bot, ya_top], color=MID_GRAY, lw=0.70, ls="--", zorder=2)
    ax.plot([zx - 3.0 * sc, zx + 3.0 * sc], [ya_bot, ya_bot], color=BLACK, lw=0.65, zorder=3)
    for tv, tl in [(-2, "\u22122"), (0, "0"), (2, "+2")]:
        tx = zx + tv * sc
        ax.plot([tx, tx], [ya_bot - 0.022, ya_bot], color=BLACK, lw=0.65, zorder=3)
        ax.text(tx, ya_bot - 0.038, tl, ha="center", va="top", fontsize=4.8, color=BLACK)

    y1 = 0.655
    x1_f, x1_b = zx + m["d_rw"] * sc, zx + m["d_rb"] * sc
    ax.text(xm, y1 + 0.088, "Equal-run (9/9 ↓)", ha="center", va="center",
            fontsize=5.0, fontweight="bold", color=BLACK, path_effects=halo, zorder=7)
    ax.add_patch(FancyArrowPatch((x1_f, y1), (x1_b, y1), arrowstyle="-|>,head_length=3.2,head_width=2.1",
                                 lw=1.25, color=BLACK, zorder=5))
    ax.scatter([x1_f], [y1], s=18, color=INK_NAVY, edgecolor=BLACK, lw=0.60, zorder=6)
    ax.scatter([x1_b], [y1], s=18, marker="s", color=INK_VERMILION, edgecolor=BLACK, lw=0.60, zorder=6)
    ax.text(x1_f + 0.05, y1, f"+{m['d_rw']:.2f}", ha="left", va="center", fontsize=4.9, fontweight="bold", color=BLACK)
    ax.text(x1_b - 0.05, y1, f"\u2212{abs(m['d_rb']):.2f}", ha="right", va="center", fontsize=4.9, fontweight="bold", color=INK_VERMILION)

    y2 = 0.355
    x2_f, x2_b = zx + m["d_fw"] * sc, zx + m["d_bw"] * sc
    ax.text(xm, y2 + 0.088, "Pooled (3/9 flip)", ha="center", va="center",
            fontsize=5.0, fontweight="bold", color=BLACK, path_effects=halo, zorder=7)
    ax.add_patch(FancyArrowPatch((x2_f, y2), (x2_b, y2), arrowstyle="-|>,head_length=3.2,head_width=2.1",
                                 lw=1.25, color=BLACK, zorder=5))
    ax.scatter([x2_f], [y2], s=18, color=INK_NAVY, edgecolor=BLACK, lw=0.60, zorder=6)
    ax.scatter([x2_b], [y2], s=18, marker="s", color=INK_VERMILION, edgecolor=BLACK, lw=0.60, zorder=6)
    ax.text(x2_f, y2 - 0.085, f"+{m['d_fw']:.2f}", ha="center", va="center", fontsize=4.9, fontweight="bold", color=BLACK)
    ax.text(x2_b, y2 - 0.085, f"\u2212{abs(m['d_bw']):.2f}", ha="center", va="center", fontsize=4.9, fontweight="bold", color=INK_VERMILION)

    yl = 0.055
    ax.scatter([xm - 0.38], [yl], s=13, color=INK_NAVY, edgecolor=BLACK, lw=0.50, zorder=6)
    ax.text(xm - 0.33, yl, "Frame", ha="left", va="center", fontsize=4.8, color=BLACK)
    ax.scatter([xm + 0.03], [yl], s=13, marker="s", color=INK_VERMILION, edgecolor=BLACK, lw=0.50, zorder=6)
    ax.text(xm + 0.08, yl, "Encounter", ha="left", va="center", fontsize=4.8, color=BLACK)

    SUB_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=300, facecolor="white")
    plt.close(fig)

    im = Image.open(OUT_PNG).convert("RGB")
    assert im.size == (975, 525), f"Unexpected TOC size: {im.size}"
    im.save(OUT_TIF, format="TIFF", dpi=(300, 300), compression="tiff_lzw")
    print(f"[OK] {OUT_PNG} ({im.size[0]} x {im.size[1]} px)")
    print(f"[OK] {OUT_TIF} ({im.size[0]} x {im.size[1]} px)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
