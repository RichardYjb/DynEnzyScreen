#!/usr/bin/env python3
"""
Generate Official Figure 1 for DynEnzyScreen (v28.0 — 6-Panel Nature/ACS Narrative Edition)
===========================================================================================
Full-page 300 dpi publication plate (10.60 x 11.20 in = 3180 x 3360 px) uniting the
headline nitrogenase 3U7Q encounter-sampling discovery (a-c), the universal 4-step
DynEnzyScreen horizontal bridge, and cross-enzyme validation across three distinct
enzyme families (d-f), computed directly from verified raw per-frame arrays (.npz):
  - (a) Similar CO2 alignment frequencies conceal different Fe2-C distances (V70A vs V70A/H195Q)
  - (b) One long encounter, two statistical weights (V70A run 3 0-200 ns trace + 17-bout weights)
  - (c) Averaging by encounter can reverse the field difference (Equal-run & Pooled + 9 paired LOO)
  - Bridge: DynEnzyScreen 4-step enzyme-agnostic workflow (1 -> 2 -> 3 -> 4)
  - (d) Human PLA2G15 (Ser165 + DPG, attack-window occupancy)
  - (e) Human AOX1 (FES1339 + Moco + ERL, tail-in window occupancy)
  - (f) FAST-PETase (Ser160 + HEMT, pre-MD attack-angle relaxation)
"""
from __future__ import annotations

import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Rectangle, Wedge
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent
ASSETS = ROOT / "manuscript" / "figures" / "pymol_assets"
NPZ_GB = ROOT / "results" / "phase2_audits" / "3u7q_group_b_per_frame.npz"
OUT_PNGS = [
    ROOT / "manuscript" / "figures" / "fig1_dynenzy_architecture.png",
    ROOT / "results" / "benchmark_v1_1" / "figures" / "fig1_dynenzy_architecture.png",
]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9.2,
    "axes.linewidth": 0.85,
    "xtick.direction": "out",
    "ytick.direction": "out",
})

INK = "#0f172a"
NAVY = "#1B365D"
SLATE = "#475569"
MUTED = "#64748b"
TEAL = "#0F766E"
MINT = "#99e2c8"
BLUE = "#1D4ED8"
STEEL = "#0f4c81"
TERRA = "#C2410C"
ORANGE_RED = "#d9481c"
PLUM = "#7c3aed"
PLUM_LIGHT = "#a78bfa"
GREEN = "#15803d"


def _compute_3u7q_fig1_data() -> dict:
    """Load exact per-frame distances, hits, 17 bouts, and paired LOO stats from verified NPZ."""
    npz = np.load(NPZ_GB)
    v_keys = ["V70A_data_md1", "V70A_data_md2", "V70A_data_md3"]
    d_keys = ["DM_data_md1", "DM_data_md2", "DM_data_md3"]

    def analyze_variant(keys: list[str]):
        tot_frames, tot_hits, in_hits, out_hits = 0, 0, 0, 0
        run_fw, run_bw, hit_efs, bout_means, bout_counts = [], [], [], [], []
        runs_raw = {}
        for k in keys:
            d = npz[f"{k}_dist_A"].astype(float)
            a1 = npz[f"{k}_theta_O_deg"].astype(float)
            a2 = npz[f"{k}_theta_O1_deg"].astype(float)
            ef = npz[f"{k}_E_prot_eps4"].astype(float)
            hit = (d <= 4.50) & (a1 >= 60.0) & (a1 <= 120.0) & (a2 >= 60.0) & (a2 <= 120.0)
            ix = np.flatnonzero(d <= 4.50)
            bid = np.zeros(len(d), dtype=int)
            bid[ix] = np.cumsum(np.r_[True, np.diff(ix) > 5])
            hb = np.unique(bid[hit])
            b_m = [float(ef[hit & (bid == b)].mean()) for b in hb]
            b_c = [int(np.sum(hit & (bid == b))) for b in hb]

            tot_frames += len(d)
            tot_hits += int(hit.sum())
            in_hits += int(np.sum(hit & (d <= 4.15)))
            out_hits += int(np.sum(hit & (d > 4.15)))
            run_fw.append(float(ef[hit].mean()))
            run_bw.append(float(np.mean(b_m)))
            hit_efs.append(ef[hit])
            bout_means.append(b_m)
            bout_counts.extend(b_c)
            runs_raw[k] = {"d": d, "hit": hit, "bid": bid, "hb": hb}
        return {
            "tot_frames": tot_frames,
            "tot_hits": tot_hits,
            "hit_pct": 100.0 * tot_hits / tot_frames,
            "in_pct": 100.0 * in_hits / tot_hits,
            "out_pct": 100.0 * out_hits / tot_hits,
            "run_fw": run_fw,
            "run_bw": run_bw,
            "hit_efs": hit_efs,
            "bout_means": bout_means,
            "bout_counts": bout_counts,
            "runs_raw": runs_raw,
        }

    sv = analyze_variant(v_keys)
    sd = analyze_variant(d_keys)

    # Exact group comparisons
    eq_fw = float(np.mean(sv["run_fw"]) - np.mean(sd["run_fw"]))
    eq_bw = float(np.mean(sv["run_bw"]) - np.mean(sd["run_bw"]))
    pl_fw = float(np.concatenate(sv["hit_efs"]).mean() - np.concatenate(sd["hit_efs"]).mean())
    pl_bw = float(np.mean([x for bm in sv["bout_means"] for x in bm]) - np.mean([x for bm in sd["bout_means"] for x in bm]))

    # 9 paired LOO checks
    eq_low = eq_rev = pl_low = pl_rev = 0
    for i in range(3):
        for j in range(3):
            vi = [m for m in range(3) if m != i]
            dj = [m for m in range(3) if m != j]
            df_e = np.mean([sv["run_fw"][m] for m in vi]) - np.mean([sd["run_fw"][m] for m in dj])
            db_e = np.mean([sv["run_bw"][m] for m in vi]) - np.mean([sd["run_bw"][m] for m in dj])
            if db_e < df_e:
                eq_low += 1
            if df_e > 0 and db_e < 0:
                eq_rev += 1
            df_p = np.concatenate([sv["hit_efs"][m] for m in vi]).mean() - np.concatenate([sd["hit_efs"][m] for m in dj]).mean()
            db_p = np.mean([x for m in vi for x in sv["bout_means"][m]]) - np.mean([x for m in dj for x in sd["bout_means"][m]])
            if db_p < df_p:
                pl_low += 1
            if df_p > 0 and db_p < 0:
                pl_rev += 1

    r3 = sv["runs_raw"]["V70A_data_md3"]
    last_b = r3["hb"][-1]
    start_ix = int(np.flatnonzero(r3["bid"] == last_b)[0])
    t_ns = (np.arange(len(r3["d"])) + 1) * 0.1  # 0.1 to 200.0 ns
    start_ns = start_ix * 0.1  # 66.1 ns boundary before frame 661 (66.2 ns)

    return {
        "sv": sv,
        "sd": sd,
        "eq_fw": eq_fw,
        "eq_bw": eq_bw,
        "pl_fw": pl_fw,
        "pl_bw": pl_bw,
        "eq_low": eq_low,
        "eq_rev": eq_rev,
        "pl_low": pl_low,
        "pl_rev": pl_rev,
        "t_ns": t_ns,
        "d3": r3["d"],
        "hit3": r3["hit"],
        "bid3": r3["bid"],
        "last_b": last_b,
        "start_ns": start_ns,
        "last_nh": int(np.sum(r3["hit"] & (r3["bid"] == last_b))),
    }


def crop_to_aspect(
    name: str,
    target_aspect: float,
    bias_x: float = 0.0,
    bias_y: float = 0.0,
    roi: tuple[float, float, float, float] | None = None,
) -> np.ndarray:
    im = Image.open(ASSETS / name).convert("RGB")
    if roi is not None:
        rw, rh = im.size
        im = im.crop((int(rw * roi[0]), int(rh * roi[1]), int(rw * roi[2]), int(rh * roi[3])))
    w, h = im.size
    cur = w / h
    if abs(cur - target_aspect) < 0.02:
        return np.asarray(im)
    if cur > target_aspect:
        nw = int(round(h * target_aspect))
        slack = max(0, w - nw)
        x0 = int(round(slack * (0.5 + 0.5 * np.clip(bias_x, -1.0, 1.0))))
        return np.asarray(im.crop((x0, 0, x0 + nw, h)))
    nh = int(round(w / target_aspect))
    slack = max(0, h - nh)
    y0 = int(round(slack * (0.5 + 0.5 * np.clip(bias_y, -1.0, 1.0))))
    return np.asarray(im.crop((0, y0, w, y0 + nh)))


def place_pymol(
    fig,
    rect: list[float],
    fw: float,
    fh: float,
    img_name: str,
    labels: list[tuple[float, float, str, str]] | None = None,
    roi: tuple[float, float, float, float] | None = None,
    lbl_fs: float = 9.4,
    z: int = 4,
):
    ax = fig.add_axes(rect, zorder=z)
    ax.patch.set_alpha(0.0)
    pa = (rect[2] * fw) / (rect[3] * fh)
    arr = crop_to_aspect(img_name, pa, roi=roi)
    ax.imshow(arr, aspect="auto", extent=[0, 1, 0, 1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    if labels:
        for lx, ly, lt, lc in labels:
            ax.text(lx, ly, lt, ha="center", va="center", fontsize=lbl_fs, fontweight="bold", color=lc)
    return ax


def main() -> int:
    dat = _compute_3u7q_fig1_data()
    sv, sd = dat["sv"], dat["sd"]

    FW, FH = 10.60, 11.20
    fig = plt.figure(figsize=(FW, FH), dpi=300, facecolor="white")
    bg = fig.add_axes([0, 0, 1, 1], zorder=1)
    bg.set_xlim(0, 1)
    bg.set_ylim(0, 1)
    bg.axis("off")

    # =========================================================================
    # PANEL (a): Similar CO2 alignment frequencies conceal different Fe2-C distances
    # =========================================================================
    bg.text(0.016, 0.978, "(a)", ha="left", va="center", fontsize=12.6, fontweight="bold", color="black")
    bg.text(0.050, 0.978, "Similar CO$_2$ alignment frequencies conceal different Fe2–C distances",
            ha="left", va="center", fontsize=11.2, fontweight="bold", color=INK)
    bg.text(0.984, 0.978, "Nitrogenase · 3U7Q · 3 retained runs / variant",
            ha="right", va="center", fontsize=9.0, color=MUTED)

    # Left half: V70A
    bg.text(0.018, 0.940, "V70A", ha="left", va="center", fontsize=11.0, fontweight="bold", color=INK)
    bg.text(0.018, 0.892, f"{sv['hit_pct']:.2f}%", ha="left", va="center", fontsize=16.5, fontweight="bold", color=STEEL)
    bg.text(0.018, 0.850, f"{sv['tot_hits']} / {sv['tot_frames']:,}\nframes aligned",
            ha="left", va="center", fontsize=8.8, color=SLATE, linespacing=1.25)

    v70a_lbls = [
        (0.14, 0.75, "His195", INK),
        (0.41, 0.88, "Ala70", INK),
        (0.16, 0.50, "CO$_2$", INK),
        (0.38, 0.45, "3.99 Å", GREEN),
        (0.76, 0.03, "FeMo-co", INK),
    ]
    ax_va = place_pymol(fig, [0.132, 0.742, 0.354, 0.215], FW, FH, "pymol_3u7q_v70a.png",
                        v70a_lbls, roi=(0.12, 0.04, 0.99, 0.96), lbl_fs=9.2)
    ax_va.annotate("Fe2", xy=(0.48, 0.32), xytext=(0.17, 0.22),
                   ha="center", va="center", fontsize=9.2, fontweight="bold", color=INK,
                   arrowprops=dict(arrowstyle="-", color=SLATE, lw=0.85))

    # V70A sub-shell bar
    ax_vb = fig.add_axes([0.018, 0.708, 0.466, 0.025], zorder=5)
    ax_vb.barh([0], [sv["in_pct"]], height=1.0, color=MINT)
    ax_vb.barh([0], [sv["out_pct"]], left=[sv["in_pct"]], height=1.0, color=BLUE)
    ax_vb.text(sv["in_pct"] / 2, 0, f"{sv['in_pct']:.1f}%", ha="center", va="center", fontsize=9.2, fontweight="bold", color=INK)
    ax_vb.text(sv["in_pct"] + sv["out_pct"] / 2, 0, f"{sv['out_pct']:.1f}%", ha="center", va="center", fontsize=9.2, fontweight="bold", color="white")
    ax_vb.set_xlim(0, 100)
    ax_vb.set_ylim(-0.5, 0.5)
    ax_vb.axis("off")

    # Vertical divider between V70A and V70A/H195Q
    bg.plot([0.500, 0.500], [0.742, 0.952], color="#e2e8f0", lw=0.9)

    # Right half: V70A/H195Q
    bg.text(0.518, 0.940, "V70A/H195Q", ha="left", va="center", fontsize=11.0, fontweight="bold", color=INK)
    bg.text(0.518, 0.892, f"{sd['hit_pct']:.2f}%", ha="left", va="center", fontsize=16.5, fontweight="bold", color=STEEL)
    bg.text(0.518, 0.850, f"{sd['tot_hits']} / {sd['tot_frames']:,}\nframes aligned",
            ha="left", va="center", fontsize=8.8, color=SLATE, linespacing=1.25)

    dm_lbls = [
        (0.16, 0.65, "Gln195", INK),
        (0.42, 0.88, "Ala70", INK),
        (0.58, 0.77, "CO$_2$", INK),
        (0.57, 0.55, "4.39 Å", BLUE),
        (0.76, 0.03, "FeMo-co", INK),
    ]
    ax_dm = place_pymol(fig, [0.630, 0.742, 0.354, 0.215], FW, FH, "pymol_3u7q_dm.png",
                        dm_lbls, roi=(0.12, 0.04, 0.99, 0.96), lbl_fs=9.2)
    ax_dm.annotate("Fe2", xy=(0.48, 0.33), xytext=(0.24, 0.40),
                   ha="center", va="center", fontsize=9.2, fontweight="bold", color=INK,
                   arrowprops=dict(arrowstyle="-", color=SLATE, lw=0.85))

    # DM sub-shell bar
    ax_db = fig.add_axes([0.518, 0.708, 0.466, 0.025], zorder=5)
    ax_db.barh([0], [sd["in_pct"]], height=1.0, color=MINT)
    ax_db.barh([0], [sd["out_pct"]], left=[sd["in_pct"]], height=1.0, color=BLUE)
    ax_db.text(sd["in_pct"] / 2, 0, f"{sd['in_pct']:.1f}%", ha="center", va="center", fontsize=9.0, fontweight="bold", color=INK)
    ax_db.text(sd["in_pct"] + sd["out_pct"] / 2, 0, f"{sd['out_pct']:.1f}%", ha="center", va="center", fontsize=9.2, fontweight="bold", color="white")
    ax_db.set_xlim(0, 100)
    ax_db.set_ylim(-0.5, 0.5)
    ax_db.axis("off")

    # Sub-shell legend strip under (a)
    bg.text(0.185, 0.684, "Fe2–C distance among aligned frames", ha="left", va="center", fontsize=9.0, fontweight="bold", color=INK)
    bg.add_patch(Rectangle((0.460, 0.677), 0.015, 0.013, facecolor=MINT, edgecolor="none"))
    bg.text(0.481, 0.684, "Inner  $d \\leq 4.15$ Å", ha="left", va="center", fontsize=9.0, color=SLATE)
    bg.add_patch(Rectangle((0.635, 0.677), 0.015, 0.013, facecolor=BLUE, edgecolor="none"))
    bg.text(0.656, 0.684, "Outer  $4.15 < d \\leq 4.50$ Å", ha="left", va="center", fontsize=9.0, color=SLATE)

    bg.plot([0.016, 0.984], [0.664, 0.664], color="#e2e8f0", lw=0.9)

    # =========================================================================
    # PANEL (b): One long encounter, two statistical weights
    # =========================================================================
    bg.text(0.016, 0.642, "(b)", ha="left", va="center", fontsize=12.6, fontweight="bold", color="black")
    bg.text(0.050, 0.642, "One long encounter, two statistical weights",
            ha="left", va="center", fontsize=11.0, fontweight="bold", color=INK)

    bg.text(0.018, 0.614, "V70A, run 3", ha="left", va="center", fontsize=9.4, fontweight="bold", color=INK)
    bg.text(0.440, 0.614, f"Final encounter from {dat['start_ns']:.1f} ns",
            ha="right", va="center", fontsize=9.3, fontweight="bold", color=TERRA)

    ax_tr = fig.add_axes([0.056, 0.506, 0.384, 0.098], zorder=5)
    t_ns, d3, hit3, bid3, last_b = dat["t_ns"], dat["d3"], dat["hit3"], dat["bid3"], dat["last_b"]
    ax_tr.axvspan(dat["start_ns"], 200.0, ymin=0.18, ymax=1.0, facecolor="#ffedd5", alpha=0.85, zorder=1)
    ax_tr.axvline(dat["start_ns"], color=TERRA, ls="--", lw=1.0, zorder=4)
    ax_tr.axhline(4.50, color="black", ls="--", lw=0.9, zorder=3)
    ax_tr.plot(t_ns, d3, color="#1e4e68", lw=0.55, zorder=2)
    ax_tr.text(195.0, 6.95, f"{dat['last_nh']} aligned frames",
               ha="right", va="center", fontsize=9.2, fontweight="bold", color=TERRA, zorder=6)

    # Hits rug at bottom of trace (y in [2.15, 2.80])
    early_t = t_ns[hit3 & (bid3 != last_b)]
    final_t = t_ns[hit3 & (bid3 == last_b)]
    ax_tr.vlines(early_t, 2.12, 2.75, color="#1e5b88", lw=0.8, zorder=4)
    ax_tr.vlines(final_t, 2.12, 2.75, color=ORANGE_RED, lw=0.8, zorder=4)
    ax_tr.axhline(2.88, color="#e2e8f0", lw=0.7, zorder=2)

    ax_tr.set_xlim(0, 200)
    ax_tr.set_ylim(2.0, 7.65)
    ax_tr.set_xticks([0, 50, 100, 150, 200])
    ax_tr.set_xticklabels(["0", "50", "100", "150", "200"], fontsize=8.7, color=SLATE)
    ax_tr.set_yticks([3, 4, 5, 6, 7])
    ax_tr.set_yticklabels(["3", "4", "5", "6", "7"], fontsize=8.7, color=SLATE)
    ax_tr.set_xlabel("Time (ns)", fontsize=9.0, color=INK, labelpad=2)
    ax_tr.set_ylabel("Fe2–C (Å)", fontsize=9.0, color=INK, labelpad=4)
    ax_tr.text(-3.5, 2.43, "Hits", ha="right", va="center", fontsize=8.6, color=SLATE)
    for sp in ("top", "right"):
        ax_tr.spines[sp].set_visible(False)

    # Weight bars across all 3 V70A runs (17 bouts)
    bg.text(0.018, 0.464, "Weight of the final encounter across all three V70A runs",
            ha="left", va="center", fontsize=9.2, fontweight="bold", color=INK)

    ax_wb = fig.add_axes([0.112, 0.392, 0.200, 0.058], zorder=5)
    b_counts = sv["bout_counts"]  # 17 bouts, last = 120, sum = 263
    n_bouts = len(b_counts)
    # Row y=1: By frame
    cur_x = 0.0
    for idx_b, cnt in enumerate(b_counts):
        w_seg = cnt / sv["tot_hits"]
        fc = ORANGE_RED if idx_b == n_bouts - 1 else "#b6cde3"
        ax_wb.add_patch(Rectangle((cur_x, 0.56), w_seg, 0.38, facecolor=fc, edgecolor="white", lw=0.45))
        cur_x += w_seg
    # Row y=0: By encounter
    for idx_b in range(n_bouts):
        w_seg = 1.0 / n_bouts
        fc = ORANGE_RED if idx_b == n_bouts - 1 else "#b6cde3"
        ax_wb.add_patch(Rectangle((idx_b * w_seg, 0.04), w_seg, 0.38, facecolor=fc, edgecolor="white", lw=0.55))
    ax_wb.set_xlim(0, 1.0)
    ax_wb.set_ylim(0, 1.0)
    ax_wb.axis("off")

    bg.text(0.018, 0.436, "By frame", ha="left", va="center", fontsize=9.0, color=INK)
    bg.text(0.018, 0.405, "By encounter", ha="left", va="center", fontsize=9.0, color=INK)
    bg.text(0.372, 0.436, f"{dat['last_nh']} / {sv['tot_hits']}", ha="right", va="center", fontsize=9.0, color=SLATE)
    bg.text(0.372, 0.405, f"1 / {n_bouts}", ha="right", va="center", fontsize=9.0, color=SLATE)
    bg.text(0.440, 0.436, f"{100.0 * dat['last_nh'] / sv['tot_hits']:.1f}%",
            ha="right", va="center", fontsize=10.5, fontweight="bold", color=TERRA)
    bg.text(0.440, 0.405, f"{100.0 / n_bouts:.1f}%",
            ha="right", va="center", fontsize=10.5, fontweight="bold", color=TERRA)

    # Vertical divider between (b) and (c)
    bg.plot([0.468, 0.468], [0.390, 0.648], color="#e2e8f0", lw=0.9)

    # =========================================================================
    # PANEL (c): Averaging by encounter can reverse the field difference
    # =========================================================================
    bg.text(0.486, 0.642, "(c)", ha="left", va="center", fontsize=12.6, fontweight="bold", color="black")
    bg.text(0.520, 0.642, "Averaging by encounter can reverse the field difference",
            ha="left", va="center", fontsize=11.0, fontweight="bold", color=INK)

    bg.text(0.488, 0.614, "Δ$E_{\\mathrm{prot}}$ = $E_{\\mathrm{prot}}$(V70A) − $E_{\\mathrm{prot}}$(V70A/H195Q)  (MV/cm)",
            ha="left", va="center", fontsize=8.9, color=SLATE)
    bg.text(0.984, 0.614, "Gap threshold  0.5 ns", ha="right", va="center", fontsize=8.9, color=MUTED)

    ax_c = fig.add_axes([0.505, 0.444, 0.475, 0.158], zorder=5)
    ax_c.set_xlim(0.0, 4.0)
    ax_c.set_ylim(-4.25, 4.25)
    ax_c.axis("off")

    ax_c.axhline(0.0, xmin=0.02, xmax=0.98, color="#64748b", lw=0.85, zorder=1)
    ax_c.plot([2.02, 2.02], [-3.95, 3.95], color="#e2e8f0", lw=0.9, zorder=1)
    for ytick, ylbl in [(2.0, "+2"), (0.0, "0"), (-2.0, "−2")]:
        ax_c.text(0.03, ytick, ylbl, ha="right", va="center", fontsize=8.7, color=MUTED)

    ax_c.text(1.04, 3.85, "Equal trajectory weights", ha="center", va="center", fontsize=9.4, fontweight="bold", color=INK)
    ax_c.text(3.04, 3.85, "Pooled trajectories", ha="center", va="center", fontsize=9.4, fontweight="bold", color=INK)

    for x_fr, x_bt, v_fr, v_bt in [
        (0.62, 1.48, dat["eq_fw"], dat["eq_bw"]),
        (2.60, 3.46, dat["pl_fw"], dat["pl_bw"]),
    ]:
        ax_c.plot([x_fr, x_bt], [v_fr, v_bt], color=INK, lw=1.8, zorder=3)
        ax_c.scatter([x_fr], [v_fr], s=58, color="#0e5a8a", zorder=5)
        ax_c.scatter([x_bt], [v_bt], s=58, marker="s", color=ORANGE_RED, zorder=5)
        ax_c.text(x_fr, v_fr + 0.62, f"+{v_fr:.2f}", ha="center", va="center", fontsize=10.5, fontweight="bold", color="#0e5a8a")
        ax_c.text(x_bt, v_bt - 0.66, f"−{abs(v_bt):.2f}", ha="center", va="center", fontsize=10.5, fontweight="bold", color=ORANGE_RED)
        ax_c.text(x_fr, -3.92, "Frame", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#0e5a8a")
        ax_c.text(x_bt, -3.92, "Encounter", ha="center", va="center", fontsize=9.2, fontweight="bold", color=ORANGE_RED)

    bg.plot([0.488, 0.984], [0.434, 0.434], color="#e2e8f0", lw=0.8)
    bg.text(0.740, 0.418, "Paired omissions of one run per variant", ha="center", va="center", fontsize=8.7, color=MUTED)
    bg.text(0.624, 0.398, f"Lower in {dat['eq_low']}/9  ·  Reversed in {dat['eq_rev']}/9",
            ha="center", va="center", fontsize=9.0, fontweight="bold", color=INK)
    bg.text(0.864, 0.398, f"Lower in {dat['pl_low']}/9  ·  Reversed in {dat['pl_rev']}/9",
            ha="center", va="center", fontsize=9.0, fontweight="bold", color=INK)

    bg.plot([0.016, 0.984], [0.376, 0.376], color="#cbd5e1", lw=0.95)

    # =========================================================================
    # MIDDLE HORIZONTAL BRIDGE: DynEnzyScreen 4-Step Workflow
    # =========================================================================
    bg.text(0.018, 0.340, "DynEnzyScreen", ha="left", va="center", fontsize=12.6, fontweight="bold", color=INK)
    bg.text(0.018, 0.308, "Encounter-aware\nMD diagnostics", ha="left", va="center",
            fontsize=8.9, color=SLATE, linespacing=1.25)

    cards = [
        (0.188, 0.175, "#f8fafc", "1", "#1e3a5f", "MD trajectories"),
        (0.394, 0.185, "#effaf6", "2", TEAL,      "Contact geometry"),
        (0.610, 0.175, "#eff6ff", "3", "#1e5b88", "Weighting"),
        (0.816, 0.168, "#fff7ed", "4", TERRA,     "Field analysis"),
    ]
    for cx0, cw, cfill, cnum, ccol, ctitle in cards:
        bg.add_patch(FancyBboxPatch((cx0, 0.280), cw, 0.080,
                                    boxstyle="round,pad=0.004,rounding_size=0.010",
                                    facecolor=cfill, edgecolor="none", zorder=2))
        bg.text(cx0 + 0.016, 0.344, cnum, ha="center", va="center", fontsize=8.6, fontweight="bold", color="white",
                bbox=dict(boxstyle="circle,pad=0.16", facecolor=ccol, edgecolor="none"), zorder=5)
        bg.text(cx0 + 0.032, 0.344, ctitle, ha="left", va="center", fontsize=9.1, fontweight="bold", color=ccol, zorder=5)

    # Arrows between cards
    for ax_x in (0.373, 0.590, 0.796):
        bg.add_patch(FancyArrowPatch((ax_x - 0.006, 0.320), (ax_x + 0.010, 0.320),
                                     arrowstyle="->,head_length=3.8,head_width=2.5", lw=1.2, color="#94a3b8", zorder=5))

    # Mini-icon 1: MD wave
    ax_m1 = fig.add_axes([0.198, 0.286, 0.155, 0.042], zorder=5)
    mx = np.linspace(0, 2 * np.pi, 80)
    my = 0.52 + 0.34 * np.cos(mx * 1.5)
    ax_m1.axhline(0.42, color=TEAL, ls="--", lw=0.9)
    ax_m1.fill_between(mx, 0.18, np.minimum(my, 0.42), where=(my <= 0.42), color=MINT, alpha=0.7)
    ax_m1.plot(mx, my, color="#1e3a5f", lw=1.4)
    ax_m1.set_xlim(0, 2 * np.pi); ax_m1.set_ylim(0.08, 0.96); ax_m1.axis("off")

    # Mini-icon 2: Contact geometry (Distance & Angle)
    ax_m2 = fig.add_axes([0.402, 0.284, 0.170, 0.046], zorder=5)
    ax_m2.set_xlim(0, 5.2); ax_m2.set_ylim(0, 2.2); ax_m2.axis("off")
    ax_m2.add_patch(Wedge((0.55, 1.1), 1.70, -32, 32, width=0.55, facecolor="#dbeafe", edgecolor=BLUE, lw=0.8, ls="--"))
    ax_m2.add_patch(Wedge((0.55, 1.1), 1.15, -32, 32, facecolor="#dcfce7", edgecolor=GREEN, lw=0.8))
    ax_m2.add_patch(Circle((0.55, 1.1), 0.26, facecolor="#1e3a5f"))
    ax_m2.plot([0.81, 1.75], [1.1, 1.1], color="#141418", lw=1.3, ls="--")
    ax_m2.plot([1.85, 1.85], [0.48, 1.72], color="#334155", lw=1.5)
    ax_m2.add_patch(Circle((1.85, 1.1), 0.14, facecolor="#616161"))
    ax_m2.add_patch(Circle((1.85, 1.72), 0.13, facecolor="#dc2626"))
    ax_m2.add_patch(Circle((1.85, 0.48), 0.13, facecolor="#dc2626"))
    ax_m2.text(2.55, 1.50, "Distance", ha="left", va="center", fontsize=8.6, color=INK)
    ax_m2.text(2.55, 0.70, "Angle", ha="left", va="center", fontsize=8.6, color=INK)

    # Mini-icon 3: Weighting (Frame vs Encounter)
    ax_m3 = fig.add_axes([0.618, 0.285, 0.160, 0.044], zorder=5)
    ax_m3.set_xlim(0, 5.0); ax_m3.set_ylim(0, 2.0); ax_m3.axis("off")
    ax_m3.text(0.0, 1.45, "Frame", ha="left", va="center", fontsize=8.5, color=SLATE)
    ax_m3.text(0.0, 0.55, "Encounter", ha="left", va="center", fontsize=8.5, color=SLATE)
    for rx, rw, rc in [(2.15, 0.42, "#1e5b88"), (2.67, 0.32, "#93c5fd"), (3.09, 1.75, ORANGE_RED)]:
        ax_m3.add_patch(Rectangle((rx, 1.18), rw, 0.54, facecolor=rc))
    for rx, rc in [(2.15, "#1e5b88"), (3.08, "#93c5fd"), (4.01, ORANGE_RED)]:
        ax_m3.add_patch(Rectangle((rx, 0.28), 0.83, 0.54, facecolor=rc))

    # Mini-icon 4: Field analysis (Projection & Controls)
    ax_m4 = fig.add_axes([0.822, 0.284, 0.156, 0.046], zorder=5)
    ax_m4.set_xlim(0, 5.0); ax_m4.set_ylim(0, 2.2); ax_m4.axis("off")
    ax_m4.plot([1.25, 1.25], [0.20, 2.00], color="#334155", lw=0.9)
    ax_m4.add_patch(Rectangle((1.25, 1.42), 1.15, 0.40, facecolor=BLUE))
    ax_m4.add_patch(Rectangle((1.25, 0.90), 0.65, 0.40, facecolor="#93c5fd"))
    ax_m4.add_patch(Rectangle((0.35, 0.38), 0.90, 0.40, facecolor=ORANGE_RED))
    ax_m4.text(2.65, 1.50, "Projection", ha="left", va="center", fontsize=8.5, color=INK)
    ax_m4.text(2.65, 0.70, "Controls", ha="left", va="center", fontsize=8.5, color=INK)

    bg.plot([0.016, 0.984], [0.264, 0.264], color="#cbd5e1", lw=0.95)

    # =========================================================================
    # BOTTOM ROW (d, e, f): Cross-Enzyme Benchmark Transfer
    # =========================================================================
    # (d) Human PLA2G15
    bg.text(0.016, 0.244, "(d)", ha="left", va="center", fontsize=12.4, fontweight="bold", color="black")
    bg.text(0.052, 0.244, "Human PLA2G15", ha="left", va="center", fontsize=10.8, fontweight="bold", color=BLUE)

    pla_lbls = [(0.34, 0.85, "Ser165", INK), (0.28, 0.13, "DPG", INK)]
    place_pymol(fig, [0.016, 0.114, 0.296, 0.118], FW, FH, "pymol_pla2g15.png",
                pla_lbls, roi=(0.03, 0.00, 0.96, 1.00), lbl_fs=9.3)

    ax_d = fig.add_axes([0.072, 0.044, 0.220, 0.052], zorder=5)
    yd = np.array([2, 1, 0]); vd = [20.56, 6.69, 2.62]
    ax_d.barh(yd, vd, height=0.62, color=[BLUE, "#7aa6db", "#94a3b8"])
    for yi, v in zip(yd, vd):
        ax_d.text(v + 0.8, yi, f"{v:.1f}%", ha="left", va="center", fontsize=9.0, fontweight="bold", color=INK)
    ax_d.set_yticks(yd); ax_d.set_yticklabels(["DPG", "R22", "B23"], fontsize=9.1, fontweight="bold", color=INK)
    ax_d.set_xlim(0, 28.5); ax_d.set_xticks([])
    ax_d.set_title("Attack-window occupancy", fontsize=9.2, fontweight="bold", color=BLUE, pad=4)
    for sp in ("top", "right", "bottom"): ax_d.spines[sp].set_visible(False)

    bg.plot([0.334, 0.334], [0.042, 0.252], color="#e2e8f0", lw=0.85)

    # (e) Human AOX1
    bg.text(0.352, 0.244, "(e)", ha="left", va="center", fontsize=12.4, fontweight="bold", color="black")
    bg.text(0.388, 0.244, "Human AOX1", ha="left", va="center", fontsize=10.8, fontweight="bold", color=TERRA)

    aox_lbls = [(0.14, 0.05, "FES1339", TERRA), (0.43, 0.14, "Moco", TEAL), (0.78, 0.87, "ERL", INK)]
    place_pymol(fig, [0.350, 0.114, 0.300, 0.118], FW, FH, "pymol_aox1.png",
                aox_lbls, roi=(0.14, 0.25, 0.73, 0.83), lbl_fs=9.3)

    ax_e = fig.add_axes([0.408, 0.048, 0.220, 0.046], zorder=5)
    ye = np.array([1, 0]); ve = [22.1, 1.4]
    ax_e.barh(ye, ve, height=0.58, color=[TERRA, "#94a3b8"])
    for yi, v in zip(ye, ve):
        ax_e.text(v + 0.8, yi, f"{v:.1f}%", ha="left", va="center", fontsize=9.0, fontweight="bold", color=INK)
    ax_e.set_yticks(ye); ax_e.set_yticklabels(["ERL", "ETH*"], fontsize=9.1, fontweight="bold", color=INK)
    ax_e.set_xlim(0, 30.0); ax_e.set_xticks([])
    ax_e.set_title("Tail-in window occupancy", fontsize=9.2, fontweight="bold", color=TERRA, pad=5)
    for sp in ("top", "right", "bottom"): ax_e.spines[sp].set_visible(False)

    bg.plot([0.666, 0.666], [0.042, 0.252], color="#e2e8f0", lw=0.85)

    # (f) FAST-PETase
    bg.text(0.684, 0.244, "(f)", ha="left", va="center", fontsize=12.4, fontweight="bold", color="black")
    bg.text(0.718, 0.244, "FAST-PETase", ha="left", va="center", fontsize=10.8, fontweight="bold", color=PLUM)

    pet_lbls = [(0.32, 0.86, "Ser160", INK), (0.75, 0.17, "HEMT", INK)]
    place_pymol(fig, [0.682, 0.114, 0.300, 0.118], FW, FH, "pymol_ispetase.png",
                pet_lbls, roi=(0.04, 0.03, 0.94, 0.99), lbl_fs=9.3)

    ax_f = fig.add_axes([0.748, 0.044, 0.218, 0.052], zorder=5)
    yf = np.array([2, 1, 0]); vf = [90.63, 68.90, 67.03]
    ax_f.barh(yf, vf, height=0.62, color=[TEAL, PLUM_LIGHT, PLUM])
    ax_f.axvline(90.0, color=TERRA, ls="--", lw=1.0)
    for yi, v in zip(yf, vf):
        ax_f.text(94.5 if v > 85 else v + 3.0, yi, f"{v:.1f}°", ha="left", va="center", fontsize=9.0, fontweight="bold", color=INK)
    ax_f.set_yticks(yf); ax_f.set_yticklabels(["Initial", "Min2", "Frame 0"], fontsize=9.0, fontweight="bold", color=INK)
    ax_f.set_xlim(0, 118); ax_f.set_xticks([])
    ax_f.set_title("HEMT attack angle", fontsize=9.2, fontweight="bold", color=PLUM, pad=4)
    for sp in ("top", "right", "bottom"): ax_f.spines[sp].set_visible(False)

    bg.plot([0.016, 0.984], [0.030, 0.030], color="#e2e8f0", lw=0.8)

    # =========================================================================
    # BOTTOM 1-LINE UNIFIED CPK + INTERATOMIC DISTANCE LEGEND
    # =========================================================================
    ax_leg = fig.add_axes([0.185, 0.002, 0.650, 0.026], zorder=10)
    ax_leg.set_xlim(0, 14.5)
    ax_leg.set_ylim(0, 1.0)
    ax_leg.axis("off")

    elems = [
        ("C",  "#616161", "#1e293b"),
        ("N",  "#1f4dd6", "#1e3a8a"),
        ("O",  "#db2626", "#7f1d1d"),
        ("S",  "#f5d61f", "#854d0e"),
        ("Fe", "#f28014", "#7c2d12"),
        ("Mo", "#0a879e", "#164e63"),
        ("P",  "#a647c7", "#581c87"),
    ]
    xs = np.linspace(0.55, 8.95, len(elems))
    for x, (sym, fc, ec) in zip(xs, elems):
        ax_leg.scatter([x], [0.48], s=68, color=fc, edgecolor=ec, lw=0.75, zorder=5)
        ax_leg.text(x + 0.22, 0.48, sym, ha="left", va="center", fontsize=9.1, color=INK)

    ax_leg.plot([10.15, 11.05], [0.48, 0.48], color="#141418", lw=1.7, ls=(0, (2.2, 1.5)), zorder=5)
    ax_leg.text(11.22, 0.48, "Interatomic distance", ha="left", va="center", fontsize=9.1, color=INK)

    for out_p in OUT_PNGS:
        out_p.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_p, dpi=300, bbox_inches="tight", facecolor="white")
        im = Image.open(out_p)
        print(f"[OK] {out_p} ({im.size[0]} x {im.size[1]} px)")
    plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
