"""Rebuild ACS Figures 2 and 5 from local numerical arrays and archived receipts.

Run python scripts/rebuild_fig25.py from any working directory. The original
render used Matplotlib 3.9.3, Pillow 11.0.0, NumPy 2.0.2 and Arial. A fallback
font can alter label widths, but never the data or the axis limits.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
ANALYSIS = ROOT / "results" / "phase2_audits"
OUT_DIR = ROOT / "manuscript" / "figures" / "nature_edition"
FONTS = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]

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
    font = font_manager.FontProperties(family=FONTS).get_name()
    plt.rcParams.update({
        "mathtext.fontset": "custom",
        "mathtext.rm": font,
        "mathtext.it": font + ":italic",
        "mathtext.bf": font + ":bold",
        "axes.labelsize": 9.4,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
        "font.family": "sans-serif",
        "font.sans-serif": FONTS,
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


def dot(m="o",c=INK_SLATE):
    return Line2D([],[],marker=m,markersize=5.3,markeredgecolor=BLACK,markerfacecolor=c,markeredgewidth=.75,linestyle='none')

def patch(c):
    return Patch(facecolor=c,edgecolor=BLACK,linewidth=.6)

def key(fig,x,y,w,handles,labels,size=8.45):
    lg=fig.legend(handles,labels,loc='center left',ncol=len(handles),frameon=False,
        borderpad=0,borderaxespad=0,handlelength=1.22,handletextpad=.42,columnspacing=1,
        mode="expand",bbox_to_anchor=(x,y,w,0),bbox_transform=fig.transFigure,fontsize=size)
    return lg

def panel(fig,l,t,x,y,offset=.073):
    fig.text(x-offset,y,l,fontsize=12.7,weight='bold',ha='left',va='center')
    fig.text(x,y,t,fontsize=10.3,weight='bold',ha='left',va='center')

def _save(fig, n):
    """Render at 600 dpi, then supersample down to the submission size."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for legend in fig.legends:
        bb = legend.get_window_extent(renderer)
        if any(a.bbox.overlaps(bb) for a in fig.axes):
            raise ValueError(f"Figure {n} legend overlaps its axes")
        entries = sorted((i.get_window_extent(renderer) for i in legend.get_texts()),
                         key=lambda rect: rect.x0)
        if any(r.x0 < l.x1 for l,r in zip(entries, entries[1:])):
            raise ValueError(f"Figure {n} legend labels overlap")
    target = OUT_DIR / f"fig{n}_nature.png"
    with io.BytesIO() as stream:
        fig.savefig(stream, format="png", dpi=600, facecolor="white")
        stream.seek(0)
        with Image.open(stream) as image:
            final = image.convert("RGB").resize((image.width//2, image.height//2),
                                                Image.Resampling.LANCZOS)
            final.save(target, dpi=(300, 300))
    plt.close(fig)
    print(f"Rebuilt {target.name} ({final.width} x {final.height}, 300 dpi)")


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


def make_fig2(npz_gb, aud_v23: dict, outer_rows: list[dict]) -> None:
    apply_academic_rc()
    fig=plt.figure(figsize=(9.20,8.02),dpi=150,facecolor="white")
    left, right = .093, .596
    width, width_r = .378, .383
    panel(fig,"a","Outer-shell pass rate",left,.968)
    panel(fig,"d","Cumulative occupancy",right,.968)
    panel(fig,"b","Side-on angular deviation",left,.645)
    panel(fig,"e","Hit-distance distribution",right,.645)
    panel(fig,"c","Outer-shell hit share",left,.319)
    panel(fig,"f","Shell-stratified electric field",right,.319)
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
    ax_a = fig.add_axes([left,.724,width,.172])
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
        ax_a.scatter(iv + offs * 1.9 + .057, obs_r, s=26, color=col, edgecolor=BLACK, lw=0.60, zorder=5,
                     label="Observed MD" if iv == 1 else None)
        ax_a.scatter(iv + offs * 1.9 - .057, ste_r, s=25, marker="^", facecolors="white", edgecolors=BLACK, lw=0.85, zorder=4,
                     label="Steric null (2.4 Å)" if iv == 1 else None)
        ax_a.text(iv, max(max(obs_r), pool_p) + 3.8, f"{pool_p:.1f}%",
                  ha="center", va="bottom", fontsize=8.65, color=BLACK)

    ax_a.set_xticks(xg); ax_a.set_xticklabels(xtick_a, fontsize=8.55)
    ax_a.set_xlim(-.45,3.45);ax_a.set_ylim(0, 78); ax_a.set_ylabel("Pass rate (%)")
    key(fig,left,.925,width,[dot(),dot("^","white"),Line2D([],[],color=MID_GRAY,lw=1,ls="--")],
        ["MD runs","Steric null (2.4 Å)","Free rotation (47.6%)"])

    # --- b: Side-on angular deviation ---
    ax_b = fig.add_axes([left,.418,width,.191])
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
    for val, yv, (dx, dy, va_m) in zip(dm_runs, dm_ys, [(-8, 7, "bottom"), (14, -8, "top"), (12, 6, "bottom")]):
        ax_b.annotate(f"{val:.1f}°", (val, yv), xytext=(dx, dy), textcoords="offset points",
                      ha="center", va=va_m, fontsize=8.6, color=BLACK)
    for val, yv, (dx, dy, va_m) in zip(wt_runs, wt_ys, [(-4, 7, "bottom"), (2, -10, "top"), (0, 7, "bottom")]):
        ax_b.annotate(f"{val:.1f}°", (val, yv), xytext=(dx, dy), textcoords="offset points",
                      ha="center", va=va_m, fontsize=8.6, color=BLACK)
    ax_b.text(14.5, -0.54, "≤30° window", ha="center", va="bottom", fontsize=8.45, color=DARK_GRAY)
    ax_b.set_xlim(-2.0, 90.0); ax_b.set_xticks([0, 15, 30, 45, 60, 75, 90])
    ax_b.set_ylim(-0.64, 1.64); ax_b.set_yticks([0.0, 1.0])
    ax_b.set_yticklabels([f"WT\n({wt_pool_row['hits']}/{wt_pool_row['frames']})",
                          f"V70A/H195Q\n({dm_pool_row['hits']}/{dm_pool_row['frames']})"], fontsize=8.55)
    ax_b.set_xlabel("Outer-shell median $\\Delta\\theta_{\\mathrm{side}}$ (°)")


    # --- c: Outer-shell hit share ---
    ax_c = fig.add_axes([left,.066,width,.181])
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
        ax_c.scatter(iv + np.array([-.154, -.020, .114]), run_sh, s=31, color=col, edgecolor=BLACK, lw=0.60, zorder=5)
        ax_c.scatter([iv+.313], [bout_mean], s=35, marker="s", facecolors="white", edgecolors=BLACK, lw=1.05, zorder=6,
                     label="Encounter-weighted" if iv == 0 else None)
        ax_c.text(iv, 12.5, f"{pool_sh:.1f}%",ha="center", va="center", fontsize=8.4, fontweight="bold",color=BLACK)

    ax_c.set_xticks(xg); ax_c.set_xticklabels(xtick_c, fontsize=8.55)
    ax_c.set_xlim(-.43,3.43); ax_c.set_ylim(0, 117); ax_c.set_yticks([0,20,40,60,80,100]); ax_c.set_ylabel("Outer-shell fraction (%)")
    # The legend has its own row in figure coordinates, clear of all data marks.
    key(fig,left,.276,width,[patch(PALE_GRAY),dot(),dot("s","white")],
        ["Pooled frames","Individual runs","Equal encounters"])

    # --- d: Cumulative occupancy J(R) ---
    ax_d = fig.add_axes([right,.724,width_r,.172])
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
                  color=col, lw=1.60, label=disp_n, zorder=5)

    ax_d.annotate(f"4.50 Å   {jr_at_4p50['V70A']:.2f}% vs {jr_at_4p50['DM']:.2f}%",
                  xy=(4.50, 0.5*(jr_at_4p50["V70A"]+jr_at_4p50["DM"])), xytext=(4.16,8.4),
                  fontsize=8.5, color=BLACK,arrowprops=dict(arrowstyle="-",color=BLACK,lw=.6))
    ax_d.set_xlim(4.14, 4.66); ax_d.set_ylim(0, 12.6)
    ax_d.set_xlabel("Distance cutoff $R$ (Å)"); ax_d.set_ylabel("Joint occupancy $J(R)$ (%)")
    hs,ls=ax_d.get_legend_handles_labels()
    key(fig,right,.925,width_r,hs[1:]+[patch("#f5f6f7")],ls[1:]+["Post hoc"],size=8.3)

    # --- e: Hit-distance ECDF ---
    ax_e = fig.add_axes([right,.418,width_r,.191])
    ax_e.axvline(4.15, color=BLACK, ls="--", lw=0.85, zorder=2)
    ax_e.text(4.135, 0.90, "4.15 Å", ha="right", va="center", fontsize=8.6, color=BLACK)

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

    ax_e.legend(frameon=False, fontsize=8.3, loc="upper left", labelspacing=0.22)

    # --- f: Shell-stratified electric field ---
    ax_f = fig.add_axes([right,.066,width_r,.181])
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
    ax_f.set_xticklabels([f"{subsets[i][0]}\n({sub_counts[i][0]} vs {sub_counts[i][1]})" for i in range(len(subsets))], fontsize=8.55)
    ax_f.set_ylim(-7.65, 6.1)
    ax_f.set_yticks([-7.5, -5.0, -2.5, 0.0, 2.5, 5.0])
    ax_f.set_yticklabels(["\u22127.5", "\u22125.0", "\u22122.5", "0.0", "2.5", "5.0"])
    ax_f.set_ylabel("Protein $E_\\parallel$ (MV/cm)")
    key(fig,right,.276,width_r,
        [patch(INK_PALE_SAGE),patch(INK_PALE_BLUE),dot("D","white"),dot("s",INK_VERMILION)],
        ["V70A","V70A/H195Q","Equal runs","Encounters"],size=8.35)
    _save(fig,2)


def make_fig5(d):
    apply_academic_rc()
    fig=plt.figure(figsize=(9.20,7.40),dpi=150,facecolor="white")
    runs=d['trajectories']
    assert len(runs)==17 and sum(r['frames'] for r in runs)==32119
    families=['PLA2G15','AOX1','3U7Q_Nitrogenase']
    palette=dict(zip(families,[INK_NAVY,INK_VERMILION,INK_SAGE]))
    names=['DPG','R22','B23 1','B23 2','ERL head','E2M head','ETH* head','ERL tail','E2M tail','ETH* tail','WT 1','WT 2','WT 3','V70A','H195Q','DM 1','DM 2']
    assert [r["id"].split("_")[-2] for r in runs]==['DPG','R22','B23','B23','ERL','E2M','ETH','tail','tail','tail','WT','WT','WT','A67','Q192','DM','DM']
    panel(fig,'a','Aligned frames by trajectory',.102,.964,.082)
    panel(fig,'b','Occupancy and projected field',.527,.964,.060)
    assert [sum(r['family']==fam for r in runs) for fam in families]==[4,6,7]
    fig.text(.2395,.934,'17 runs    4 PLA2G15, 6 AOX1, 7 nitrogenase',
             ha='center',va='center',fontsize=8.75)
    key(fig,.054,.902,.371,[dot(),dot('D'),Line2D([],[],lw=1.0,color=BLACK,marker='|',markersize=5,markevery=None)],
        ["Frame 0 unaligned","Frame 0 aligned","Quarter range"],8.5)
    key(fig,.521,.913,.444,[dot('o',CHARCOAL),dot('o','white'),dot('s','white')],
        ["Aligned frames","No aligned frames","AOX1 head-in"],8.5)
    # Panel a. Each point is the unrounded within-run fraction; the line spans four quarters.
    ax=fig.add_axes([.110,.421,.259,.438])
    ys=np.arange(17,dtype=float)
    ys[4:]+=.60;ys[10:]+=.60
    for i,(r,y) in enumerate(zip(runs,ys)):
        c=palette[r['family']]
        f=100*r['hits']/r['frames']
        lo,hi=min(r['quarters_pct']),max(r['quarters_pct'])
        if hi>lo:
            ax.plot([lo,hi],[y,y],c=CHARCOAL,lw=1.0,marker="|",ms=5.15,mew=.86,zorder=2)
        m='D' if r['frame0_hit'] else 'o'
        ax.scatter(f,y,s=32,marker=m,facecolor=c,edgecolor=BLACK,lw=.59,zorder=4,clip_on=False)
        ax.text(1.205,y,f'{f:.1f}%',transform=ax.get_yaxis_transform(),va='center',ha='right',fontsize=9.2)
    for a in [3,9]:
        ax.axhline((ys[a]+ys[a+1])/2, xmin=-.33,xmax=1.205,color=LIGHT_GRAY,lw=.6,clip_on=False)
    ax.set_yticks(ys,labels=names,fontsize=9.2)
    ax.set_ylim(ys[-1]+.65,-.6);ax.set_xlim(-1.7,51.7)
    ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0,pad=5)
    ax.set_xticks([0,10,20,30,40,50]);ax.set_xlabel('Aligned frames (%)',labelpad=4)
    for t,r in zip(ax.get_yticklabels(),runs):
        t.set_color(CHARCOAL)
    # Only the placement of the labels, never the data coordinates, is offset.
    short=['DPG','R22','B23 1','B23 2','ERL','E2M','ETH*','ERL','E2M','ETH*','WT 1','WT 2','WT 3','V70A','H195Q','DM 1','DM 2']
    offsets=[(5,-4,'left'),(6,3,'left'),(0,10,'center'),(0,-10,'center'),
             (0,-10,'center'),(0,-10,'center'),(0,-10,'center'),(6,0,'left'),(6,0,'left'),(6,0,'left'),
             (7,2,'left'),(6,0,'left'),(3,10,'left'),(-5,-9,'right'),(0,-11,'center'),(6,0,'left'),(-4,-10,'center')]
    for k,(fam,title,xlim,xt) in enumerate(zip(families,['PLA2G15 (O$\\gamma$→C)','AOX1','Nitrogenase'],
          [(-12.7,-4.5),(-12.6,15.7),(-9.6,8.5)],[[-12,-9,-6],[-10,0,10],[-5,0,5]])):
        x0=.523+k*.1598
        a=fig.add_axes([x0,.421,.136,.416])
        col=palette[fam]
        a.set_title(title,pad=5,fontsize=9.4,fontweight='bold',color=BLACK)
        a.axhline(5.2,color=MID_GRAY,ls=(0,(2,2)),lw=.75)
        if xlim[0]<0<xlim[1]:a.axvline(0,color=LIGHT_GRAY,lw=.8,ls=(0,(2,2)))
        for i,r in enumerate(runs):
            if r['family']!=fam:continue
            hits=bool(r['hits']);m='s' if fam=='AOX1' and '_tail_' not in r['id'] else 'o'
            x=r['median_MV_cm'];y=r['transform_kcal_mol'] if hits else 5.2
            a.scatter(x,y,s=27,marker=m,facecolor=col if hits else 'white',
                      edgecolor=BLACK if hits else col,lw=.58 if hits else 1.12,zorder=4)
            dx,dy,ha=offsets[i]
            a.annotate(short[i],(x,y),xytext=(dx,dy),textcoords='offset points',va='center',
                       ha=ha,fontsize=9.1,zorder=6)
        a.set_xlim(*xlim);a.set_ylim(0,5.57);a.set_xticks(xt);a.set_yticks([0,1,2,3,4,5])
        if k==0:a.set_ylabel(r'$-RT\,\ln\,f$ (kcal/mol)',labelpad=4)
        else:a.tick_params(labelleft=False)
    fig.text(.751,.370,r'Median $E_{\parallel}$ (MV/cm)',ha='center',va='center',fontsize=9.4)
    # Panel c. Both signs use the same scale across all four examples.
    panel(fig,'c','Largest residue contributions',.102,.309,.082)
    for k,(group,title) in enumerate(zip(d['contributions_MV_cm'],['PLA2G15 · DPG (O$\\gamma$→C)','AOX1 · ERL tail','Nitrogenase · WT 1','Nitrogenase · V70A'])):
        a=fig.add_axes([.0915+k*.246,.084,.147,.153])
        top=group['pos'][:3]+group['neg'][:3][::-1]
        names,vals=zip(*top)
        a.barh(np.arange(6),vals,height=.76,color=[INK_NAVY if x>=0 else INK_VERMILION for x in vals],edgecolor=BLACK,lw=.48,zorder=3)
        a.axvline(0,color=BLACK,lw=.74)
        a.set_yticks(np.arange(6),labels=names,fontsize=9.0);a.tick_params(axis='y',length=0,pad=4)
        a.set_ylim(5.58,-.58)
        a.set_xlim(-8.55,6.55);a.set_xticks([-8,-4,0,4])
        a.set_title(title,fontsize=8.9,fontweight='bold',pad=5)
    fig.text(.533,.024,r'Mean residue contribution to $E_{\parallel}$ (MV/cm)',ha='center',va='center',fontsize=9.4)
    _save(fig,5)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def figure5_data(audit):
    """Use the 17-run legacy benchmark, with symmetric two-oxygen nitrogenase hits."""
    bench = read_json(ROOT / "results" / "benchmark_v1_1" / "benchmark_details.json")["systems"]
    nitro = read_json(ANALYSIS / "audit_3u7q_sensitivity.json")
    pla = read_json(ANALYSIS / "audit_pla2g15_2d.json")
    channels = {
        "PLA2G15_DPG_md1": ("ser165_ester_attack", "attack_OG_to_C"),
        "PLA2G15_R22_md1": ("ser165_ester_attack", "attack_OG_to_C"),
        "PLA2G15_B23_md1": ("ser165_ester_attack", "attack_OG_to_C"),
        "PLA2G15_B23_md2": ("ser165_ester_attack", "attack_OG_to_C"),
        "AOX1_ERL_md1": ("c2_oxidation", "hydride_H2_to_SO"),
        "AOX1_E2M_md1": ("c2_approach", "c2_OR_to_C2"),
        "AOX1_ETH_md1": ("c2_oxidation", "hydride_H2_to_SO"),
        "AOX1_ERL_tail_md1": ("alkyne_inactivation", "alkyne_SO_to_CET"),
        "AOX1_E2M_tail_md1": ("alkyne_inactivation", "alkyne_SO_to_CET"),
        "AOX1_ETH_tail_md1": ("alkyne_inactivation", "alkyne_SO_to_CET"),
    }
    nitrogenase = ["3U7Q_E2_" + label for label in (
        "WT_md1", "WT_md2", "WT_md3", "A67_md1", "Q192_md1", "DM_md1", "DM_md2"
    )]
    data = []
    for sid in [*channels, *nitrogenase]:
        rec = bench[sid]
        if rec["status"] != "ok":
            raise ValueError(f"Missing evaluation for {sid}")
        fam = rec["family"]
        ev = rec["evaluation"]
        n = ev["n_frames"]
        if sid in nitrogenase:
            ad = nitro[sid]
            sd = ad["symmetry_definitions"]["dual_sym_60_120"]
            if n != ad["n_frames"]:
                raise ValueError(f"Frame count mismatch for {sid}")
            num = sd["nac_count"]
            x = sd["E_prot_only_eps4_nac_median"]
            qs = [q["dual60_120_nac_pct"] for q in ad["quarters_convergence"]]
            key = sid.removeprefix("3U7Q_E2_") if "WT_" in sid else sid
            f0 = bool(audit["unified_3u7q_runs"][key]["frame0_is_dual60"])
        else:
            channel, probe = channels[sid]
            ch = ev["nac_channels"][channel]
            axis = ev["lef_axes"][probe]
            num = ch["nac_count"]
            qs = (pla[sid]["quarters_nac_pct"] if fam == "PLA2G15"
                  else audit["aox1_quarters"][sid])
            f0 = bool(ch["static_frame0_is_nac"])
            if num:
                field = axis["nac_frames_E_parallel_MV_cm"]
            else:
                field = (axis.get("clean_frames_E_parallel_MV_cm") or
                         axis["all_frames_E_parallel_MV_cm"])
            x = field["median"] / 4.0
        y = -0.0019872041 * 310.15 * math.log(num/n) if num else None
        if sid not in nitrogenase and num:
            stored = ch["dG_conf_kcal"]
            if abs(y - stored) >= 0.0001:
                raise ValueError(f"Occupancy transform mismatch for {sid}")
            y = stored
        data.append(dict(id=sid, family=fam, frames=n, hits=num, quarters_pct=qs,
                         frame0_hit=f0, median_MV_cm=x, transform_kcal_mol=y))

    contributions = []
    for sid in ["PLA2G15_DPG_md1", "AOX1_ERL_tail_md1", "3U7Q_E2_WT_md1", "3U7Q_E2_A67_md1"]:
        row = {"id": sid}
        for short, long in [("pos","positive"), ("neg","negative")]:
            if sid in nitrogenase:
                items = audit["u7q_dual60_top_residues"][sid]["top_" + short]
                values = [(i["residue"], i["mean_eps4"]) for i in items]
            else:
                axis = bench[sid]["evaluation"]["lef_axes"][channels[sid][1]]
                items = (axis.get("nac_top_" + long + "_residues") or
                         axis["top_" + long + "_residues"])
                values = [(i["residue"], i["mean_E_parallel_MV_cm"] / 4.0) for i in items]
            row[short] = values[:4]
        contributions.append(row)
    if sum(bool(r["hits"]) for r in data) != 13 or sum(r["frame0_hit"] for r in data) != 3:
        raise ValueError("Unexpected number of qualifying trajectories in Figure 5")
    return dict(trajectories=data, contributions_MV_cm=contributions)


def main():
    global OUT_DIR
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUT_DIR)
    OUT_DIR = parser.parse_args().output_dir
    OUT_DIR.mkdir(exist_ok=True, parents=True)
    audit = read_json(ANALYSIS / "audit_v23_blind_review.json")
    with (ANALYSIS / "outer_shell.csv").open(encoding="utf-8-sig", newline="") as f:
        outer = list(csv.DictReader(f))
    with np.load(ANALYSIS / "3u7q_group_b_per_frame.npz", allow_pickle=False) as raw:
        make_fig2({key:raw[key] for key in raw.files}, audit, outer)
    make_fig5(figure5_data(audit))


if __name__ == "__main__":
    main()
