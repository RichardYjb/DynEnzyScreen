#!/usr/bin/env python3
"""Generate quantitative SI tables from the archived arrays and audit records.

The historical S6 files remain unchanged, including the early classification
output. Tables S2A and S2B instead separate simulated geometry from assay
context. A threshold here describes a trajectory, never a catalytic phenotype.
"""
from __future__ import annotations

import hashlib
import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent
V11_DIR = ROOT / "results" / "benchmark_v1_1"
PET_DIR = ROOT / "results" / "external_petase_v1"
P2_DIR = ROOT / "results" / "phase2_audits"
OUT_MD = ROOT / "manuscript" / "SI_Tables_and_Provenance.md"

NOMINAL_NS = {
    "PLA2G15_DPG_md1": "~196.5 ns",
    "PLA2G15_R22_md1": "~195.9 ns",
    "PLA2G15_B23_md1": "~196.5 ns",
    "PLA2G15_B23_md2": "200.0 ns",
    "AOX1_ERL_md1": "200.0 ns",
    "AOX1_E2M_md1": "200.0 ns",
    "AOX1_ETH_md1": "200.0 ns",
    "AOX1_ERL_tail_md1": "200.0 ns",
    "AOX1_E2M_tail_md1": "190.0 ns",
    "AOX1_ETH_tail_md1": "180.0 ns",
    "3U7Q_E2_WT_md1": "200.0 ns",
    "3U7Q_E2_WT_md2": "200.0 ns",
    "3U7Q_E2_WT_md3": "200.0 ns",
    "3U7Q_E2_A67_md1": "180.6 ns",
    "3U7Q_E2_Q192_md1": "72.4 ns",
    "3U7Q_E2_DM_md1": "200.0 ns",
    "3U7Q_E2_DM_md2": "200.0 ns",
}

FAMILY_TEMP_ENV = {
    "PLA2G15": ("310.0 K", "Protein-only"),
    "AOX1": ("300.0 K", "Solute (+FES/FAD)"),
    "3U7Q_Nitrogenase": ("300.0 K", "Solute (excl. FeMo-co)"),
}

# Context from the cited studies is indexed by substrate or variant.
# A simulated orientation or run does not constitute a separate assay.
ASSAY_CONTEXT = [
    ("PLA2G15", "DPG", "Primary sn-1 ester, one run", "DOPG substrate [15,16]"),
    ("PLA2G15", "R22", "Secondary sn-2 ester, one run", "R,R-2,2'-BMP differs from B23 in stereochemistry and acyl position [16]"),
    ("PLA2G15", "B23", "Primary sn-3' ester, two runs", "S,S-2,3'-BMP is hydrolyzed by PLA2G15 [16]"),
    ("AOX1", "ERL", "Head-in and tail-in, one run each", "Erlotinib inactivation efficiency 0.43 min⁻¹ μM⁻¹ [18]"),
    ("AOX1", "E2M", "Head-in and tail-in, one run each", "2-Methylerlotinib inactivation efficiency 0.21 min⁻¹ μM⁻¹ [18]"),
    ("AOX1", "ETH", "Head-in and tail-in, one run each", "No detectable inactivation by 4H-erlotinib under the assay conditions [18]"),
    ("Nitrogenase", "WT", "Three Group A runs shared with Group B", "About 10% of electron flux to formate [19]"),
    ("Nitrogenase", "V70A", "One archived and two additional unmonitored Group A runs", "About 30% of electron flux to formate [19]"),
    ("Nitrogenase", "H195Q", "One archived and two additional unmonitored Group A runs", "Little to no electron flux to formate [19]"),
    ("Nitrogenase", "V70A/H195Q", "Two Group A runs shared with Group B", "About 20% of electron flux to formate [19]"),
]


def occupancy_rows(v11, nitrogenase, supplementary):
    """Return the 17 runs in Fig. 5 followed by four unmonitored Group A runs."""
    rows = []
    for sid in list(v11["systems"]) + list(supplementary):
        if sid in nitrogenase or sid in supplementary:
            record = nitrogenase.get(sid) or supplementary[sid]
            total = record["n_frames"]
            count = record["symmetry_definitions"]["dual_sym_60_120"]["nac_count"]
            run = (sid.removeprefix("3U7Q_E2_").replace("A67", "V70A")
                   .replace("Q192", "H195Q").replace("_unfilt", " unmon.").replace("_md", " run "))
        else:
            record = v11["systems"][sid]["evaluation"]
            total = record["n_frames"]
            count = next(iter(record["nac_channels"].values()))["nac_count"]
            if sid.startswith("AOX1"):
                run = sid.split("_")[1] + (" tail-in" if "_tail_" in sid else " head-in")
            else:
                run = sid.removeprefix("PLA2G15_").replace("_md", " run ")
        # Apply the cutoff to the exact count rather than to a rounded percent.
        passed = ["Yes" if 100 * count >= threshold * total else "No"
                  for threshold in (5, 10, 15, 20, 21)]
        rows.append([run, f"{count:,}/{total:,}", f"{100*count/total:.2f}%", *passed])
    if len(rows) != 21 or len({r[0] for r in rows}) != 21:
        raise ValueError("Expected 21 distinct trajectory identifiers in S2A")
    return rows


def historical_cohort(inventory, extra):
    """Keep unmonitored runs out of historical totals. Include them only in a named sensitivity check."""
    result = []
    for variant, key, prefix in [("V70A", "mutate_Ala", "3U7Q_E2_A67_"),
                                 ("DM", "double_mutate", "3U7Q_E2_DM_"),
                                 ("H195Q", "mutate_Gln", "3U7Q_E2_Q192_")]:
        rows = inventory[key]["all_ge_2000_trajs"]
        extra_runs = [r for name, r in extra.items() if name.startswith(prefix)]
        historical_n = sum(r["frames"] for r in rows)
        historical_hits = sum(r["n_dual60"] for r in rows)
        historical_outer = sum(r["n_outer_4p15_4p50"] for r in rows)
        extra_n = sum(r["n_frames"] for r in extra_runs)
        extra_hits = sum(r["symmetry_definitions"]["dual_sym_60_120"]["nac_count"]
                         for r in extra_runs)
        def ratio(hits, n):
            if not n:
                return "—"
            percent = (20000*hits + n) // (2*n)
            return f"{hits:,}/{n:,} ({percent//100}.{percent%100:02d}%)"
        result.append([variant, ratio(historical_hits, historical_n),
                       ratio(historical_outer, historical_hits), ratio(extra_hits, extra_n),
                       ratio(historical_hits + extra_hits, historical_n + extra_n)])
    return result


def episode_influence(bundle):
    """Return the final V70A contact's weights and leave-contact-out field contrasts."""
    import numpy as np
    variants = {}
    for variant in ("V70A", "DM"):
        runs = []
        for run in (1, 2, 3):
            key = f"{variant}_data_md{run}_"
            near = np.flatnonzero(bundle[key + "dist_A"] <= 4.50)
            a, b = (bundle[key + "theta_" + atom + "_deg"] for atom in ("O", "O1"))
            hits = (a >= 60) & (a <= 120) & (b >= 60) & (b <= 120)
            fields = bundle[key + "E_prot_eps4"]
            groups = np.split(near, np.flatnonzero(np.diff(near) > 5) + 1)
            runs.append([fields[g[hits[g]]] for g in groups if hits[g].any()])
        variants[variant] = runs

    v, d = variants["V70A"], variants["DM"]
    def sizes(group):
        return [a.size for r in group for a in r]
    def equal_runs(group, equal_bouts):
        return np.mean([np.mean([a.mean() for a in run]) if equal_bouts else
                        np.concatenate(run).mean() for run in group])
    def contrasts(v_group, d_group):
        def means(group):
            return np.asarray([equal_runs(group, False), equal_runs(group, True),
                               np.concatenate([e for r in group for e in r]).mean(),
                               np.mean([e.mean() for r in group for e in r])])
        return means(v_group) - means(d_group)

    post = v[:-1] + [v[-1][:-1]]
    removed = contrasts(post, d)
    nonsingle = [[[e for e in r if e.size > 1] for r in group] for group in (v, d)]
    no_single = contrasts(*nonsingle)
    last = v[-1][-1].size
    fed = [100*last/sum(sizes(v)), 100/len(sizes(v)),
           100*last/(len(v)*sum(sizes([v[-1]]))), 100/(len(v)*len(v[-1]))]
    surviving = [len(sizes(group)) for group in nonsingle]
    def change(values, start):
        left, right = values[start:start+2]
        return f"{left:+.3f} to {right:+.3f} MV/cm".replace("-", "−")

    return [
        f"At a gap of 0.5 ns, the final encounter in V70A run 3 contributed {last} aligned frames. "
        f"Pooling runs gives this encounter {fed[0]:.1f}% of the frame weight and {fed[1]:.1f}% of the encounter weight. "
        f"With equal run weights, the corresponding fractions are {fed[2]:.1f}% and {fed[3]:.1f}%.",
        "",
        "After omitting this encounter, switching from frame to encounter weighting changes the V70A minus DM field contrast "
        f"from {change(removed, 0)} with equal run weights and from {change(removed, 2)} with pooling. "
        f"In a separate check, removing all single-hit encounters leaves {surviving[0]} V70A and {surviving[1]} DM encounters. "
        f"The contrasts then change from {change(no_single, 0)} with equal run weights and from {change(no_single, 2)} with pooling."
    ]

def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    v11 = json.loads((V11_DIR / "benchmark_details.json").read_text(encoding="utf-8"))

    wat = json.loads((V11_DIR / "water_ablation_summary.json").read_text(encoding="utf-8"))
    rec_v11 = json.loads((V11_DIR / "evaluation_receipt.json").read_text(encoding="utf-8"))
    pet = json.loads((PET_DIR / "external_petase_mechanistic_summary.json").read_text(encoding="utf-8"))
    pet_aud = json.loads((P2_DIR / "audit_petase_details.json").read_text(encoding="utf-8"))
    rec_pet = json.loads((PET_DIR / "evaluation_receipt.json").read_text(encoding="utf-8"))
    pet_top = json.loads((ROOT / "external_petase" / "petase_top_crd_audit.json").read_text(encoding="utf-8"))
    aud_3u7q = json.loads((P2_DIR / "audit_3u7q_sensitivity.json").read_text(encoding="utf-8"))
    aud_3u7q_u = json.loads((P2_DIR / "audit_3u7q_unfilt_7853.json").read_text(encoding="utf-8"))
    aud_3u7q_r = json.loads((P2_DIR / "audit_3u7q_retained_s1.json").read_text(encoding="utf-8"))
    neff_v2 = json.loads((P2_DIR / "audit_3u7q_neff_v2.json").read_text(encoding="utf-8"))
    aud_aox = json.loads((P2_DIR / "audit_aox1_cofactors.json").read_text(encoding="utf-8"))
    aud_pla = json.loads((P2_DIR / "audit_pla2g15_2d.json").read_text(encoding="utf-8"))
    aud_r3 = json.loads((P2_DIR / "audit_round3_mechanistic.json").read_text(encoding="utf-8"))
    aud_v23 = json.loads((P2_DIR / "audit_v23_blind_review.json").read_text(encoding="utf-8"))

    lines = [
        "# DynEnzyScreen supporting data and provenance",
        "",
        "> The primary dataset comprises 58,119 frames from 32 unique trajectories across four enzyme systems. "
        "Seven additional 200 ns trajectories from the historical nitrogenase campaign enter sensitivity analyses only (Table S4C, Part 9). "
        "Fields are reported in MV/cm at ε_eff = 4. The IsPETase build logs specify `leaprc.protein.ff14SB`. "
        "The archived protein topologies have `CMAP_COUNT = 0`, which does not uniquely identify the force field.",
        "",
        "## Note S1. Software Implementation, Trajectory Discovery Rules, Dielectric Storage Conventions & Offline Rebuild Scope",
        "",
        "- **Read-only trajectory discovery, residue-identity guards & upstream NPZ/water-shell exports (`dynenzy_amber.py`, `scripts/export_group_b_per_frame_npz.py`, `water_shell_lef_ablation.py`)**: Source AMBER trajectories are discovered according to TOML manifest rules (`completed_segments_strict` enforcing per-segment `complete.json` boundaries for AOX1 at `stride = 1`; `completed_segments` at `stride = 10` for PLA2G15; `explicit_files` at `stride = 1` for 3U7Q and IsPETase). After `cpptraj autoimage` and Cα alignment, solute exports (`stripped.prmtop`, Frame-0 `init.inpcrd`, `stripped_aligned.nc`) pass automated atom-count, residue-order, `%FLAG CHARGE` (`18.2223` scaling), and finite-coordinate checks. Because `cpptraj closest` reorders unbonded cofactors during explicit-water extraction (e.g., shifting nitrogenase `FE2` from residue 1027 to 1020), `water_shell_lef_ablation.py` (`python3 water_shell_lef_ablation.py --work-dir <work-dir> --check-full-water`) automatically builds `solute_wat40.prmtop`/`solute_wat40.nc` via `cpptraj closest 40 <center> noimage oxygen`, resolves `FE2` and `CO2` by unique residue name, and evaluates the `:WAT,HOH`-excluded dry environment (`E_env_only` in `Table S3`) alongside `+5 Å` and `+8 Å` water shells. Running `python scripts/export_group_b_per_frame_npz.py` (with no arguments or `--verify-local`; imports `SciPy` `scipy.io.netcdf_file`) verifies the exact SHA-256 digests and checksums of both archived bundles (`3u7q_group_b_per_frame.npz` [60 arrays; `V70A_data_md1`: 72 proximal, 12 hits, hit mean `+2.365907`, all-frame mean `−3.189241 MV/cm`] and `3u7q_extra_noexit_per_frame.npz` [15 arrays across `mutate_Ala/md4/attempt_011/md1.nc`, `double_mutate/md4/attempt_035/md1.nc`, and `double_mutate/md6/attempt_024/md1.nc`]), whereas `--build-solute-exports --export-npz` and `--build-extra-solute-exports --export-extra-npz` re-extract them from raw AMBER `.prmtop`/`.nc` coordinates (agreeing within floating-point `float32` NetCDF trajectory tolerance `max|ΔE| ≤ 2 × 10⁻⁴ MV/cm`, distinct from exact SHA-256 file-digest verification of the archived `.npz` files).",
        "- **JSON dielectric conventions & autocorrelation estimator (`dynenzy_core.py`, `run_phase2_audits.py`)**: The two `benchmark_details.json` receipts store raw projected fields at `ε_eff = 1`, whereas fields suffixed `eps4` in family-specific and water-shell audit JSONs are already scaled to `ε_eff = 4` (used strictly for uniform display, including explicit-water shells). For an `N`-frame distance or field series, normalized FFT autocorrelation pairs `(1, 2)` through `(2M − 1, 2M)` with `M = floor(min(floor(N/2), 500)/2) − 1` (lag `498` for `N = 2,000`; lag `360` for `N = 724`) are summed up to the last positive pair sum `S`, giving `τ_int = max(1, 1 + 2S)` and `N_eff = N / τ_int`.",
        "- **Public workflow.** From the repository root, run `python -m pip install -r requirements.txt` in a clean Python 3.12 environment, "
        "then `python reproduce_all_audits.py --rebuild`. The workflow uses archived arrays, analysis records and PyMOL views to regenerate numerical outputs, "
        "SI data tables, figures and the TOC graphic. Private author inputs are needed for Word documents. Re-extracting coordinates requires the original AMBER files.",
        "- **File provenance.** Table S6 covers 34 available files and six upstream digests. Its entry for `reproduce_all_audits.py` cites the historical version "
        "preserved under `provenance/905e425/`. The current driver stages that copy for file verification. See `ENVIRONMENT.md` for rendering dependencies.",
        "- **Scope of the archived benchmark.** The historical `ablation_summary.json` remains available to reproduce the archive. "
        "Its author-defined categories mix experimental context with simulated poses and do not provide independent activity labels. "
        "Tables S2A and S2B report the geometric and experimental information separately.",
        "",
        "---",
        "",
        "## Table S1. Archived trajectory summaries and IsPETase structure preparation",
        "",
        "### Table S1A. Archived benchmark for 17 trajectories (32,119 frames)",
        "",
        "For nitrogenase, this table retains the historical single-O angle criterion (70°–135°) and selected-solute field mask excluding FeMo-co. "
        "Figure 5 and Table S2A use both angles (60°–120°). Table S4A lists both angular definitions and reports the protein-only fields separately. "
        "A67 and Q192 in the archive refer to variants V70A and H195Q. Topology positions 67 and 192 correspond to sequence positions 70 and 195. "
        "DM denotes V70A/H195Q. This set of 17 trajectories differs from that in Figure 1c.",
        "",
        "| Family | System ID | T_MD | Env. | Len. | Str. | Frames | n_NAC | n_clean | Primary Axis | Fr-0 | NAC% | ΔG_conf (310.15 K) | Med (IQR) | NAC-Med | Coll. |",
        "|---|---|---|---|---|---:|---:|---:|---:|---|:---:|---:|---:|---:|---:|---:|",
    ]

    for sid, rec in v11["systems"].items():
        ev = rec["evaluation"]
        _, ch = next(iter(ev["nac_channels"].items()))
        ax1_name, ax1 = next(iter(ev["lef_axes"].items()))
        clean1 = ax1["clean_frames_E_parallel_MV_cm"]
        nac1 = ax1["nac_frames_E_parallel_MV_cm"]
        med4 = f"{clean1['median']/4:.2f} ({clean1['iqr']/4:.2f})" if clean1["median"] is not None else "—"
        nac4 = f"{nac1['median']/4:.2f}" if nac1["median"] is not None else "—"
        dg = f"{ch['dG_conf_kcal']:.2f}" if ch["dG_conf_kcal"] is not None else "n.o."
        t_md, env_lbl = FAMILY_TEMP_ENV.get(rec["family"], ("—", "—"))
        lines.append(
            f"| {rec['family'].replace('_Nitrogenase', '')} | `{sid}` | {t_md} | {env_lbl} | {NOMINAL_NS.get(sid, '—')} | "
            f"{rec['export']['default_stride']} | {ev['n_frames']} | {ch['nac_count']} | {clean1['n']} | `{ax1_name}` | "
            f"{'YES' if ch['static_frame0_is_nac'] else 'NO'} | {ch['nac_pct']:.2f}% | {dg} | {med4} | {nac4} | "
            f"{ax1['n_probe_collision_frames']} |"
        )

    lines += [
        "",
        "### Table S1B. Applicability-Boundary Stress Test — Unconstrained `IsPETase` Monomer (`HEMT`, 4 × 50 ns, 310.15 K, stride 1, protein-only)",
        "",
        "| Variant | PDB | Pre-MD Init. NAC | Prod. Fr-0 | Strict NAC (≤ 3.5 Å, 90°–120°) | C09 ≤ 5.0 Å | Cleft ≤ 6.0 Å | Met161···O10 (Å) | Angle ≤ 5.0 Å Med (p90 / Max) | Angle ≤ 3.5 Å Med (Max, n) | Attack LEF | C=O LEF |",
        "|---|---|:---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for k, ak in [("WT", "IsPETase_WT"), ("ThermoPETase", "IsPETase_ThermoPETase"), ("DuraPETase", "IsPETase_DuraPETase"), ("FAST_PETase", "IsPETase_FAST_PETase")]:
        v = pet["variants"][k]
        pa = pet_aud[ak]["c09_stats"]
        r3p = aud_r3["petase_angle_audit"][k]
        m161 = f"{v['bound_C09_Met161_O10_med_A']:.2f}" if v["bound_C09_Met161_O10_med_A"] is not None else "n.o."
        a5 = f"{pa['ang_when_d_le_5p0']['median']:.1f}° ({pa['ang_when_d_le_5p0']['p90']:.1f}° / {r3p['ang_le5_max']:.1f}°)" if pa["ang_when_d_le_5p0"]["median"] is not None else f"{v['flipped_C03_ang_med_deg']:.1f}° (C03*)"
        a35 = f"{pa['ang_when_d_le_3p5']['median']:.1f}° ({r3p['ang_le3p5_max']:.1f}°, n={pa['ang_when_d_le_3p5']['n']})" if pa["ang_when_d_le_3p5"]["median"] is not None else "n.o."
        att = f"{v['bound_C09_LEF_attack_eps4']:.2f}" if v["bound_C09_LEF_attack_eps4"] is not None else "n.o."
        co = f"{v['bound_C09_LEF_CO_eps4']:.2f}" if v["bound_C09_LEF_CO_eps4"] is not None else f"{v['flipped_C03_LEF_CO_eps4']:.2f} (C03*)"
        lines.append(
            f"| **{k}** | `{v['pdb']}` | {'YES' if v['pre_md_initial_strict_nac'] else 'NO'} ({v['pre_md_initial_ang_deg']:.1f}°) | "
            f"{'YES' if v['prod_frame0_strict_nac'] else 'NO'} | {v['strict_nac_count']}/1000 (0.0%, n≥90°={r3p['n_le5_ge90']}) | "
            f"{v['productive_C09_5A_pct']:.1f}% | {v['cleft_retention_6A_pct']:.1f}% | {m161} | {a5} | {a35} | {att} | {co} |"
        )

    lines += [
        "",
        "### Table S1C. Stage-Resolved Pre-MD and Production `Ser160:OG···HEMT:C09` Distance and Attack Angle (`5XH3` Transplant → Minimization → Equilibration → Production Frame 0)",
        "",
        "| Variant | Transplanted `inpcrd` | Post-`min1` | Post-`min2` (Unrestr.) | Post-`heat` | Post-`eq1a` | Post-`eq1` | Post-`eq2` (Equil End) | Prod Frame 0 (`autoimage`) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for k, ak in [("WT", "IsPETase_WT"), ("ThermoPETase", "IsPETase_ThermoPETase"), ("DuraPETase", "IsPETase_DuraPETase"), ("FAST_PETase", "IsPETase_FAST_PETase")]:
        st = aud_v23["ispetase_stages"][k]
        pf0 = pet_aud[ak]["prod_frame0"]
        def _fmt_st(rec):
            return f"{rec['d_OG_C09_A']:.2f} Å / {rec['ang_OG_C09_O10_deg']:.1f}°"
        lines.append(
            f"| **{k}** | {_fmt_st(st['initial_solv_inpcrd'])} | {_fmt_st(st['min1_rst7'])} | {_fmt_st(st['min2_rst7'])} | "
            f"{_fmt_st(st['heat_rst7'])} | {_fmt_st(st['eq1a_rst7'])} | {_fmt_st(st['eq1_rst7'])} | {_fmt_st(st['eq2_rst7'])} | {_fmt_st(pf0)} |"
        )
    lines.append("")
    lines.append("> Stage audit shows that after `min1`, the angles were below `90°` in all four structures (`85.1°–88.0°`; three crossed `90°` during `min1`, whereas `ThermoPETase` started at `89.45°`) and relaxed further during unrestrained minimization (`min2`, `68.9°–73.3°` at `d = 2.99–3.11 Å`), while the first recorded distance `> 5.0 Å` occurred at `eq2` for `WT` (`7.75 Å`; `7.93 Å / 89.9°` at `cpptraj autoimage` `prod_frame0` vs `75.64 Å` across the unimaged periodic box boundary) and at `prod_frame0` for `ThermoPETase` (`7.48 Å`).")
    thresholds = (85, 90, 95)
    stages = ("initial_solv_inpcrd", "min1_rst7", "min2_rst7")
    eligible = []
    for low in thresholds:
        numbers = []
        for stage in stages:
            n = sum(rec[stage]["d_OG_C09_A"] <= 3.5 and low <= rec[stage]["ang_OG_C09_O10_deg"] <= 120
                    for rec in aud_v23["ispetase_stages"].values())
            numbers.append(str(n))
        eligible.append(f"{low}° ({', '.join(numbers)})")
    lines.extend(["", "With distance ≤3.50 Å and the upper angle bound fixed at 120°, the lower angle threshold affects how many of the four structures "
                  "qualify initially, after Min1 and after Min2, in that order. Counts by threshold are " + ", ".join(eligible) + ". "
                  "All four structures lie below 85° after Min2."])
    lines += [
        "",
        "---",
        "",
        "## Table S2. Geometric thresholds, experimental context and PLA2G15 orientation",
        "",
        "### Table S2A. Per-trajectory sensitivity to the minimum fraction of aligned frames",
        "",
        "| Run | Hits / N | Hit % | ≥5% | ≥10% | ≥15% | ≥20% | ≥21% |",
        "|---|---:|---:|:---:|:---:|:---:|:---:|:---:|",
    ]
    occ = occupancy_rows(v11, aud_3u7q, aud_3u7q_u)
    lines.extend("| " + " | ".join(row) + " |" for row in occ)
    lines.extend([
        "",
        "The first 17 rows correspond to Figure 5. The last four are unmonitored nitrogenase trajectories in Group A (Table S4A). "
        "We used both Fe2–C–O angles (60°–120°) and a 4.50 Å distance cutoff in all nitrogenase rows. "
        "PLA2G15 and AOX1 use the reaction-specific criteria in Section 2.4. Yes indicates that the unrounded occupancy reached the indicated threshold. "
        "These cutoffs illustrate sensitivity to the rule and do not define catalytic activity.",
    ])
    fc = aud_r3["a67_md1_fixed_angle_control"]
    o_only = fc["single_O_60_120"] - fc["dual_O_60_120"]
    o1_only = fc["single_O1_60_120"] - fc["dual_O_60_120"]
    lines += [
        "",
        f"#### Fixed-Angle `60°–120°` Single-O vs Dual-O Control on `3U7Q A67_md1` (`N = {fc['n_frames']}`)",
        "",
        "| `A67_md1` Fixed-Window Control | Orientation Criterion (`d ≤ 4.50 Å`) | Hits / Total | Occupancy |",
        "|---|---|---:|---:|",
        f"| Single-O (`O`) | `60° ≤ θ(O) ≤ 120°` | {fc['single_O_60_120']} / {fc['n_frames']:,} | {fc['single_O_60_120']/fc['n_frames']*100:.2f}% |",
        f"| Single-O (`O1`) | `60° ≤ θ(O1) ≤ 120°` | {fc['single_O1_60_120']} / {fc['n_frames']:,} | {fc['single_O1_60_120']/fc['n_frames']*100:.2f}% |",
        f"| Dual-O (`O` & `O1`) | Both `O` and `O1` inside `60°–120°` | {fc['dual_O_60_120']} / {fc['n_frames']:,} | **{fc['dual_O_60_120']/fc['n_frames']*100:.2f}%** |",
        "",
        f"> Within the fixed `60°–120°` window, `{o_only}` frames satisfy only `O` and `{o1_only}` frames satisfy only `O1`; requiring dual-O drops occupancy below the `20%` cutoff. Separately, under the original `70°–135°` window (which also alters the angle range), `O` gives `{fc['orig_O_70_135']}/{fc['n_frames']:,} ({fc['orig_O_70_135']/fc['n_frames']*100:.2f}%)` vs swapped `O1` `{fc['swap_O1_70_135']}/{fc['n_frames']:,} ({fc['swap_O1_70_135']/fc['n_frames']*100:.2f}%)`.",
    ]

    lines += [
        "",
        "### Table S2B. Experimental context by compound or variant and the corresponding simulated conditions",
        "",
        "| Enzyme | Ligand or variant | Simulated pose or cohort | Experimental context |",
        "|---|---|---|---|",
    ]
    lines.extend("| " + " | ".join(row) + " |" for row in ASSAY_CONTEXT)
    lines.extend([
        "",
        "Repeated runs and alternative starting poses share the same experimental observation. "
        "For AOX1, the reported inactivation efficiencies are k_inact/K_I. For nitrogenase, the percentages describe "
        "electron allocation to formate. Neither quantity is an MD occupancy. Reference numbers follow the main text.",
    ])

    lines += [
        "",
        "### Table S2C. Human PLA2G15 (310.0 K) Joint NAC% Angle-Window Sensitivity (`d ≤ 3.5 Å`), Same-Distance Conditional Angle Rates & Post-Hoc Narrow Shells",
        "",
        "| System ID | Ester Site | d ≤ 3.5 Å (n/N) | NAC% [85°,120°] | NAC% [90°,120°] | NAC% [95°,120°] | Cond. [90°,120°] \\| d≤3.5 Å | Post-Hoc 2.90–3.10 Å | Q1 / Q2 / Q3 / Q4 NAC% | C=O LEF All / NAC |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|---:|",
    ]
    import sys as _sys
    _sys.path.insert(0, str(ROOT / "scripts"))
    import run_round3_audits as _r3a
    pla_cond = _r3a.compute_pla2g15_conditional(P2_DIR / "pla2g15_2d_dist_ang.npz")
    ester_map = {
        "PLA2G15_DPG_md1": "Primary sn-1 (C25=O10)",
        "PLA2G15_R22_md1": "Secondary sn-2 (C7=O9)",
        "PLA2G15_B23_md1": "Primary sn-3' (C25=O10)",
        "PLA2G15_B23_md2": "Primary sn-3' (C25=O10)",
    }
    for sid, r in aud_pla.items():
        pc = pla_cond[sid]
        sh = pc["posthoc_narrow_shells"]["2.90-3.10"]
        qs = " / ".join(f"{q:.1f}%" for q in r["quarters_nac_pct"])
        ca = r["carbonyl_C_to_O_clean_eps4"]["median"]
        cn = r["carbonyl_C_to_O_nac_eps4"]["median"]
        cn_s = f"{cn:.2f}" if cn is not None else "n.o."
        lines.append(
            f"| `{sid}` | {ester_map[sid]} | {r['dist_le_3p5_pct']:.2f}% ({pc['n_prox_le3p5']}/{pc['n_total']}) | {r['nac_85_120_pct']:.2f}% | "
            f"**{r['nac_pct']:.2f}%** | {r['nac_95_120_pct']:.2f}% | {pc['cond_le3p5_hits']}/{pc['n_prox_le3p5']} ({pc['cond_le3p5_pct']:.2f}%) | "
            f"{sh['hits']}/{sh['n_shell']} ({sh['cond_pct']:.2f}%) | {qs} | {ca:.2f} / {cn_s} |"
        )
    lines.append("")
    lines.append("> *Post-hoc narrow-shell sensitivity (`2.80–3.20 Å` / `2.95–3.05 Å`, sharing frames with `2.90–3.10 Å`)*: `DPG` `23.79%` / `25.26%`, `R22` `13.04%` / `13.65%`, `B23 md1` `5.36%` / `4.57%`, `B23 md2` `0.00%` / `0.00%`. Four `0.05 Å` sub-slices across `(2.90, 3.10] Å` (`DPG` vs `R22` vs `B23 md1` vs `B23 md2`): `(2.90, 2.95]` `50/241 (20.7%)` vs `21/136 (15.4%)` vs `10/229 (4.4%)` vs `0/21 (0%)`; `(2.95, 3.00]` `57/216 (26.4%)` vs `19/144 (13.2%)` vs `11/250 (4.4%)` vs `0/33 (0%)`; `(3.00, 3.05]` `42/176 (23.9%)` vs `18/127 (14.2%)` vs `12/253 (4.7%)` vs `0/56 (0%)`; `(3.05, 3.10]` `24/125 (19.2%)` vs `12/104 (11.5%)` vs `6/220 (2.7%)` vs `0/99 (0%)`. Equal-run `B23` proximity (`(99.29% + 64.60%)/2 = 81.94%`) is lower than `DPG` (`91.96%`), so proximity reversal applies specifically to `B23 md1`, whereas low conditional pass rates hold in both `B23` trajectories.")
    aud_v23 = json.loads((P2_DIR / "audit_v23_blind_review.json").read_text(encoding="utf-8"))
    lines += [
        "",
        "### Table S2C (Sub-table). All-Clean Carbonyl (`C→O`) Oxyanion-Hole Sub-Backbone (`N–H` Amide vs Remaining `CαHα + C=O` Backbone) and Side-Chain Decomposition (`MV/cm`, `ε_eff = 4`; Signed Ratios Use Each Residue's Whole or Backbone Mean as Denominator)",
        "",
        "| System (`n_clean`) | Residue (Precursor) | Whole | Total BB | Amide `N–H` | Other BB (`CαHα+C=O`) | Side Chain | `N–H` / Whole | `N–H` / BB | `d(N···O) ≤ 3.5 Å` | `q_NH` (*e*) |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _psid, _prec in aud_v23["bb_sc_pla2g15"].items():
        for _rlab in ("ASH13", "MET166"):
            _rx = _prec["residues"][_rlab]
            _nh = _rx["bb_nh_amide_mean"]
            lines.append(
                f"| `{_psid}` ({_prec['n_clean']}) | `{_rlab}` (`{_rx['precursor_res']}`) | {_rx['whole_mean']:+.3f} | {_rx['bb_mean']:+.3f} | "
                f"{_nh:+.3f} | {_rx['bb_ca_co_mean']:+.3f} | {_rx['sc_mean']:+.3f} | {100.0*_nh/_rx['whole_mean']:.1f}% | "
                f"{100.0*_nh/_rx['bb_mean']:.1f}% | {_rx['pct_d_N_Ocarb_le_3p5A']:.1f}% | {_rx['q_nh_sum_e']:+.4f} |"
            )
    dpg = aud_v23["bb_sc_pla2g15"]["PLA2G15_DPG_md1"]
    frac = [100*dpg["residues"][res]["bb_mean"]/dpg["residues"][res]["whole_mean"]
            for res in ("ASH13", "MET166")]
    lines.extend(["", f"Across all {dpg['n_clean']:,} clean DPG frames, backbone atoms accounted for {frac[0]:.1f}% and {frac[1]:.1f}% "
                  "of the respective ASH13 and MET166 mean contributions. Each percentage uses the corresponding whole-residue mean as denominator."])
    lines += [
        "",
        "---",
        "",
        "## Table S3. State-Conditional Explicit 5 Å & 8 Å Water-Shell LEF Ablation & Direct Untruncated NAC Full-Water Audit (v3, ε_eff = 4, 0 Collisions)",
        "",
        "> 3U7Q uses unified strict dual-oxygen `[60°, 120°]` NAC frames matching Figure 2. Full-water audits directly evaluate untruncated periodic solvent boxes on **100% of all 131 stride-10 audited NAC frames** (drawn from 778 stride-10 audited frames / 1,302 full-trajectory NAC frames; `0/131` truncated, `max |ΔE| = 0.0000 MV/cm`) alongside 10-frame All-clean checks. In `3U7Q V70A`, `Sol-All`, `Prot-All`, and `Sol-Bnd` flip median sign at +8 Å, whereas `Sol-Dis` is already negative dry (`−0.42 → −1.92 MV/cm`).",
        "",
        "| System | Subset (n) | WAT ≤5/≤8 Å | Dry Env | +5 Å WAT | +8 Å WAT | ρ5 / ρ8 | Med Sign (+5/+8) | Frame Agree (+5/+8) | Direct Full-WAT Audit |",
        "|---|---|---:|---:|---:|---:|---:|:---:|:---:|---|",
    ]
    for c in wat["cases"]:
        fa_all = c["full_water_audit_all_10fr"]
        fa_nac = c["full_water_audit_nac_exact"]
        all_aud = (
            f"0/{fa_all['n_checked']} trunc (0.0000)"
            if not fa_all["truncated"]
            else f"{fa_all['n_truncated_frames']}/{fa_all['n_checked']} spot10 trunc (prod fr 1600,1800 dissoc d>52Å; Δ={fa_all['max_abs_E_plus8_diff_eps4_MV_cm']:.2f})"
        )
        nac_aud = (
            f"0/{fa_nac['n_checked']} NAC trunc (0.0000)"
            if not fa_nac["truncated"]
            else f"{fa_nac['n_truncated_frames']}/{fa_nac['n_checked']} trunc (Δ={fa_nac['max_abs_E_plus8_diff_eps4_MV_cm']:.2f})"
        )
        for sk, slbl, aud_col in [
            ("protein_only_all_clean", "Prot-Only All-clean", all_aud),
            ("solute_all_clean", "Solute All-clean", all_aud),
            ("solute_bound_non_nac", "Solute Bound-non-NAC", "—"),
            ("solute_dissociated", "Solute Dissociated", "—"),
            ("solute_nac_clean", "Solute NAC-clean", nac_aud),
            ("protein_only_nac_clean", "Prot-Only NAC-clean", nac_aud),
        ]:
            s = c[sk]
            if s.get("n", 0) == 0:
                lines.append(f"| `{c['id']}` | {slbl} (0) | — | — | — | — | — | — | — | — |")
                continue
            med_s = f"{'Y' if s['median_sign_preserved_5A'] else 'N'}/{'Y' if s['median_sign_preserved_8A'] else 'N'}"
            fw_s = f"{s['framewise_sign_agreement_5A_pct']:.1f}%/{s['framewise_sign_agreement_8A_pct']:.1f}%"
            lines.append(
                f"| `{c['id']}` | {slbl} ({s['n']}) | {s['n_wat_5A_mean']:.2f} / {s['n_wat_8A_mean']:.1f} | "
                f"{s['E_env_only_eps4_median']:.2f} | {s['E_env_plus_5A_wat_eps4_median']:.2f} | {s['E_env_plus_8A_wat_eps4_median']:.2f} | "
                f"{s['spearman_env_vs_plus5A']:.2f} / {s['spearman_env_vs_plus8A']:.2f} | {med_s} | {fw_s} | {aud_col} |"
            )

    _ws_sol = aud_v23["water_subset_breakdown"]["3U7Q_E2_A67_md1"]
    _ws_po = aud_v23["water_subset_breakdown_protein_only"]["3U7Q_E2_A67_md1"]
    lines += [
        "",
        "### Table S3 (Sub-table A). Matched-Mask (`Protein-Only` vs `Selected-Solute`) Subset Medians and Means on `3U7Q_E2_A67_md1` (`wat40` Cap; Sample Medians Are Non-Additive)",
        "",
        "| Mask | Subset (`n`) | Dry Med | `+5 Å` Med | `+8 Å` Med | Dry Mean | `+8 Å` Mean |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for _mname, _mdict in [("Protein-Only", _ws_po), ("Selected-Solute", _ws_sol)]:
        for _sk, _sl in [("all_clean", "All-clean"), ("nac_clean", "NAC-clean (100% full-box verified)"), ("non_nac_clean", "Non-NAC-clean"), ("bound_non_nac_clean", "Bound non-NAC (d ≤ 5 Å)"), ("dissociated_gt5A_clean", "Dissociated (d > 5 Å)")]:
            _sx = _mdict[_sk]
            lines.append(f"| {_mname} | {_sl} (`{_sx['n']}`) | {_sx['no_wat_med']:+.2f} | {_sx['cut5_med']:+.2f} | {_sx['cut8_med']:+.2f} | {_sx['no_wat_mean']:+.2f} | {_sx['cut8_mean']:+.2f} |")

    lines += [
        "",
        "### Table S3 (Sub-table B). Direct 10-Frame Periodic Full-Box `≤ 8.0 Å` Water-Oxygen Count Verification on `3U7Q_E2_A67_md1`",
        "",
        "| Stride-10 Index | Raw Prod Frame (0-based) | `d(Fe2···C)` (Å) | State | `wat40` Waters `≤ 8.0 Å` | Full-Box Waters `≤ 8.0 Å` | Truncated Waters `≤ 8.0 Å` |",
        "|---:|---:|---:|---|---:|---:|---:|",
    ]
    for _sr in aud_v23["water_spot10_details"]["3U7Q_E2_A67_md1"]:
        lines.append(
            f"| {_sr['frame_0based']} | {_sr['raw_traj_frame_0based']} | {_sr['d_nac_A']:.3f} | `{_sr['state']}` | "
            f"{_sr['n_close40_le8A']} | {_sr['n_fullbox_le8A']} | **{_sr['n_truncated_le8A']}** |"
        )

    lines += [
        "",
        "---",
        "",
        "## Table S4A. Nitrogenase 3U7Q (300.0 K) — Group A Unfiltered Ensemble (`n = 11` Trajectories, 20,530 Frames; Shares 5 Runs* with Group B)",
        "",
        "The four additional unmonitored runs are distinct from the historical campaign in Table S4C, Part 9. "
        "The two V70A runs (A67_unfilt_md2 and A67_unfilt_md3) contributed 4,000 frames with no hits. "
        "The H195Q counterparts contributed 4,000 frames with 29 hits. A trajectory with no aligned frame contributes to the occupancy denominator "
        "but has no hit-conditioned field mean.",
        "",
        "| System | N | Dist ≤ 4.5 Å | Orig O | Dual-O [60°,120°] (ΔG 300 K) | Dual-O [45°,135°] | min≥70° | H1 / H2 | Dual-O Med (Sol / Prot) | Prot Mean: pos192 + Rest = Total | Exit >9 Å / d_med | Full-Traj N_eff (d / E) |",
        "|---|---:|---:|---:|---:|---:|---:|---|---:|---|---|---:|",
    ]
    import math
    RT300 = 0.001987204 * 300.0
    for sid, r in aud_3u7q.items():
        sd = r["symmetry_definitions"]
        h1, h2 = r["halves_convergence"][0], r["halves_convergence"][1]
        eb = r["dual60_120_env_breakdown_eps4"]
        p192_lbl = r["key_second_sphere_residues_eps4"]["pos_192"]["residue"]
        f60 = sd["dual_sym_60_120"]["nac_count"] / r["n_frames"]
        dg300 = f"{-RT300*math.log(f60):.2f}" if f60 > 0 else "n.o."
        star = "*" if sid in ("3U7Q_E2_WT_md1", "3U7Q_E2_WT_md2", "3U7Q_E2_WT_md3", "3U7Q_E2_DM_md1", "3U7Q_E2_DM_md2") else ""
        n_tot = r["n_frames"]
        lines.append(
            f"| `{sid}`{star} | {n_tot} | {sd['dist_only_4p5']['nac_count']/n_tot*100:.2f}% | {sd['orig_O_70_135']['nac_count']/n_tot*100:.2f}% | "
            f"**{sd['dual_sym_60_120']['nac_count']/n_tot*100:.2f}%** ({dg300}) | {sd['dual_sym_45_135']['nac_count']/n_tot*100:.2f}% | {sd['dual_minO_ge70']['nac_count']/n_tot*100:.2f}% | "
            f"{h1['dual60_120_nac_pct']:.1f}% / {h2['dual60_120_nac_pct']:.1f}% | "
            f"{sd['dual_sym_60_120']['E_solute_eps4_nac_median']:+.2f} / **{sd['dual_sym_60_120']['E_prot_only_eps4_nac_median']:+.2f}** | "
            f"{p192_lbl} {eb['pos192_mean']:+.2f} + ({eb['rest_of_protein_minus_pos192']:+.2f}) = **{eb['protein_only_total_mean']:+.2f}** | "
            f"core unfilt. | {r['neff_dist']['n_eff']:.1f} / {r['neff_E_prot_only']['n_eff']:.1f} |"
        )
    for sid, r in aud_3u7q_u.items():
        sd = r["symmetry_definitions"]
        h1, h2 = r["halves_dual60_pct"]
        eb = r["dual60_120_env_breakdown_eps4"]
        f60 = sd["dual_sym_60_120"]["nac_count"] / r["n_frames"]
        dg300 = f"{-RT300*math.log(f60):.2f}" if f60 > 0 else "n.o."
        med_s = f"{sd['dual_sym_60_120']['E_solute_eps4_nac_median']:+.2f} / **{sd['dual_sym_60_120']['E_prot_only_eps4_nac_median']:+.2f}**" if eb else "n.o."
        bd_s = f"{eb['pos192_residue']} {eb['pos192_mean']:+.2f} + ({eb['rest_of_protein_minus_pos192']:+.2f}) = **{eb['protein_only_total_mean']:+.2f}**" if eb else "n.o. (bulk exit)"
        esc_s = f"{r['first_exit_gt9A_ns']:.1f} ns / {r['d_median_A']:.1f} Å"
        n_tot = r["n_frames"]
        lines.append(
            f"| `{sid}` | {n_tot} | {sd['dist_only_4p5']['nac_count']/n_tot*100:.2f}% | {sd['orig_O_70_135']['nac_count']/n_tot*100:.2f}% | "
            f"**{sd['dual_sym_60_120']['nac_count']/n_tot*100:.2f}%** ({dg300}) | {sd['dual_sym_45_135']['nac_count']/n_tot*100:.2f}% | {sd['dual_minO_ge70']['nac_count']/n_tot*100:.2f}% | "
            f"{h1:.1f}% / {h2:.1f}% | {med_s} | {bd_s} | {esc_s} | {r['neff_dist']['n_eff']:.1f} / {r['neff_E_prot_only']['n_eff']:.1f} |"
        )

    lines += [
        "",
        "## Table S4B. Nitrogenase 3U7Q (300.0 K) — Group B Cavity-Retained Multi-Replicate Selection (`n = 12`, `3 × 200 ns/variant`, 24,000 Frames; Shares 5 Runs* with Group A)",
        "",
        "> Group B includes three WT runs and three retained runs for each mutant. The WT runs and DM runs 1 and 2 are shared with Group A. "
        "We used a 4.50 Å distance cutoff and both 60°–120° angle criteria. An interruption of at least five consecutive frames beyond the cutoff "
        "separates two contacts at the 0.1 ns sampling interval. The 4.15–4.50 Å column reports the angular pass rate among outer-shell frames.",
        "",
        "| System | N | Dist ≤ 4.5 Å | Dual-O [60°,120°] (ΔG 300 K) | Dual-O [45°,135°] | min≥70° | P(60\\|d≤4.5) | Bouts (≤4.5 Å) | 4.15–4.50 Å (%) | H1 / H2 | Dual-O Med (Sol / Prot) | Prot Mean: pos192 + Rest = Total | Full-Traj N_eff |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|---:|",
    ]
    gb_r3 = aud_r3["group_b_retained"]
    import numpy as _np
    gb_npz = _np.load(P2_DIR / "3u7q_group_b_per_frame.npz")

    def _gb_prot_nac_med(run_k: str) -> float:
        d_a = gb_npz[f"{run_k}_dist_A"]
        o_a = gb_npz[f"{run_k}_theta_O_deg"]
        o1_a = gb_npz[f"{run_k}_theta_O1_deg"]
        ep_a = gb_npz[f"{run_k}_E_prot_eps4"]
        m_a = (d_a <= 4.50) & (o_a >= 60.0) & (o_a <= 120.0) & (o1_a >= 60.0) & (o1_a <= 120.0)
        return float(_np.median(ep_a[m_a]))

    gb_neff = neff_v2["group_b"]
    for wt_id, r3k in [("3U7Q_E2_WT_md1", "WT_md1"), ("3U7Q_E2_WT_md2", "WT_md2"), ("3U7Q_E2_WT_md3", "WT_md3")]:
        r = aud_3u7q[wt_id]
        r3 = gb_r3[r3k]
        nv = gb_neff[r3k]
        sd = r["symmetry_definitions"]
        h1, h2 = r["halves_convergence"][0], r["halves_convergence"][1]
        eb = r["dual60_120_env_breakdown_eps4"]
        p192_lbl = r["key_second_sphere_residues_eps4"]["pos_192"]["residue"]
        nb_out = r3["narrow_bins"]["4.15-4.50"]
        b415 = nb_out["n_dual60"] / nb_out["n_prox"] * 100.0
        cond_all = r3["n_dual60"] / r3["n_prox"] * 100.0
        f60 = sd["dual_sym_60_120"]["nac_count"] / r["n_frames"]
        dg300 = f"{-RT300*math.log(f60):.2f}" if f60 > 0 else "n.o."
        prot_med_exact = _gb_prot_nac_med(r3k)
        n_tot = r["n_frames"]
        lines.append(
            f"| `{wt_id}`* | {n_tot} | {sd['dist_only_4p5']['nac_count']/n_tot*100:.2f}% | **{sd['dual_sym_60_120']['nac_count']/n_tot*100:.2f}%** ({dg300}) | "
            f"{sd['dual_sym_45_135']['nac_count']/n_tot*100:.2f}% | {sd['dual_minO_ge70']['nac_count']/n_tot*100:.2f}% | {cond_all:.1f}% | "
            f"{r3['n_bouts_gap0p5ns']} | {b415:.1f}% | {h1['dual60_120_nac_pct']:.1f}% / {h2['dual60_120_nac_pct']:.1f}% | "
            f"{sd['dual_sym_60_120']['E_solute_eps4_nac_median']:+.2f} / **{prot_med_exact:+.2f}** | "
            f"{p192_lbl} {eb['pos192_mean']:+.2f} + ({eb['rest_of_protein_minus_pos192']:+.2f}) = **{eb['protein_only_total_mean']:+.2f}** | "
            f"{nv['neff_dist']['n_eff']:.1f} / {nv['neff_E_prot_only']['n_eff']:.1f} |"
        )
    for sid, r in aud_3u7q_r.items():
        r3 = gb_r3[sid]
        nv = gb_neff[sid]
        sd = r["symmetry_definitions"]
        h1, h2 = r["halves_convergence"][0], r["halves_convergence"][1]
        eb = r["dual60_120_env_breakdown_eps4"]
        nb_out = r3["narrow_bins"]["4.15-4.50"]
        b415 = nb_out["n_dual60"] / nb_out["n_prox"] * 100.0
        cond_all = r3["n_dual60"] / r3["n_prox"] * 100.0
        f60 = sd["dual_sym_60_120"]["nac_count"] / r["n_frames"]
        dg300 = f"{-RT300*math.log(f60):.2f}" if f60 > 0 else "n.o."
        star = "*" if sid in ("DM_data_md1", "DM_data_md2") else ""
        prot_med_exact = _gb_prot_nac_med(sid)
        n_tot = r["n_frames"]
        lines.append(
            f"| `{sid}`{star} | {n_tot} | {sd['dist_only_4p5']['nac_count']/n_tot*100:.2f}% | **{sd['dual_sym_60_120']['nac_count']/n_tot*100:.2f}%** ({dg300}) | "
            f"{sd['dual_sym_45_135']['nac_count']/n_tot*100:.2f}% | {sd['dual_minO_ge70']['nac_count']/n_tot*100:.2f}% | {cond_all:.1f}% | "
            f"{r3['n_bouts_gap0p5ns']} | {b415:.1f}% | {h1['dual60_pct']:.1f}% / {h2['dual60_pct']:.1f}% | "
            f"{sd['dual_sym_60_120']['E_solute_eps4_nac_median']:+.2f} / **{prot_med_exact:+.2f}** | "
            f"{eb['pos192_residue']} {eb['pos192_mean']:+.2f} + ({eb['rest_of_protein_minus_pos192']:+.2f}) = **{eb['protein_only_total_mean']:+.2f}** | "
            f"{nv['neff_dist']['n_eff']:.1f} / {nv['neff_E_prot_only']['n_eff']:.1f} |"
        )
    lines.append("")
    lines.append("> Note on `Full-Traj N_eff`: All 12 Group B rows report unified `N_eff (d / E_prot)` from `audit_3u7q_neff_v2.json` (recomputed directly from `3u7q_group_b_per_frame.npz` using consecutive lag pairs `(1, 2)` through `(497, 498)` matching §2.3 and Table S4A). The original historical receipt `audit_3u7q_retained_s1.json` is preserved unedited on disk (where an uncapped lag window shifted `d` on `V70A_data_md1` `13.2→14.0`, `H195Q_data_md1` `6.6→6.8`, `H195Q_data_md3` `15.4→17.8` and `E_prot` on `V70A_data_md2` `7.6→7.9`, `DM_data_md3` `6.2→6.8`).")

    # Table S4C: Per-trajectory Inner (<=4.15 A) vs Outer (4.15-4.50 A) shell counts for ALL 4 variants + continuous angle + 7 sub-bins + Group B LEF means
    import orientation_audit as _oa
    oa_res = _oa.compute_orientation_audit(P2_DIR / "3u7q_group_b_per_frame.npz")
    rad_loo = _r3a.compute_cumulative_radial_and_loo(gb_r3)
    gb_lef = _r3a.compute_group_b_lef_means(aud_3u7q, aud_3u7q_r)
    lines += [
        "",
        "## Table S4C. Group B Per-Trajectory Inner (`≤ 4.15 Å`) vs Outer (`4.15–4.50 Å`) Orientation Breakdown, Continuous Angular Deviation, 0.05 Å Sub-Bins & Variant-Level Protein LEF Means",
        "",
        "### Part 1: Per-Trajectory Inner vs Outer Dual-O `[60°, 120°]` Counts & Continuous Side-On Deviation (`Δθ_side = max(|θ_O − 90°|, |θ_O1 − 90°|)`)",
        "",
        "> Note: `Δθ_side ≤ 30°` is equivalent to the angular component (`[60°, 120°]`) of the dual-oxygen criterion, whereas joint occupancy (`dual_sym_60_120`) additionally requires `d ≤ 4.50 Å`. Equal-trajectory-weighted outer-shell pass rates (`52.65%` in `DM` vs `11.94%` in `WT`) corroborate pooled outer-shell rates (`50.68%` vs `8.14%`), and per-trajectory outer-shell shares of Dual-O hits separate `V70A` (`26.4%–48.9%`, pooled `35.0%`) from `DM` (`87.5%–92.5%`, pooled `88.5%`) without overlap. Leave-one-out 2-vs-2 trajectory checks (`9` overlapping pairs, diagnostic rather than independent tests): outer-shell `4.15–4.50 Å` conditional orientation stays `DM > WT` in **`9/9`** pairs (and `170/355 = 47.89%` vs `74/909 = 8.14%` even on the 5 shared trajectories `DM md1–2` vs `WT md1–3` alone), and all three `DM` trajectories have smaller full-outer-shell median deviations from `90°` side-on (`23.9°–32.4°`) than any `WT` trajectory (`49.7°–74.0°`); inner `≤ 4.15 Å` conditional orientation stays `DM > WT` in **`7/9`** pairs; joint occupancy is `DM > WT` at `4.50 Å` in **`7/9`** pairs, `DM < WT` at `4.15 Å` in **`6/9`** pairs, and reproduces the full-ensemble positive-to-negative reversal (`4.22% vs 2.23%` → `0.48% vs 1.00%`) in **`4/9`** pairs (`WT_md1` supplies `55/60` inner `WT` hits).",
        "",
        "| Run / Variant | Inner `≤ 4.15 Å` (hits/prox) | Inner Rate | Outer `4.15–4.50 Å` (hits/prox) | Outer Rate | Outer Med `Δθ_side` | Total `≤ 4.50 Å` (hits/prox) | Total Rate | Outer Share of Hits |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for grp_k in ("V70A", "DM", "WT", "H195Q"):
        rows_io = rad_loo["group_b_inner_outer_per_run"][grp_k]
        for rr in rows_io:
            sh_o = rr["outer_d60"] / rr["all_d60"] * 100.0 if rr["all_d60"] else 0.0
            med_dev = oa_res["per_run_outer"][rr["run"]]["median_deviation_deg"]
            lines.append(
                f"| `{rr['run']}` | {rr['inner_d60']}/{rr['inner_prox']} | {rr['inner_pct']:.2f}% | "
                f"{rr['outer_d60']}/{rr['outer_prox']} | {rr['outer_pct']:.2f}% | {med_dev:.1f}° | "
                f"{rr['all_d60']}/{rr['all_prox']} | {rr['all_pct']:.2f}% | {sh_o:.1f}% |"
            )
        t_in_d = sum(r["inner_d60"] for r in rows_io)
        t_in_p = sum(r["inner_prox"] for r in rows_io)
        t_ou_d = sum(r["outer_d60"] for r in rows_io)
        t_ou_p = sum(r["outer_prox"] for r in rows_io)
        t_al_d = sum(r["all_d60"] for r in rows_io)
        t_al_p = sum(r["all_prox"] for r in rows_io)
        p_dev = oa_res["pooled_outer"][grp_k]["median_deviation_deg"]
        lines.append(
            f"| **{grp_k} Pooled** | **{t_in_d}/{t_in_p}** | **{t_in_d/t_in_p*100:.2f}%** | "
            f"**{t_ou_d}/{t_ou_p}** | **{t_ou_d/t_ou_p*100:.2f}%** | **{p_dev:.1f}°** | "
            f"**{t_al_d}/{t_al_p}** | **{t_al_d/t_al_p*100:.2f}%** | **{t_ou_d/t_al_d*100:.1f}%** |"
        )
    lines += [
        "",
        "### Part 2: Residue-192 and Total Protein Fields in Group B Dual-O NAC Frames (`ε_eff = 4`, MV/cm)",
        "",
        "| Variant | Dual-O NAC Counts (md1/md2/md3) | pos192 (Traj Eq-Wt) | pos192 (Frame-Wt) | Total Protein (Traj Eq-Wt) | Total Protein (Frame-Wt) | LOO Total Range (Eq-Wt / Frame-Wt) |",
        "|---|---|---:|---:|---:|---:|---|",
    ]
    for vk in ("V70A", "DM", "WT", "H195Q"):
        gl = gb_lef[vk]
        nc_s = "/".join(str(x) for x in gl["nac_counts"])
        le_rng = f"{min(gl['loo_total_prot_traj_eq']):+.2f}..{max(gl['loo_total_prot_traj_eq']):+.2f}"
        lf_rng = f"{min(gl['loo_total_prot_frame_wt']):+.2f}..{max(gl['loo_total_prot_frame_wt']):+.2f}"
        lines.append(
            f"| **{vk}** | {nc_s} | {gl['pos192_traj_eq_mean']:+.2f} | {gl['pos192_frame_wt_mean']:+.2f} | "
            f"**{gl['total_prot_traj_eq_mean']:+.2f}** | **{gl['total_prot_frame_wt_mean']:+.2f}** | `{le_rng}` / `{lf_rng}` |"
        )
    lines.append("")
    lines.append("> Leave-one-out sensitivity of Group B mean total protein fields: omitting `V70A_data_md2` shifts `V70A` from `−0.23 → +2.57` (eq-wt) and `−0.25 → +2.75 MV/cm` (frame-wt), and omitting `DM_data_md2` shifts `DM` from `−1.44 → +0.55` (eq-wt) and `−2.72 → +1.34 MV/cm` (frame-wt); `WT` (omitting `WT_md1`: `−0.22 / +0.18`) and `H195Q` (omitting `H195Q_data_md3`: `−0.26 / +0.14`) change sign only under frame weighting.")
    lines += [
        "",
        "### Part 3: Post-Hoc Outer-Shell `0.05 Å` Radial Sub-Bin Sensitivity (`(4.15, 4.50] Å`, Pooled `DM` vs `WT`)",
        "",
        "| Sub-Bin (`d_gt–d_le`, Å) | `DM` Hits / Frames | `DM` Pass Rate | `DM` Med `Δθ_side` | `WT` Hits / Frames | `WT` Pass Rate | `WT` Med `Δθ_side` |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for rd, rw in zip(oa_res["pooled_subbins"]["DM"], oa_res["pooled_subbins"]["WT"]):
        lines.append(
            f"| `{rd['d_gt_A']:.2f}–{rd['d_le_A']:.2f}` | {rd['hits']}/{rd['frames']} | **{rd['pass_percent']:.2f}%** | {rd['median_deviation_deg']:.1f}° | "
            f"{rw['hits']}/{rw['frames']} | {rw['pass_percent']:.2f}% | {rw['median_deviation_deg']:.1f}° |"
        )
    dm_po = oa_res["pooled_outer"]["DM"]
    wt_po = oa_res["pooled_outer"]["WT"]
    lines.append(
        f"| **Pooled Outer Shell (frame-wt)** | **{dm_po['hits']}/{dm_po['frames']}** | **{dm_po['pass_percent']:.2f}%** | **{dm_po['median_deviation_deg']:.1f}°** | "
        f"**{wt_po['hits']}/{wt_po['frames']}** | **{wt_po['pass_percent']:.2f}%** | **{wt_po['median_deviation_deg']:.1f}°** |"
    )
    lines.append(
        f"| **Equal-Bin Mean (7 bins, 1/7 wt)** | — | **{oa_res['equal_bin_mean_pass_pct']['DM']:.2f}%** | — | "
        f"— | **{oa_res['equal_bin_mean_pass_pct']['WT']:.2f}%** | — |"
    )
    dm_bmin = min(r["pass_percent"] for r in oa_res["pooled_subbins"]["DM"])
    dm_bmax = max(r["pass_percent"] for r in oa_res["pooled_subbins"]["DM"])
    wt_bmin = min(r["pass_percent"] for r in oa_res["pooled_subbins"]["WT"])
    wt_bmax = max(r["pass_percent"] for r in oa_res["pooled_subbins"]["WT"])
    loo63 = oa_res["subbin_loo_summary"]
    mc63 = loo63["min_margin_case"]
    lines.append("")
    lines.append(
        f"> Post-hoc sensitivity check (left-open, right-closed `0.05 Å` intervals): pooled `DM > WT` holds in all `7/7` sub-bins (`{dm_bmin:.2f}%–{dm_bmax:.2f}%` vs `{wt_bmin:.2f}%–{wt_bmax:.2f}%`) and in all `{loo63['dm_pass_gt_wt_count']}/{loo63['total_combinations']}` (`7 × 9`) overlapping within-bin 2-vs-2 leave-one-out combinations (minimum margin `+{loo63['min_margin_pp']:.2f}` percentage points in `{mc63['d_gt_A']:.2f}–{mc63['d_le_A']:.2f} Å` omitting `{mc63['dm_omitted']}` and `{mc63['wt_omitted']}`: `{mc63['dm_hits']}/{mc63['dm_frames']}` vs `{mc63['wt_hits']}/{mc63['wt_frames']}`), mitigating within-shell distance-distribution concerns. Because all seven intervals and 63 combinations reuse the same six trajectories (individual run-by-bin cells contain as few as 2–3 frames and do not preserve 3-vs-3 per-trajectory separation in every narrow bin; e.g., in `4.15–4.20 Å`, `DM_data_md2` median `Δθ_side` is `40.5°` [`13/28`] vs `WT_md3` `28.2°` [`2/3`]), they do not constitute independent tests."
    )
    hds = oa_res["hit_dist_summary"]
    v_meds = [hds["V70A"][c]["median_A"] for c in ("V70A_data_md1", "V70A_data_md2", "V70A_data_md3")]
    d_meds = [hds["DM"][c]["median_A"] for c in ("DM_data_md1", "DM_data_md2", "DM_data_md3")]
    v_raw_min = min(hds["V70A"][c]["min_A"] for c in hds["V70A"])
    v_raw_max = max(hds["V70A"][c]["max_A"] for c in hds["V70A"])
    d_raw_min = min(hds["DM"][c]["min_A"] for c in hds["DM"])
    d_raw_max = max(hds["DM"][c]["max_A"] for c in hds["DM"])
    lines += [
        "",
        "### Part 4: Post-Hoc Inner–Outer Split-Boundary Sensitivity (`V70A` vs `DM`, Fixed `d ≤ 4.50 Å` & Dual-O `[60°, 120°]`)",
        "",
        "| Split Boundary `d_split` (Å) | `V70A` Outer-Share (`md1 / md2 / md3`) | `V70A` Range | `DM` Outer-Share (`md1 / md2 / md3`) | `DM` Range | `min(DM) − max(V70A)` (pp) |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for sr in oa_res["radial_split_14"]:
        vp = " / ".join(f"{x:.1f}%" for x in sr["v70a_pcts"])
        dp = " / ".join(f"{x:.1f}%" for x in sr["dm_pcts"])
        vmin, vmax = min(sr["v70a_pcts"]), max(sr["v70a_pcts"])
        dmin, dmax = min(sr["dm_pcts"]), max(sr["dm_pcts"])
        lines.append(
            f"| `{sr['split_A']:.2f}` | {vp} | `{vmin:.1f}%–{vmax:.1f}%` | "
            f"{dp} | `{dmin:.1f}%–{dmax:.1f}%` | **`+{sr['min_dm_minus_max_v70a_pp']:.2f}`** |"
        )
    lines.append("")
    lines.append(
        f"> Note: Each row varies only the internal split `d_split` (computing the percentage of `d ≤ 4.50 Å` dual-O `[60°, 120°]` hits with `d > d_split`). Without any internal split, per-trajectory hit-distance medians are `{min(v_meds):.2f}–{max(v_meds):.2f} Å` for `V70A` (`12, 92, 159` hits; raw `min–max` `{v_raw_min:.2f}–{v_raw_max:.2f} Å`) versus `{min(d_meds):.2f}–{max(d_meds):.2f} Å` for `DM` (`40, 152, 61` hits; raw `min–max` `{d_raw_min:.2f}–{d_raw_max:.2f} Å`), confirming that raw hit distances overlap whereas per-trajectory outer-shell hit shares remain separated across all `14/14` tested split boundaries (reusing the same six selected trajectories; not 14 independent tests)."
    )
    lines += [
        "",
        "### Part 5: Post-Hoc Upper-Cutoff Sensitivity (`d_max = 4.15–4.50 Å`, Fixed Inner Boundary `4.15 Å` & Dual-O `[60°, 120°]`, `6,000` Frames/Variant)",
        "",
        "| Upper Cutoff `d_max` (Å) | `V70A` Hits (`Joint %`) | `DM` Hits (`Joint %`) | `WT` Hits (`Joint %`) | `V70A` Outer Share (`md1 / md2 / md3`) | `DM` Outer Share (`md1 / md2 / md3`) | `min(DM) − max(V70A)` (pp) |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for ur in oa_res["upper_cutoff_8"]:
        v_os = " / ".join(f"{x:.1f}%" for x in ur["v70a_outer_shares_pct"]) if ur["upper_A"] > 4.15 else "— (empty outer)"
        d_os = " / ".join(f"{x:.1f}%" for x in ur["dm_outer_shares_pct"]) if ur["upper_A"] > 4.15 else "— (empty outer)"
        gap_s = f"**`+{ur['min_dm_minus_max_v70a_pp']:.2f}`**" if ur["min_dm_minus_max_v70a_pp"] is not None else "—"
        lines.append(
            f"| `{ur['upper_A']:.2f}` | {ur['v70a_hits']} (`{ur['v70a_joint_pct']:.2f}%`) | "
            f"{ur['dm_hits']} (`{ur['dm_joint_pct']:.2f}%`) | {ur['wt_hits']} (`{ur['wt_joint_pct']:.2f}%`) | "
            f"{v_os} | {d_os} | {gap_s} |"
        )
    lines.append("")
    lines.append(
        "> Note: Post-hoc check reusing the same Group B trajectories (`6,000` frames per variant). Lowering `d_max` from `4.50` to `4.45 Å` removes `7` outermost `V70A` hits and `53` outermost `DM` hits (`4.38% → 4.27%` vs `4.22% → 3.33%`), showing that the near-equality of aggregate joint occupancies depends on the `4.50 Å` upper cutoff (extending post hoc to `4.55 Å` yields `273` [`4.55%`] vs `301` [`5.02%`], reversing in `1/9` leave-one-out pairs), whereas per-trajectory outer-shell hit shares (`(4.15, d_max]` divided by `≤ d_max` hits, algebraically equal to `1 − J(4.15)/J(d_max)`) remain non-overlapping across all `7` nonempty outer intervals (`4.20–4.50 Å`)."
    )

    lines += [
        "",
        "### Parts 6–11. Selected trajectories, weighting and sensitivity to the sampling scheme",
        "",
        "#### Part 6. Outer-shell orientation",
        "",
        "For the rotational reference, we fixed the CO₂ carbon and used a 2.40 Å heavy-atom exclusion distance. "
        "The outer shell spans 4.15 < d ≤ 4.50 Å. Part 10 reports the effect of the angular grid.",
        "",
        "#### Part 7. Encounter weights and shell means",
        "",
        *episode_influence(gb_npz),
        "",
        "At the 4.15 Å split, giving every aligned frame the inverse of its run's hit count before conditioning on shell "
        "gives inner fractions of 0.6100 in V70A and 0.1049 in DM. The inner and outer mean fields are +1.467 and −2.878 MV/cm in V70A "
        "and −1.282 and −1.462 MV/cm in DM. The composition term (+1.143) and the within-shell term (+0.073) sum to +1.216 MV/cm. "
        "These values describe this particular split. Distance alone does not specify substrate orientation or protein geometry.",
        "",
        "Averaging each run's shell mean with equal weight gives a different comparison. The inner and outer means are +1.000 and −2.258 MV/cm "
        "in V70A and −1.549 and −1.452 MV/cm in DM. This changes the outer-shell contrast from −1.416 to −0.805 MV/cm.",
        "",
        "#### Part 8. Effect of weighting on the protein field and sensitivity to trajectory omission",
        "",
        "After pooling trajectories, the frame mean minus the encounter mean is Cov(h, e)/mean(h), where h is the number of aligned frames "
        "and e is the mean field in a qualifying encounter. The covariance uses the number of qualifying encounters as the divisor. "
        "The differences are +3.046 MV/cm for V70A (17 encounters, mean h = 15.47) and −1.896 MV/cm for DM (117 encounters, mean h = 2.16). "
        "The pooled V70A minus DM contrast changes from +2.473 to −2.468 MV/cm. Weighting encounters by their numbers of proximal frames "
        "or by their complete spans gives +1.563 and +1.349 MV/cm, respectively.",
        "",
        "At 4.50 Å and a 0.5 ns gap, omitting one run of each variant yields nine overlapping comparisons. Equal encounter weights within runs "
        "lower the trajectory-balanced contrast in all nine (change −2.76 to −1.80 MV/cm). Five contrasts end below zero and one changes sign. "
        "With pooling, eight decrease, six end below zero and three change sign. The comparisons reuse the same six trajectories.",
        "",
        "The cutoff scan covers 17 upper distances from 4.20 to 5.00 Å in 0.05 Å steps and gaps of 0.1, 0.2, 0.5 and 1.0 ns. "
        "With all six trajectories, encounter weighting lowers the trajectory-balanced contrast in 68 of 68 settings and reverses its sign in 44. "
        "The pooled contrast changes sign in 59 settings. For the overlapping omission sets, the trajectory-balanced contrast decreases in 600 of "
        "612 comparisons. Omitting V70A run 1 and DM run 3 at 5.00 Å and 1.0 ns is one exception (+2.36 to +3.04 MV/cm).",
        "",
        "Removing encounters that touch either end of the trajectory at a 0.5 ns gap removes four V70A encounters (198 of 263 hits) and none "
        "for DM. The trajectory-balanced contrast then falls from −1.02 to −2.43 MV/cm and the pooled contrast from −1.28 to −3.01 MV/cm. "
        "With a 1.0 ns gap this exclusion leaves V70A run 3 without an eligible encounter.",
        "",
        "#### Part 9. Completed mutant trajectories by sampling scheme",
        "",
        "The historical campaign contains 16 complete 200 ns trajectories. Nine are the retained Group B mutant runs, "
        "including the two DM runs also present in Group A. The other seven are supplementary. "
        "The unmonitored column contains four distinct 200 ns trajectories from Group A. The shorter Group A runs are excluded from this comparison.",
        "",
        "| Variant | Historical hits / frames | Historical outer / hits | Unmonitored hits / frames | Combined hits / frames |",
        "|---|---:|---:|---:|---:|",
    ]
    cohort = historical_cohort(aud_v23["attempt_inventory"], aud_3u7q_u)
    lines.extend("| " + " | ".join(row) + " |" for row in cohort)
    lines += [
        "",
        "A dash indicates that the supplementary unmonitored set contains no such variant. The combined column is a descriptive sensitivity check. "
        "The two sampling schemes differ in monitoring and retention. Adding two zero-hit V70A runs lowers its overall occupancy below that of DM "
        "while leaving the outer-shell share among aligned frames unchanged. For H195Q, the additional unmonitored runs contribute 29 hits.",
        "",
        "Archived traces and 16-character coordinate hash prefixes link each selected mutant run to one of the first three eligible runs per variant "
        "when sorted by source modification time. File timestamps cannot establish when selection occurred. The DM run md3/attempt_002 exceeded "
        "9 Å and accounts for six hits, two in the outer shell. The other five DM runs yield 363/10,000 aligned frames, with 309/363 (85.12%) in the outer shell.",
        "",
        "#### Part 10. Rotational reference",
        "",
        "Changing the rotation grid from 576 to 2,304 orientations changes the outer-shell pass fraction by at most 0.32 percentage points "
        "at a 2.40 Å exclusion distance. With 2,000 Haar-distributed rotations the maximum difference is 1.39 percentage points. "
        "All tested frames remain eligible at 2.20, 2.40 and 2.60 Å.",
        "",
        "#### Part 11. Trajectories retained in the cavity",
        "",
        "The three additional qualifying runs (one V70A and two DM) alone give a trajectory-balanced field contrast of −1.87 MV/cm by frame and "
        "−0.77 MV/cm by encounter. The pooled contrasts are +1.55 and +1.13 MV/cm. The outer fraction in these runs is higher in DM by frame "
        "(77.27% vs 64.56%) but lower by encounter (81.19% vs 87.48%). The long V70A contact spanning frames 242–1,359 contributes 42 of 79 hits.",
        "",
        "In the expanded four-V70A, five-DM sample the trajectory-balanced contrast falls from +0.32 to −1.05 MV/cm and the pooled contrast "
        "from +2.35 to −1.22 MV/cm. Among 40 overlapping three-per-variant subsets, encounter weighting within each run lowers the contrast "
        "in 40, gives a negative final contrast in 29 and changes the sign in nine. With pooling, 16 subsets switch from positive to negative and one from negative "
        "to positive. These are sensitivity checks on shared data. The trajectory-balanced contrast decreases in 59 of 60 defined cutoff–gap combinations. "
        "Eight other combinations are undefined because DM md4 has no aligned frames at 4.20 or 4.25 Å.",
    ]

    lines += [
        "",
        "---",
        "",
        "## Table S5. Human AOX1 (300.0 K) Cofactor-Exclusion Sensitivity, Axis-Specific Guard-Clean Frame Counts & Temperature Scale (Solute +FES/FAD vs Strictly Protein-Only, ε_eff = 4)",
        "",
        "| System | Variant / Control Role | Primary Axis (Probe) | n_clean / N | ΔG_conf (300.0 / 310.15 K) | All-Clean Med (+Cof vs Prot) | Win Mid Med [Mean] (+Cof vs Prot) | Win CET Med [Mean] (+Cof vs Prot) | FES1339 / FES1340 Mean (d≤5Å) |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    probe_map_aox = {
        "hydride_H2_to_SO": "H2→SO (SO, B)",
        "c2_OR_to_C2": "OR→C2 (OR, A)",
        "alkyne_SO_to_CET": "SO→CET (mid)",
    }
    for sid, r in aud_aox.items():
        ax_name, ax = next(iter(r["axes"].items()))
        ac_w, ac_p = ax["with_cofactors_clean_eps4"]["median"], ax["protein_only_clean_eps4"]["median"]
        nc_cnt = ax["with_cofactors_clean_eps4"]["n"]
        nc_w = ax["with_cofactors_nac_eps4"]["median"] if ax.get("with_cofactors_nac_eps4") else None
        nc_wm = ax["with_cofactors_nac_eps4"]["mean"] if ax.get("with_cofactors_nac_eps4") else None
        nc_p = ax["protein_only_nac_eps4"]["median"] if ax.get("protein_only_nac_eps4") else None
        nc_pm = ax["protein_only_nac_eps4"]["mean"] if ax.get("protein_only_nac_eps4") else None
        nc_txt = f"{nc_w:+.2f} [{nc_wm:+.2f}] vs {nc_p:+.2f} [{nc_pm:+.2f}]" if (nc_w is not None and nc_p is not None) else "n.o."
        cet_ax = r["axes"].get("alkyne_probe_CET")
        cw = cet_ax["with_cofactors_nac_eps4"]["median"] if (cet_ax and cet_ax.get("with_cofactors_nac_eps4")) else None
        cwm = cet_ax["with_cofactors_nac_eps4"]["mean"] if (cet_ax and cet_ax.get("with_cofactors_nac_eps4")) else None
        cp = cet_ax["protein_only_nac_eps4"]["median"] if (cet_ax and cet_ax.get("protein_only_nac_eps4")) else None
        cpm = cet_ax["protein_only_nac_eps4"]["mean"] if (cet_ax and cet_ax.get("protein_only_nac_eps4")) else None
        cet_txt = f"{cw:+.2f} [{cwm:+.2f}] vs {cp:+.2f} [{cpm:+.2f}]" if (cw is not None and cp is not None) else "—"
        dg_txt = f"{r['dG_conf_300K_kcal']:.2f} / {r['dG_conf_310K_kcal']:.2f}" if r["dG_conf_300K_kcal"] is not None else "n.o."
        f1 = ax["cofactor_contribs_close_eps4"].get("FES1339")
        f2 = ax["cofactor_contribs_close_eps4"].get("FES1340")
        lines.append(
            f"| `{sid}` | {r['variant']} | `{probe_map_aox.get(ax_name, ax_name)}` | {nc_cnt}/{r['n_frames']} | {dg_txt} | {ac_w:+.2f} vs {ac_p:+.2f} | {nc_txt} | {cet_txt} | "
            f"{f'{f1:+.2f} / {f2:+.2f}' if (f1 is not None and f2 is not None) else '—'} |"
        )
    lines.append("")
    lines.append("> Note: `Win Mid` and `Win CET` report `Median [Mean]` over identical tail-in guard-clean window frames; `FES1339` and `FES1340` report arithmetic mean contributions over close frames (`d ≤ 5 Å`; on the exact `442, 2, 25` window frames, `FES1339` contributes `+1.40, +1.29, +1.70 MV/cm` at the midpoint). With cofactors included (`+Cof`), `ERL_tail − ETH_tail` medians shift from `+0.0377 MV/cm` at the midpoint (`+3.63 vs +3.60`) to `−1.0770 MV/cm` at `CET` (`+5.15 vs +6.22`), whereas the `ERL_tail − ETH_tail` differences in arithmetic means are negative at both probes (`−0.1578 MV/cm` at the midpoint and `−0.8996 MV/cm` at `CET`, while the individual ligand means are all positive: `+3.58 vs +3.74` and `+5.13 vs +6.03 MV/cm`).")
    for ligand in ("ERL", "ETH"):
        axes = aud_aox[f"AOX1_{ligand}_tail_md1"]["axes"]
        mid, end = (axes[key]["with_cofactors_nac_eps4"] for key in ("alkyne_SO_to_CET", "alkyne_probe_CET"))
        lines.extend(["", f"Across the {mid['n']} aligned {ligand} frames with cofactors included, the interquartile widths are "
                      f"{mid['iqr']:.2f} MV/cm at the midpoint and {end['iqr']:.2f} MV/cm at CET."])
    lines.extend(["", "Each ligand has one tail-in trajectory. These widths describe variation among frames within a trajectory."])
    lines += [
        "",
        "---",
        "",
        "## Table S6. SHA-256 Reproducibility & Provenance Manifest (34 Locally Verified Files + 6 Archived-Digest-Only Items)",
        "",
        f"- **Internal 17-System Config — Original Evaluation Receipt Digest (`benchmark_v1_1.toml`, archived digest only)**: `sha256={rec_v11['config_sha256']}`",
        f"- **Internal 17-System Config — Local Label-Revised (`configs/benchmark_v1_1.toml`, verified on disk)**: `sha256={sha256_file(ROOT / 'configs' / 'benchmark_v1_1.toml')}` *(diff limited strictly to renaming the primary channel of `AOX1_ETH_tail_md1` from `alkyne_inactivation` to `ethyl_tail_proximity_control`; `AOX1_ETH_md1` head-in retains the legacy secondary key `alkyne_inactivation` as an unused historical metadata label, and `medium`/`resistant` tags on lines 68/114/160 are unused historical metadata)*",
        f"- **IsPETase Boundary Config (`configs/benchmark_petase_v1.toml`, verified on disk)**: `sha256={rec_pet['config_sha256']}`",
        f"- **Unified `IsPETase` Ligand (`HMT.mol2`, cluster archived digest only)**: `sha256={pet_top['invariants']['HMT_mol2_sha256']}`",
        "- **Verified Local Rebuild Environment (clean out-of-tree copy tested)**: `Python 3.12.7`, `NumPy 2.0.2`, `SciPy 1.14.1`, `Matplotlib 3.9.3`, `Pillow 11.0.0`, `python-docx 1.2.0`",
        "",
        "| Relative Path / Artifact | Category & Availability | Size | SHA-256 Digest |",
        "|---|---|---:|---|",
        f"| `configs/benchmark_v1_1.toml` | Config (local, downloadable) | {(ROOT / 'configs' / 'benchmark_v1_1.toml').stat().st_size:,} B | `{sha256_file(ROOT / 'configs' / 'benchmark_v1_1.toml')}` |",
        f"| `configs/benchmark_petase_v1.toml` | Config (local, downloadable) | {(ROOT / 'configs' / 'benchmark_petase_v1.toml').stat().st_size:,} B | `{sha256_file(ROOT / 'configs' / 'benchmark_petase_v1.toml')}` |",
    ]
    for prefix, scope, rec in [("results/benchmark_v1_1", "Receipt output (local, downloadable)", rec_v11), ("results/external_petase_v1", "Receipt output (local, downloadable)", rec_pet)]:
        for a in rec["artifacts"]:
            rel_p = f"{prefix}/{a['path']}"
            lines.append(f"| `{rel_p}` | {scope} | {a['bytes']:,} B | `{a['sha256']}` |")
    historical = ROOT / "provenance" / "905e425" / "reproduce_all_audits.py"
    extra_files = [
        ("results/benchmark_v1_1/water_ablation_summary.json", "Archived audit receipt (local, downloadable)", V11_DIR / "water_ablation_summary.json"),
        ("results/benchmark_v1_1/ablation_summary.json", "Derived output (local, rebuildable)", V11_DIR / "ablation_summary.json"),
        ("results/external_petase_v1/external_petase_mechanistic_summary.json", "Archived audit receipt (local, downloadable)", PET_DIR / "external_petase_mechanistic_summary.json"),
        ("results/phase2_audits/audit_3u7q_sensitivity.json", "Archived audit receipt (local, downloadable)", P2_DIR / "audit_3u7q_sensitivity.json"),
        ("results/phase2_audits/audit_3u7q_unfilt_7853.json", "Archived audit receipt (local, downloadable)", P2_DIR / "audit_3u7q_unfilt_7853.json"),
        ("results/phase2_audits/audit_3u7q_retained_s1.json", "Archived audit receipt (local, downloadable)", P2_DIR / "audit_3u7q_retained_s1.json"),
        ("results/phase2_audits/audit_3u7q_neff_v2.json", "Versioned unified lag-(497,498) Neff receipt (local)", P2_DIR / "audit_3u7q_neff_v2.json"),
        ("results/phase2_audits/audit_aox1_cofactors.json", "Archived audit receipt (local, downloadable)", P2_DIR / "audit_aox1_cofactors.json"),
        ("results/phase2_audits/audit_pla2g15_2d.json", "Archived audit receipt (local, downloadable)", P2_DIR / "audit_pla2g15_2d.json"),
        ("results/phase2_audits/pla2g15_2d_dist_ang.npz", "Per-frame array input (local, downloadable)", P2_DIR / "pla2g15_2d_dist_ang.npz"),
        ("results/phase2_audits/3u7q_group_b_per_frame.npz", "Per-frame Group B dist/angles/E_prot (local, downloadable)", P2_DIR / "3u7q_group_b_per_frame.npz"),
        ("results/phase2_audits/3u7q_extra_noexit_per_frame.npz", "Per-frame extra 3 no-exit 200ns 3U7Q runs (local, downloadable)", P2_DIR / "3u7q_extra_noexit_per_frame.npz"),
        ("results/phase2_audits/outer_shell.csv", "Derived Group B outer-shell deviation summary (local, rebuildable)", P2_DIR / "outer_shell.csv"),
        ("results/phase2_audits/radial_bins.csv", "Derived Group B 7x0.05 A sub-bin summary (local, rebuildable)", P2_DIR / "radial_bins.csv"),
        ("results/phase2_audits/audit_petase_details.json", "Archived audit receipt (local, downloadable)", P2_DIR / "audit_petase_details.json"),
        ("results/phase2_audits/audit_round3_mechanistic.json", "Archived audit receipt (local, downloadable)", P2_DIR / "audit_round3_mechanistic.json"),
        ("results/phase2_audits/audit_v23_blind_review.json", "v23 rotational null, BB/SC, stage & attempt audit receipt (local)", P2_DIR / "audit_v23_blind_review.json"),
        ("dynenzy_core.py", "Source code (local, downloadable)", ROOT / "dynenzy_core.py"),
        ("dynenzy_amber.py", "Source code (local, downloadable)", ROOT / "dynenzy_amber.py"),
        ("water_shell_lef_ablation.py", "Source code (local, downloadable)", ROOT / "water_shell_lef_ablation.py"),
        ("run_phase2_audits.py", "Source code (local, downloadable)", ROOT / "run_phase2_audits.py"),
        ("run_v23_blind_review_audits.py", "v23 read-only post-processing audit script (local)", ROOT / "run_v23_blind_review_audits.py"),
        ("reproduce_all_audits.py", "Verification / rebuild script (local, downloadable)", historical if historical.is_file() else ROOT / "reproduce_all_audits.py"),
        ("scripts/export_group_b_per_frame_npz.py", "Group B solute & NPZ export script (local, downloadable)", ROOT / "scripts" / "export_group_b_per_frame_npz.py"),
        ("scripts/run_round3_audits.py", "Derived verification script (local, downloadable)", ROOT / "scripts" / "run_round3_audits.py"),
        ("scripts/orientation_audit.py", "Continuous angle & 0.05 A sub-bin script (local, downloadable)", ROOT / "scripts" / "orientation_audit.py"),
    ]
    for rel_p, scope, p in extra_files:
        if p.exists():
            lines.append(f"| `{rel_p}` | {scope} | {p.stat().st_size:,} B | `{sha256_file(p)}` |")
    for vname, vrec in pet_top["variants"].items():
        lines.append(f"| `{vname}_solv.prmtop` | Cluster topology (archived digest only) | {vrec['solv_atoms']:,} atoms | `{vrec['solv_prmtop_sha256']}` |")

    import argparse
    from scripts.encounter_tables import markdown
    parser = argparse.ArgumentParser()
    parser.add_argument("--diagnostics", type=pathlib.Path)
    args = parser.parse_args()
    lines.extend(markdown(ROOT, args.diagnostics))
    OUT_MD.parent.mkdir(parents=True, exist_ok=True)
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[OK] Compiled SI data tables to {OUT_MD}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
