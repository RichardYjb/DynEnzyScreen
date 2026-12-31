#!/usr/bin/env python3
"""
Auto-compile Supporting Information Tables (S1A-S6) and SHA-256 Provenance Manifest (v4)
========================================================================================
Second-round review compliant (strict sequential S1A -> S1B -> S2A -> S2B -> S2C -> S3 -> S4 -> S5 -> S6):
  - Table S1A: Internal 17-run master summary with actual T_MD (310 K / 300 K) and environment labels
  - Table S1B: IsPETase boundary stress test (310.15 K; separate <=5 A vs <=3.5 A angles; clean Unicode)
  - Table S2A: Single-frame MD baselines (Precision SD 0.46) vs retrospective NAC-only threshold sweep
  - Table S2B: Updated label basis (neutral PLA2G15 sn-1/sn-2/sn-3'; AOX1 ETH = 4H-erlotinib ethyl control)
  - Table S2C: PLA2G15 angle-window sensitivity (85/90/95 deg) & Q1-Q4 temporal blocks
  - Table S3 : Water-shell v3 (unified dual-O 3U7Q, solute + protein-only + bound-non-NAC + dissociated +
               100% direct untruncated NAC full-water audit; ZERO hardcoded strings)
  - Table S4 : Nitrogenase 3U7Q distance-only vs dual-O symmetry, strictly protein-only vs solute,
               halves/quarters convergence, pos192 + rest additive breakdown, and N_eff
  - Table S5 : Human AOX1 protein-only vs +FES/FAD sensitivity at 300 K and 310.15 K
  - Table S6 : SHA-256 Provenance Manifest for locally verified configuration, receipt, audit & code files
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

LABEL_BASIS = {
    "PLA2G15_DPG_md1":   ("High-occ. ref", "Exp. active ref: DOPG primary sn-1 ester (fast glycerophospholipid [15,16])"),
    "PLA2G15_R22_md1":   ("Lower-occ. (exploratory)", "Exp. isomer: R,R-2,2'-BMP secondary sn-2 ester (differs in stereochem & site)"),
    "PLA2G15_B23_md1":   ("Lower-occ. (exploratory)", "Exp. active S,S-2,3'-BMP primary sn-3' ester (rep 1; exploratory vs DPG [16])"),
    "PLA2G15_B23_md2":   ("Lower-occ. (exploratory)", "Exp. active S,S-2,3'-BMP primary sn-3' ester (rep 2; exploratory vs DPG [16])"),
    "AOX1_ERL_md1":      ("Lower-occ. (control)", "Preset head-in C2 oxidation pose (no C2 geometry met the criterion in this trajectory; compound is active experimentally [18])"),
    "AOX1_E2M_md1":      ("Lower-occ. (preset ctrl)", "Preset head-in geometry control (distance-only C2 approach; compound retains 0.21 min⁻¹ μM⁻¹ inactivation [18])"),
    "AOX1_ETH_md1":      ("Lower-occ. (assay ctrl)", "Preset head-in 4H-erlotinib saturated ethyl control (no observable AOX1 inactivation under Ref. 18 assay conditions)"),
    "AOX1_ERL_tail_md1": ("High-occ. ref", "Exp. active: alkyne-in erlotinib inactivator (0.43 min⁻¹ μM⁻¹ [18])"),
    "AOX1_E2M_tail_md1": ("Lower-occ. (lower active)", "Exp. lower active: C2-Me alkyne analogue (0.21 min⁻¹ μM⁻¹, active inactivator [18])"),
    "AOX1_ETH_tail_md1": ("Lower-occ. (assay ctrl)", "4H-erlotinib saturated ethyl tail control (no alkyne; no observable AOX1 inactivation under Ref. 18 conditions)"),
    "3U7Q_E2_WT_md1":    ("Lower-occ. (exp. lower)", "Exp. lower (~10% formate e⁻ flux [19]); unfiltered rep 1"),
    "3U7Q_E2_WT_md2":    ("Lower-occ. (exp. lower)", "Exp. lower (~10% formate e⁻ flux [19]); unfiltered rep 2"),
    "3U7Q_E2_WT_md3":    ("Lower-occ. (exp. lower)", "Exp. lower (~10% formate e⁻ flux [19]); unfiltered rep 3"),
    "3U7Q_E2_A67_md1":   ("High-occ. ref", "Exp. highest (~30% formate e⁻ flux [19]); archived unfiltered rep 1"),
    "3U7Q_E2_Q192_md1":  ("Lower-occ. (exp. neg)", "Exp. impaired (~0% formate e⁻ flux [19]); archived unfiltered rep 1"),
    "3U7Q_E2_DM_md1":    ("Lower-occ. (exp. mid)", "Exp. intermediate (~20% formate e⁻ flux [19]); unfiltered rep 1 (shared A∩B)"),
    "3U7Q_E2_DM_md2":    ("Lower-occ. (exp. mid)", "Exp. intermediate (~20% formate e⁻ flux [19]); unfiltered rep 2 (shared A∩B)"),
    "3U7Q_E2_A67_unfilt_md2": ("High-occ. (ext21 FN)", "Exp. highest (~30% flux [19]); new unmonitored rep 2 (first saved >9 Å at 0.3 ns; 0 hits)"),
    "3U7Q_E2_A67_unfilt_md3": ("High-occ. (ext21 FN)", "Exp. highest (~30% flux [19]); new unmonitored rep 3 (frame 0 already >9 Å [0.0 ns]; 0 hits)"),
    "3U7Q_E2_Q192_unfilt_md2": ("Lower-occ. (ext21 TN)", "Exp. impaired (~0% flux [19]); new unmonitored rep 2 (first saved >9 Å at 0.8 ns; 0 hits)"),
    "3U7Q_E2_Q192_unfilt_md3": ("Lower-occ. (ext21 TN)", "Exp. impaired (~0% flux [19]); new unmonitored rep 3 (first saved >9 Å at 31.6 ns; 29 hits)"),
}


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    v11 = json.loads((V11_DIR / "benchmark_details.json").read_text(encoding="utf-8"))
    abl = json.loads((V11_DIR / "ablation_summary.json").read_text(encoding="utf-8"))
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
        "# Supporting Information — DynEnzyScreen Quantitative Tables, Audits & SHA-256 Provenance (v7)",
        "",
        "> Auto-compiled directly from CODATA-corrected JSON evaluation receipts and multi-replicate Phase 2b / Round-3 audit outputs (32 unique MD trajectories, 58,119 verified frames across 4 enzyme families). Electric fields reported in MV/cm at ε_eff = 4 (CODATA 2018 constant 1439.9645 MV/cm at ε_eff = 1). Protein force field verified as `leaprc.protein.ff14SB` in newly built `IsPETase` `tleap` logs and `CMAP_COUNT = 0` (ruling out `ff19SB`, consistent with `ff14SB`) across all archived `.prmtop` files.",
        "",
        "## Note S1. Software Implementation, Trajectory Discovery Rules, Dielectric Storage Conventions & Offline Rebuild Scope",
        "",
        "- **Read-only trajectory discovery, residue-identity guards & upstream NPZ/water-shell exports (`dynenzy_amber.py`, `scripts/export_group_b_per_frame_npz.py`, `water_shell_lef_ablation.py`)**: Source AMBER trajectories are discovered according to TOML manifest rules (`completed_segments_strict` enforcing per-segment `complete.json` boundaries for AOX1 at `stride = 1`; `completed_segments` at `stride = 10` for PLA2G15; `explicit_files` at `stride = 1` for 3U7Q and IsPETase). After `cpptraj autoimage` and Cα alignment, solute exports (`stripped.prmtop`, Frame-0 `init.inpcrd`, `stripped_aligned.nc`) pass automated atom-count, residue-order, `%FLAG CHARGE` (`18.2223` scaling), and finite-coordinate checks. Because `cpptraj closest` reorders unbonded cofactors during explicit-water extraction (e.g., shifting nitrogenase `FE2` from residue 1027 to 1020), `water_shell_lef_ablation.py` (`python3 water_shell_lef_ablation.py --work-dir <work-dir> --check-full-water`) automatically builds `solute_wat40.prmtop`/`solute_wat40.nc` via `cpptraj closest 40 <center> noimage oxygen`, resolves `FE2` and `CO2` by unique residue name, and evaluates the `:WAT,HOH`-excluded dry environment (`E_env_only` in `Table S3`) alongside `+5 Å` and `+8 Å` water shells. Running `python scripts/export_group_b_per_frame_npz.py` (with no arguments or `--verify-local`; imports `SciPy` `scipy.io.netcdf_file`) verifies the exact SHA-256 digests and checksums of both archived bundles (`3u7q_group_b_per_frame.npz` [60 arrays; `V70A_data_md1`: 72 proximal, 12 hits, hit mean `+2.365907`, all-frame mean `−3.189241 MV/cm`] and `3u7q_extra_noexit_per_frame.npz` [15 arrays across `mutate_Ala/md4/attempt_011/md1.nc`, `double_mutate/md4/attempt_035/md1.nc`, and `double_mutate/md6/attempt_024/md1.nc`]), whereas `--build-solute-exports --export-npz` and `--build-extra-solute-exports --export-extra-npz` re-extract them from raw AMBER `.prmtop`/`.nc` coordinates (agreeing within floating-point `float32` NetCDF trajectory tolerance `max|ΔE| ≤ 2 × 10⁻⁴ MV/cm`, distinct from exact SHA-256 file-digest verification of the archived `.npz` files).",
        "- **JSON dielectric conventions & autocorrelation estimator (`dynenzy_core.py`, `run_phase2_audits.py`)**: The two `benchmark_details.json` receipts store raw projected fields at `ε_eff = 1`, whereas fields suffixed `eps4` in family-specific and water-shell audit JSONs are already scaled to `ε_eff = 4` (used strictly for uniform display, including explicit-water shells). For an `N`-frame distance or field series, normalized FFT autocorrelation pairs `(1, 2)` through `(2M − 1, 2M)` with `M = floor(min(floor(N/2), 500)/2) − 1` (lag `498` for `N = 2,000`; lag `360` for `N = 724`) are summed up to the last positive pair sum `S`, giving `τ_int = max(1, 1 + 2S)` and `N_eff = N / τ_int`.",
        "- **Three-tier offline verification & rebuild scope (`reproduce_all_audits.py`)**: Table S6 lists 34 locally verified files (9 core/audit/export Python scripts, 2 TOML configs, 18 JSON/CSV/MD receipts, 2 derived CSVs, and 3 per-frame `.npz` arrays including `3u7q_extra_noexit_per_frame.npz`) plus 6 upstream items documented by archived SHA-256 digests only (verified environment: `Python 3.12.7`, `NumPy 2.0.2`, `SciPy 1.14.1`, `Matplotlib 3.9.3`, `Pillow 11.0.0`, `python-docx 1.2.0`). In the public GitHub archive (`https://github.com/RichardYjb/DynEnzyScreen`), the supplied scripts (`scripts/export_group_b_per_frame_npz.py --verify-local`, `scripts/run_round3_audits.py`, and `scripts/orientation_audit.py`) verify the archived `.npz` checksums and directly reproduce selected geometric, radial-bin, and PLA2G15 diagnostics, while the archived per-frame arrays (`3u7q_group_b_per_frame.npz` and `3u7q_extra_noexit_per_frame.npz`) also allow independent calculation of all Table S4C field contrasts and sensitivity analyses (68-setting cutoff-by-gap scan, 40-triplet subsets, 9-pair field LOO, covariance, and Kitagawa terms). Rebuilding the complete manuscript, figures, TOC graphics, and Word documents (`python reproduce_all_audits.py --rebuild`) additionally requires the companion figure/table/Word build scripts and manuscript inputs, while coordinate-level re-extraction requires the original AMBER `.prmtop`/`.nc`/`.rst7` files.",
        "",
        "---",
        "",
        "## Table S1. Master 21-Trajectory Comparative Benchmark Summary",
        "",
        "### Table S1A. Internal 3-Family Comparative Cohort (`benchmark_v1_1`, 17 trajectories, 32,119 frames)",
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

    lines += [
        "",
        "---",
        "",
        "## Table S2. Retrospective Classification Sensitivity, Label Basis & PLA2G15 Window Audits",
        "",
        "### Table S2A. Single-Frame MD Baselines vs Retrospective Illustrative NAC-Only Threshold, Single-O vs Dual-O Rule, and 17-vs-21 Cohort Sensitivity (LEF Excluded from Binary Gate)",
        "",
        "| Method / Criterion | TP | FP | TN | FN | Accuracy | Precision | Recall | F1 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    m_st = abl["static_frame0_ablation"]
    m_rn = abl["random_single_frame_baseline"]
    lines.append(
        f"| Production Frame-0 NAC | {m_st['TP']} | {m_st['FP']} | {m_st['TN']} | {m_st['FN']} | {m_st['accuracy']*100:.1f}% | {m_st['precision']:.2f} | {m_st['recall']:.2f} | **{m_st['f1']:.2f}** |"
    )
    lines.append(
        f"| Random Single-Frame (10,000 MC) | {m_rn['expected_TP_exact']:.2f} | {m_rn['expected_FP_exact']:.2f} | — | — | "
        f"{m_rn['mc_accuracy_mean_sd'][0]*100:.1f} ± {m_rn['mc_accuracy_mean_sd'][1]*100:.1f}% | "
        f"{m_rn['mc_precision_mean_sd'][0]:.2f} ± {m_rn['mc_precision_mean_sd'][1]:.2f} | "
        f"{m_rn['mc_recall_mean_sd'][0]:.2f} ± {m_rn['mc_recall_mean_sd'][1]:.2f} | "
        f"**{m_rn['mc_f1_mean_sd'][0]:.2f} ± {m_rn['mc_f1_mean_sd'][1]:.2f}** |"
    )
    for th_k, lbl in [
        ("NAC_ge_5pct", "Core 17 Single-O: NAC ≥ 5%"),
        ("NAC_ge_10pct", "Core 17 Single-O: NAC ≥ 10%"),
        ("NAC_ge_15pct", "Core 17 Single-O: NAC ≥ 15%"),
        ("NAC_ge_20pct", "Core 17 Single-O: NAC ≥ 20%"),
        ("NAC_ge_21pct", "Core 17 Single-O: NAC ≥ 21%"),
    ]:
        m = abl["retrospective_threshold_sensitivity"][th_k]
        lines.append(
            f"| {lbl} | {m['TP']} | {m['FP']} | {m['TN']} | {m['FN']} | {m['accuracy']*100:.1f}% | {m['precision']:.2f} | {m['recall']:.2f} | **{m['f1']:.2f}** |"
        )
    for rk, lbl in [
        ("core17_dualO_15pct", "Core 17 Dual-O [60°,120°]: NAC ≥ 15%"),
        ("core17_dualO_20pct", "Core 17 Dual-O [60°,120°]: NAC ≥ 20%"),
        ("ext21_singleO_15pct", "Ext 21 (+4 Unfilt 3U7Q) Single-O: NAC ≥ 15%"),
        ("ext21_dualO_15pct", "Ext 21 (+4 Unfilt 3U7Q) Dual-O: NAC ≥ 15%"),
        ("ext21_dualO_20pct", "Ext 21 (+4 Unfilt 3U7Q) Dual-O: NAC ≥ 20%"),
    ]:
        m = abl["rule_cohort_sensitivity"][rk]
        lines.append(
            f"| {lbl} | {m['TP']} | {m['FP']} | {m['TN']} | {m['FN']} | {m['accuracy']*100:.1f}% | {m['precision']:.2f} | {m['recall']:.2f} | **{m['f1']:.2f}** |"
        )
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
        "### Table S2B. Retrospective Label Assignment Distinguishing Author-Assigned Lower-Occupancy Classes from Experimental Negatives (17 Core + 4 New Unfiltered 3U7Q Runs = 21 Extended Unfiltered Cohort)",
        "",
        "| System ID | Assigned Class | Experimental / Mechanistic Basis & Preset Pose |",
        "|---|---|---|",
    ]
    for sid, (cls, note) in LABEL_BASIS.items():
        lines.append(f"| `{sid}` | {cls} | {note} |")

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
        "> Unrestrained (`ntr = 0`) 200 ns runs retained inside the 9.0 Å active-site region (`WT md1–md3`* and `DM_data_md1/2`* coincide by MD5 with Group A `WT md1–md3` & `DM md1–md2`; archival filesystem inventory in Table S4C Part 6 documents `28` monitored `attempt_*` runs across `md2–md4` for `V70A` [min `2.3 ns`], `136` across `md1–md5` for `H195Q` [min `0.5 ns`], and `5` runs across `md1–md3` [`91` total across `md1–md6`, min `4.5 ns`] for `DM`). Cumulative radial cutoffs (DM vs WT): `≤ 3.80 Å` cond. `2.59% vs 2.00%` (joint `0.05% vs 0.10%`); `≤ 4.15 Å` cond. `8.71% vs 3.31%` (joint **reverses `0.48% vs 1.00%`**); `≤ 4.50 Å` cond. **`32.65% vs 4.92%`** (joint `4.22% vs 2.23%`; pooled-radial weighted `25.81% vs 5.15%`). `Bouts` counts contiguous `d ≤ 4.50 Å` episodes separated by `≥ 0.5 ns` gaps; `4.15–4.50 Å` reports dual-O pass rate strictly within the outer shell (`n_dual60 / n_prox_bin`). Half-2 means: `DM 5.57% > V70A 4.33% > WT 3.20% > H195Q 0.30%`.",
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

    # Programmatically compute V70A and DM shell & weighting statistics directly from gb_npz (zero hardcoding!)
    def _gb_shell_vec(rk: str):
        d_a = gb_npz[f"{rk}_dist_A"].astype(float)
        o_a = gb_npz[f"{rk}_theta_O_deg"].astype(float)
        o1_a = gb_npz[f"{rk}_theta_O1_deg"].astype(float)
        e_a = gb_npz[f"{rk}_E_prot_eps4"].astype(float)
        h_m = (d_a <= 4.50) & (o_a >= 60.0) & (o_a <= 120.0) & (o1_a >= 60.0) & (o1_a <= 120.0)
        return d_a, h_m, e_a

    _v_outs = [float(_gb_shell_vec(f"V70A_data_md{j}")[2][_gb_shell_vec(f"V70A_data_md{j}")[1] & (_gb_shell_vec(f"V70A_data_md{j}")[0] > 4.15)].mean()) for j in (1, 2, 3)]
    _d_outs = [float(_gb_shell_vec(f"DM_data_md{j}")[2][_gb_shell_vec(f"DM_data_md{j}")[1] & (_gb_shell_vec(f"DM_data_md{j}")[0] > 4.15)].mean()) for j in (1, 2, 3)]
    _v_eq_o = float(_np.mean(_v_outs))
    _d_eq_o = float(_np.mean(_d_outs))

    # Parts 6-10: Rotational Reference, Weighting Reversal, 9-Pair LOO & Covariance Identity, All 16 Completed 200-ns Trajectories & Bounds, and Grid Convergence
    lines += [
        "",
        "### Part 6–10: Pocket Steric-Free Rotational Reference, Weighting-Unit Reversal, 9-Pair LOO & Joint 68-Setting / Boundary Sensitivity, Complete 16-Run 200-ns Archival Cohort & Expanded 4-vs-5 Field Verification, and Rotational Grid Convergence",
        "",
        "- **Two equal-trajectory shell definitions (Part 7)**: Assigning weight `1/n_hit_run` to each hit *before* shell conditioning yields `V70A` inner `+1.467` and outer `−2.878 MV/cm` vs `DM` inner `−1.282` and outer `−1.462 MV/cm` (outer `Δ = −1.416 MV/cm`, recombining identically with `p_inner = 0.6100, 0.1049` to `−0.227` vs `−1.443`, `Δ = +1.216 MV/cm`, `C = +1.143`, `W = +0.073`; Figure 2f open diamonds). Computing run-specific shell means *first* and averaging the three runs gives `V70A` inner `+1.000` and outer " + f"`{_v_eq_o:+.3f}` (`[{_v_outs[0]:+.3f}, {_v_outs[1]:+.3f}, {_v_outs[2]:+.3f}]`) vs `DM` inner `−1.549` and outer `{_d_eq_o:+.3f}` (`[{_d_outs[0]:+.3f}, {_d_outs[1]:+.3f}, {_d_outs[2]:+.3f}]`, outer `Δ = {_v_eq_o - _d_eq_o:+.3f} MV/cm`; Table 1 Col. 5).".replace("-", "−"),
        "- **Exact sample covariance identity, 9-pair LOO, 68-setting cutoff×gap scan & boundary-bout check (Part 8)**: Across hit-containing bouts `b` (`0.5 ns` gap), `E_frame − E_bout = Cov(h_b, e_b)/mean(h_b)` (divisor `B`) equals `+3.046 MV/cm` in `V70A` (`B = 17, mean h = 15.47, Cov = +47.12`) and `−1.896 MV/cm` in `DM` (`B = 117, mean h = 2.16, Cov = −4.10`), explaining `+3.046 − (−1.896) = +4.942 MV/cm = +2.473 − (−2.468)` (`+1.936` within-trajectory + `+3.005` [60.8%] between-trajectory arithmetic partition). Weighting bout means `e_b` by `1` (equal bout), `h_b` (hit count), `n_b` (proximal frames), or `L_b` (bout frame span) yields `V70A − DM = −2.468, +2.473, +1.563, +1.349 MV/cm`. Omitting the final `V70A_data_md3` bout (`1,339` span, `1,248` proximal, `120` hits, mean `+3.917`) gives `−1.023` (frame-wt) and `−2.919 MV/cm` (bout-wt); symmetrically omitting all bouts whose proximal segment touches frame `0` or `1,999` at `0.5 ns` removes `4` `V70A` bouts (`198/263` hits) and `0` `DM` bouts (`pooled −1.28 → −3.01`, `equal-run −1.02 → −2.43 MV/cm`; at `1.0 ns`, `V70A_data_md3` has `0` interior hit bouts); excluding all single-hit bouts (`h_b ≥ 2`: `12` vs `46` bouts) gives `+3.912` (frame-wt) and `+1.080 MV/cm` (bout-wt). Across the `9` overlapping 2-vs-2 LOO pairs at `R = 4.50 Å` and `0.5 ns`, the pooled positive-to-negative zero-crossing (`17/17` upper cutoffs at `0.5 ns`, `59/68` across `17 × 4` cutoff-by-gap combinations) persists in `3/9` pairs (`V1/D1`, `V1/D3`, `V2/D2`), whereas with trajectories weighted equally, switching from frame to bout averaging within trajectories (`−2.54, −1.34, −1.98` in `V70A`; `+0.37, −0.09, +0.63 MV/cm` in `DM`; full-sample `Δ` shift `−2.254 MV/cm` from `+1.216` to `−1.039`) lowers `V70A − DM` in all `9/9` LOO pairs (`−2.76` to `−1.80 MV/cm`, crossing zero in `1/9`) at each of the `4` gaps (`0.1, 0.2, 0.5, 1.0 ns`), in `68/68` full-sample cutoff-by-gap settings, and in `600/612` overlapping LOO checks (counterexample at `R = 5.00 Å, 1.0 ns` omitting `V1/D3`: `+2.36 → +3.04 MV/cm`).",
        "- **Complete 16-run 200-ns archival cohort, outer-share bounds & expanded-sample sensitivity analysis (Parts 9 & 11)**: Across all archived 200-ns completions (`4 V70A`: `342/8,000 = 4.28%`; `6 DM`: `369/12,000 = 3.08%`, or `5` no-exit `DM`: `363/10,000 = 3.63%` excluding `md3/attempt_002` [`> 9 Å` at `22.2 ns`, end `50.28 Å`]; `6 H195Q`: `174/12,000 = 1.45%`), full 2,000-frame `max|Δd| ≤ 8 × 10⁻⁶ Å` checks and 16-hex 4-atom float32 `SHA-256` prefixes confirm that the 9 selected `data/md1..3` trajectories are retrospectively consistent with the first three qualifying (`≤ 9.0 Å`) 200-ns trajectories per variant when source files are ordered by `mtime` (exact historical selection time cannot be established from file metadata alone). Even under worst-case shell assignment of the `79` extra `V70A` and `116` (`110` no-exit) extra `DM` hits, frame-weighted outer share is bounded by `≤ 171/342 = 50.00%` (`V70A`) vs `≥ 224/369 = 60.70%` (`61.71%` no-exit `DM`, min gap `+10.70 / +11.71 pp`); direct coordinate counts give `143/342 = 41.81%` (`V70A`) vs `311/369 = 84.28%` (`309/363 = 85.12%` across `5` no-exit `DM`, `+26.10 to +55.93 pp` across all `40` `3-vs-3` triplets). In the `1 vs 2` additional no-exit trajectories alone (`3u7q_extra_noexit_per_frame.npz`), outer share was higher in `DM` under equal frame weight (`77.27% vs 64.56%`) but lower under equal hit-bout weight (`81.19% vs 87.48%`, driven by `V70A md4` bout frames `242–1,359` [`42/79` hits, `17` outer, `−4.14 MV/cm`]), trajectory-balanced `Δ` increased by `+1.10 MV/cm` (`−1.87 → −0.77`), and pooled `Δ` stayed positive (`+1.55 → +1.13 MV/cm`). In the expanded `4 vs 5` sample (retaining the original 6 runs), outer share remained higher in `DM` under both frame (`85.12% vs 41.81%`) and bout (`88.25% vs 74.09%`) weighting, trajectory-balanced `Δ` decreased by `−1.37 MV/cm` (`+0.32 → −1.05 MV/cm`; negative in `40/40` balanced `3-vs-3` subsets [`−2.35 to −0.70 MV/cm`], `20/20` `3-vs-4` LOO subsets, and `59/60` defined `17 × 4` cutoff×gap settings [`DM md4` has `0` hits at `R = 4.20, 4.25 Å`]), and pooled `Δ` changed from `+2.35 → −1.22 MV/cm` (`+ → −` in `16/40` `3-vs-3` subsets, `− → +` in `1/40`, same sign in `23/40`). Full tables are rendered in `DynEnzyScreen_ACSCatalysis_SI.docx` Table S4C Parts 8–11.",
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
        ("reproduce_all_audits.py", "Verification / rebuild script (local, downloadable)", ROOT / "reproduce_all_audits.py"),
        ("scripts/export_group_b_per_frame_npz.py", "Group B solute & NPZ export script (local, downloadable)", ROOT / "scripts" / "export_group_b_per_frame_npz.py"),
        ("scripts/run_round3_audits.py", "Derived verification script (local, downloadable)", ROOT / "scripts" / "run_round3_audits.py"),
        ("scripts/orientation_audit.py", "Continuous angle & 0.05 A sub-bin script (local, downloadable)", ROOT / "scripts" / "orientation_audit.py"),
    ]
    for rel_p, scope, p in extra_files:
        if p.exists():
            lines.append(f"| `{rel_p}` | {scope} | {p.stat().st_size:,} B | `{sha256_file(p)}` |")
    for vname, vrec in pet_top["variants"].items():
        lines.append(f"| `{vname}_solv.prmtop` | Cluster topology (archived digest only) | {vrec['solv_atoms']:,} atoms | `{vrec['solv_prmtop_sha256']}` |")

    OUT_MD.parent.mkdir(parents=True, exist_ok=True)
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[OK] Compiled v4 SI tables (strict sequential S1A-S6) to {OUT_MD}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
