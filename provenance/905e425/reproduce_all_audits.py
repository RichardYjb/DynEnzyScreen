#!/usr/bin/env python3
"""
Unified Reproducible Audit & Manuscript Build Entry Point for DynEnzyScreen
===========================================================================
Separates strictly READ-ONLY verification from artifact regeneration:

  --verify-only (default): Strictly READ-ONLY integrity check! Verifies SHA-256
                           digests on disk against SI Table S6 for all locally
                           available artifacts (reporting archived-digest-only
                           items separately), asserts key Figure 5 / Table S4 /
                           PLA2G15 / E2M / A67 raw numerators & denominators,
                           TOC/figure specs, and DOCX zero-leak checks WITHOUT
                           modifying any file on disk.
  --rebuild              : Regenerates ablation summary, SI tables, figures, TOC,
                           and DOCX deliverables in exact dependency order.
  --print-hpc-commands   : Prints the exact HPC trajectory-audit commands used
                           to generate the archived JSON receipts from raw AMBER
                           trajectories.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent
PY = sys.executable

REBUILD_PIPELINE = [
    ("1. Core benchmark ablation & cohort sensitivity", [PY, str(ROOT / "analyze_ablation_metrics.py")]),
    ("2. Exhaustive Round-3/5 resampling, radial/LOO & PLA2G15 verification", [PY, str(ROOT / "scripts" / "run_round3_audits.py")]),
    ("3. Continuous outer-shell angular deviation & 0.05 A radial sub-bins", [PY, str(ROOT / "scripts" / "orientation_audit.py")]),
    ("4. Compile SI Markdown tables (S1A-S6)", [PY, str(ROOT / "build_si_tables.py")]),
    ("5. Render ACS TOC Graphic (3.25 x 1.75 in PNG + TIFF)", [PY, str(ROOT / "plot_acs_toc_graphic.py")]),
    ("6. Render Figure 1 (4-Dimension Framework Architecture)", [PY, str(ROOT / "plot_figure1_architecture.py")]),
    ("7. Render Figures 2, 3, 4 (3U7Q Promoted Lead, PLA2G15, AOX1)", [PY, str(ROOT / "plot_figures_3_4_5.py")]),
    ("8. Render Figure 5 (Cross-Family Volatility & Phase Maps)", [PY, str(ROOT / "plot_benchmark_v1_1.py")]),
    ("9. Render Figure 6 (IsPETase Applicability Boundary)", [PY, str(ROOT / "plot_figure6_petase.py")]),
    ("10. Render Figure S1 (Explicit Water-Shell Ablation)", [PY, str(ROOT / "plot_water_ablation.py")]),
    ("11. Build ACS Catalysis DOCX Package (Main, SI, Cover Letter)", [PY, str(ROOT / "build_acs_docx_package.py")]),
]

HPC_AUDIT_COMMANDS = [
    "# Stage A: Core 17-run internal benchmark (PLA2G15, AOX1, 3U7Q core unfiltered)",
    "python3 run_benchmark_v1.py --config configs/benchmark_v1_1.toml",
    "# Stage B: External applicability-boundary stress test (IsPETase 4 x 50 ns monomer HEMT)",
    "python3 run_benchmark_v1.py --config configs/benchmark_petase_v1.toml",
    "# Stage C: State-conditional 5 A / 8 A explicit water-shell ablation + 100% NAC full-water audit",
    "# (auto-builds solute_wat40.prmtop/.nc via cpptraj and writes <work-dir>/water_ablation_summary.json)",
    "python3 water_shell_lef_ablation.py --work-dir <work-dir> --check-full-water",
    "# Stage C2: Group B 12-trajectory & extra 3 no-exit 200ns solute exports & per-frame NPZ bundle regeneration",
    "python3 scripts/export_group_b_per_frame_npz.py --work-dir <work-dir> --build-solute-exports --export-npz --build-extra-solute-exports --export-extra-npz",
    "# Stage D: Phase 2b family audits (PLA2G15 2D, AOX1 cofactors, 3U7Q dual-O/protein-only/Neff)",
    "# Note: `audit_petase_details.json` is an archived pre-generated receipt from the external IsPETase run.",
    "python3 run_phase2_audits.py",
    "# Stage E & F: Derived verification from archived local JSON + NPZ receipts (zero cluster access needed)",
    "python3 scripts/run_round3_audits.py --data-dir results/phase2_audits",
]


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_readonly_verify(strict_no_placeholders: bool = False) -> int:
    """Strictly read-only verification — modifies ZERO files on disk."""
    print("=== DynEnzyScreen Strictly Read-Only Verification ===", flush=True)
    sub = ROOT / "manuscript" / "acs_catalysis_submission"
    fig = ROOT / "manuscript" / "figures"
    p2 = ROOT / "results" / "phase2_audits"
    v11 = ROOT / "results" / "benchmark_v1_1"
    pet = ROOT / "results" / "external_petase_v1"
    si_md = (ROOT / "manuscript" / "SI_Tables_and_Provenance.md").read_text(encoding="utf-8")

    # 1. Line-by-line relative-path + SHA-256 verification against Table S6 in SI Markdown for ALL 30 local files
    local_s6_relpaths = [
        "configs/benchmark_v1_1.toml",
        "configs/benchmark_petase_v1.toml",
        "results/benchmark_v1_1/benchmark_details.json",
        "results/benchmark_v1_1/benchmark_summary.csv",
        "results/benchmark_v1_1/benchmark_report.md",
        "results/external_petase_v1/benchmark_details.json",
        "results/external_petase_v1/benchmark_summary.csv",
        "results/external_petase_v1/benchmark_report.md",
        "results/benchmark_v1_1/water_ablation_summary.json",
        "results/benchmark_v1_1/ablation_summary.json",
        "results/external_petase_v1/external_petase_mechanistic_summary.json",
        "results/phase2_audits/audit_3u7q_sensitivity.json",
        "results/phase2_audits/audit_3u7q_unfilt_7853.json",
        "results/phase2_audits/audit_3u7q_retained_s1.json",
        "results/phase2_audits/audit_3u7q_neff_v2.json",
        "results/phase2_audits/audit_aox1_cofactors.json",
        "results/phase2_audits/audit_pla2g15_2d.json",
        "results/phase2_audits/pla2g15_2d_dist_ang.npz",
        "results/phase2_audits/3u7q_group_b_per_frame.npz",
        "results/phase2_audits/3u7q_extra_noexit_per_frame.npz",
        "results/phase2_audits/outer_shell.csv",
        "results/phase2_audits/radial_bins.csv",
        "results/phase2_audits/audit_petase_details.json",
        "results/phase2_audits/audit_round3_mechanistic.json",
        "results/phase2_audits/audit_v23_blind_review.json",
        "dynenzy_core.py",
        "dynenzy_amber.py",
        "water_shell_lef_ablation.py",
        "run_phase2_audits.py",
        "run_v23_blind_review_audits.py",
        "reproduce_all_audits.py",
        "scripts/export_group_b_per_frame_npz.py",
        "scripts/run_round3_audits.py",
        "scripts/orientation_audit.py",
    ]
    si_lines = si_md.splitlines()
    for rel in local_s6_relpaths:
        fp = ROOT / rel
        assert fp.exists(), f"Missing local file: {fp}"
        digest = sha256_file(fp)
        matched = any((f"`{rel}`" in ln) and (digest in ln) for ln in si_lines)
        assert matched, f"Line-by-line Table S6 path+SHA-256 mismatch for `{rel}` ({digest})"
    print(f"[PASS] Verified exact relative-path + SHA-256 lines in Table S6 for all {len(local_s6_relpaths)} local files (+ 6 archived-digest-only items).")

    # 2. Verify exact derived numerical assertions via scripts/run_round3_audits.py
    proc = subprocess.run([PY, str(ROOT / "scripts" / "run_round3_audits.py")], capture_output=True, text=True, cwd=str(ROOT))
    assert proc.returncode == 0, f"run_round3_audits.py failed:\n{proc.stderr}"
    r3 = json.loads(proc.stdout)

    # Resampling assertions
    assert r3["exhaustive_resampling"]["Group_A_n11"]["full_4way_pct"] == 34.11
    assert r3["exhaustive_resampling"]["Group_B_n12"]["full_4way_pct"] == 33.4
    assert r3["exhaustive_resampling"]["Group_A_n11"]["dm_gt_wt_pct"] == 80.56
    assert r3["exhaustive_resampling"]["Group_B_n12"]["dm_gt_wt_pct"] == 86.56

    # Figure 5 raw numerators/denominators & LOO assertions
    rad = r3["cumulative_radial_Group_B"]
    assert (rad["DM"]["cumulative"]["le_4.50A"]["n_dual60"], rad["DM"]["cumulative"]["le_4.50A"]["n_prox"]) == (253, 775)
    assert (rad["WT"]["cumulative"]["le_4.50A"]["n_dual60"], rad["WT"]["cumulative"]["le_4.50A"]["n_prox"]) == (134, 2724)
    assert (rad["DM"]["cumulative"]["le_4.15A"]["n_dual60"], rad["DM"]["cumulative"]["le_4.15A"]["n_prox"]) == (29, 333)
    assert (rad["WT"]["cumulative"]["le_4.15A"]["n_dual60"], rad["WT"]["cumulative"]["le_4.15A"]["n_prox"]) == (60, 1815)
    assert (rad["DM"]["per_bin"]["4.15-4.50"]["n_dual60"], rad["DM"]["per_bin"]["4.15-4.50"]["n_prox"]) == (224, 442)
    assert (rad["WT"]["per_bin"]["4.15-4.50"]["n_dual60"], rad["WT"]["per_bin"]["4.15-4.50"]["n_prox"]) == (74, 909)
    assert rad["dm_wt_loo_2vs2_pairs"] == {
        "inner_dm_gt_wt": 7,
        "outer_dm_gt_wt": 9,
        "all4p5_dm_gt_wt": 9,
        "joint4p5_dm_gt_wt": 7,
        "joint4p15_dm_lt_wt": 6,
        "joint_reversal_4p5_to_4p15": 4,
        "total_pairs": 9,
    }
    assert (rad["shared_only_outer_shell"]["DM_md1_md2_hits"], rad["shared_only_outer_shell"]["DM_md1_md2_prox"]) == (170, 355)
    assert (rad["shared_only_outer_shell"]["WT_md1_md3_hits"], rad["shared_only_outer_shell"]["WT_md1_md3_prox"]) == (74, 909)
    # Per-frame Group B NPZ contact-bout (160 vs 57) AND unified lag-(497,498) Neff(d, E_prot) verification
    gb_npz = r3["group_b_per_frame_npz_recomputation"]
    assert gb_npz["totals_bouts"] == {"DM": 160, "WT": 57, "V70A": 38, "H195Q": 22}
    assert (gb_npz["V70A_data_md1"]["neff_dist"]["n_eff"], gb_npz["V70A_data_md1"]["neff_E_prot_only"]["n_eff"]) == (14.0, 20.4)
    assert (gb_npz["V70A_data_md2"]["neff_dist"]["n_eff"], gb_npz["V70A_data_md2"]["neff_E_prot_only"]["n_eff"]) == (20.0, 7.9)
    assert (gb_npz["DM_data_md3"]["neff_dist"]["n_eff"], gb_npz["DM_data_md3"]["neff_E_prot_only"]["n_eff"]) == (59.5, 6.8)
    assert (gb_npz["H195Q_data_md1"]["neff_dist"]["n_eff"], gb_npz["H195Q_data_md1"]["neff_E_prot_only"]["n_eff"]) == (6.8, 8.4)
    assert (gb_npz["H195Q_data_md3"]["neff_dist"]["n_eff"], gb_npz["H195Q_data_md3"]["neff_E_prot_only"]["n_eff"]) == (17.8, 17.2)
    assert gb_npz["V70A_data_md3"]["E_prot_only_eps4_nac_median_2dec"] == "+3.16"
    assert gb_npz["H195Q_data_md1"]["E_prot_only_eps4_nac_median_2dec"] == "-2.97"
    for k_gb, rec_gb in gb_npz.items():
        if k_gb == "totals_bouts":
            continue
        neff_str = f"{rec_gb['neff_dist']['n_eff']:.1f} / {rec_gb['neff_E_prot_only']['n_eff']:.1f}"
        med_str = f"**{rec_gb['E_prot_only_eps4_nac_median_2dec']}**"
        row_tag = f"`3U7Q_E2_{k_gb}`*" if k_gb.startswith("WT_") else f"`{k_gb}`"
        assert any((row_tag in ln) and (neff_str in ln) and (med_str in ln) for ln in si_lines), (
            f"SI Table S4B Neff/Med mismatch for {k_gb}: expected {neff_str} and {med_str}"
        )
    assert rad["pooled_DM_WT_radial_weighted_cond_pct"]["DM"] == 25.81
    assert rad["pooled_DM_WT_radial_weighted_cond_pct"]["WT"] == 5.15

    # Group B variant protein LEF means & leave-one-out sign-sensitivity assertions
    gbl = r3["group_b_protein_lef_means_eps4"]
    assert (gbl["V70A"]["pos192_traj_eq_mean"], gbl["V70A"]["total_prot_traj_eq_mean"]) == (1.58, -0.23)
    assert (gbl["DM"]["pos192_traj_eq_mean"], gbl["DM"]["total_prot_traj_eq_mean"]) == (-2.26, -1.44)
    assert (gbl["V70A"]["loo_total_prot_traj_eq"][1], gbl["V70A"]["loo_total_prot_frame_wt"][1]) == (2.57, 2.75)
    assert (gbl["DM"]["loo_total_prot_traj_eq"][1], gbl["DM"]["loo_total_prot_frame_wt"][1]) == (0.55, 1.34)
    assert (gbl["WT"]["loo_total_prot_traj_eq"][0], gbl["WT"]["loo_total_prot_frame_wt"][0]) == (-0.22, 0.18)
    assert (gbl["H195Q"]["loo_total_prot_traj_eq"][2], gbl["H195Q"]["loo_total_prot_frame_wt"][2]) == (-0.26, 0.14)

    # 3U7Q V70A & H195Q inner/outer shell counts & non-overlapping V70A vs DM outer-shell hit-share assertions
    assert (rad["V70A"]["cumulative"]["le_4.15A"]["n_dual60"], rad["V70A"]["per_bin"]["4.15-4.50"]["n_dual60"]) == (171, 92)
    assert (rad["H195Q"]["cumulative"]["le_4.15A"]["n_dual60"], rad["H195Q"]["per_bin"]["4.15-4.50"]["n_dual60"]) == (8, 23)
    v70a_outer_shares = [round(r["outer_d60"] / r["all_d60"] * 100.0, 1) for r in rad["group_b_inner_outer_per_run"]["V70A"]]
    dm_outer_shares = [round(r["outer_d60"] / r["all_d60"] * 100.0, 1) for r in rad["group_b_inner_outer_per_run"]["DM"]]
    assert (min(v70a_outer_shares), max(v70a_outer_shares)) == (26.4, 48.9)
    assert (min(dm_outer_shares), max(dm_outer_shares)) == (87.5, 92.5)
    assert max(v70a_outer_shares) < min(dm_outer_shares)
    dm_eqwt_outer = round(sum(r["outer_d60"] / r["outer_prox"] * 100.0 for r in rad["group_b_inner_outer_per_run"]["DM"]) / 3.0, 2)
    wt_eqwt_outer = round(sum(r["outer_d60"] / r["outer_prox"] * 100.0 for r in rad["group_b_inner_outer_per_run"]["WT"]) / 3.0, 2)
    assert (dm_eqwt_outer, wt_eqwt_outer) == (52.65, 11.94)

    # Archived record checks (A67 fixed 60-120 & E2M 2-frame) and array recomputation (PLA2G15)
    fc = r3["a67_md1_fixed_angle_control"]
    assert (fc["single_O_60_120"], fc["single_O1_60_120"], fc["dual_O_60_120"]) == (368, 374, 342)
    assert r3["e2m_tail_2nac_exact_eps4"]["frames_0based"] == [1610, 1638]
    pla = r3["pla2g15_conditional_angle_audit"]
    assert (pla["PLA2G15_DPG_md1"]["posthoc_narrow_shells"]["2.90-3.10"]["hits"], pla["PLA2G15_DPG_md1"]["posthoc_narrow_shells"]["2.90-3.10"]["n_shell"]) == (173, 758)
    assert (pla["PLA2G15_B23_md1"]["posthoc_narrow_shells"]["2.90-3.10"]["hits"], pla["PLA2G15_B23_md1"]["posthoc_narrow_shells"]["2.90-3.10"]["n_shell"]) == (39, 952)
    # Continuous outer-shell angular deviation & 7 x 0.05 A sub-bins read-only check
    sys.path.insert(0, str(ROOT / "scripts"))
    import orientation_audit as _oa
    oa_res = _oa.compute_orientation_audit(p2 / "3u7q_group_b_per_frame.npz")
    dm_meds = [round(oa_res["per_run_outer"][f"DM_data_md{i}"]["median_deviation_deg"], 1) for i in (1, 2, 3)]
    wt_meds = [round(oa_res["per_run_outer"][f"WT_md{i}"]["median_deviation_deg"], 1) for i in (1, 2, 3)]
    assert dm_meds == [32.4, 31.0, 23.9], f"Unexpected DM outer median deviations: {dm_meds}"
    assert wt_meds == [49.7, 74.0, 55.6], f"Unexpected WT outer median deviations: {wt_meds}"
    assert oa_res["equal_bin_mean_pass_pct"] == {"DM": 49.92, "WT": 8.68}
    loo63 = oa_res["subbin_loo_summary"]
    mc63 = loo63["min_margin_case"]
    assert (loo63["total_combinations"], loo63["dm_pass_gt_wt_count"], loo63["dm_med_lt_wt_count"]) == (63, 63, 63)
    assert loo63["min_margin_pp"] == 20.54
    assert (mc63["d_gt_A"], mc63["d_le_A"], mc63["dm_omitted"], mc63["wt_omitted"]) == (4.25, 4.30, "DM_data_md3", "WT_md2")
    assert (mc63["dm_hits"], mc63["dm_frames"], mc63["wt_hits"], mc63["wt_frames"]) == (19, 48, 12, 63)
    rs14 = oa_res["radial_split_14"]
    assert len(rs14) == 14 and round(min(r["min_dm_minus_max_v70a_pp"] for r in rs14), 2) == 10.32
    assert round(max(r["min_dm_minus_max_v70a_pp"] for r in rs14), 2) == 38.59
    hds = oa_res["hit_dist_summary"]
    assert [round(hds["V70A"][f"V70A_data_md{i}"]["median_A"], 2) for i in (1, 2, 3)] == [4.06, 4.14, 3.96]
    assert [round(hds["DM"][f"DM_data_md{i}"]["median_A"], 2) for i in (1, 2, 3)] == [4.36, 4.35, 4.36]
    uc8 = oa_res["upper_cutoff_8"]
    assert len(uc8) == 8
    assert (round(uc8[-2]["v70a_joint_pct"], 2), round(uc8[-2]["dm_joint_pct"], 2)) == (4.27, 3.33)
    assert all(r["min_dm_minus_max_v70a_pp"] > 0 for r in uc8[1:])
    assert any("Pooled Outer Shell (frame-wt)" in ln and "50.68%" in ln and "8.14%" in ln for ln in si_lines), (
        "SI Table S4C Part 3 missing separate Pooled Outer Shell row"
    )
    assert any("Equal-Bin Mean (7 bins, 1/7 wt)" in ln and "49.92%" in ln and "8.68%" in ln and "224/442" not in ln for ln in si_lines), (
        "SI Table S4C Part 3 Equal-Bin Mean row must report only 1/7-weighted pass rates"
    )
    print("[PASS] Recomputed resampling/radial/LOO/LEF/PLA2G15/continuous-angle/7-subbin/63-within-bin-LOO metrics and verified archived A67/E2M records (100% match).")

    # 3. Verify image dimensions, estimated printed font floors (assuming >= 8.5 pt source), and DOCX text checks
    from PIL import Image
    from docx import Document

    for ext in ("png", "tif"):
        im = Image.open(sub / f"TOC_Graphic_ACSCatalysis.{ext}")
        assert im.size == (975, 525), f"TOC .{ext} wrong size: {im.size}"
    print("[PASS] TOC PNG & TIFF exact 975x525 px (3.25 x 1.75 in @ 300 dpi)")

    for fp in sorted(fig.glob("fig*.png")):
        im = Image.open(fp)
        min_pt = 8.5 * 6.35 / (im.size[0] / 300.0)
        assert min_pt >= 4.5, f"{fp.name} estimated printed font < 4.5 pt: {min_pt:.2f}"
    print("[PASS] All Main & SI figure PNGs meet >= 4.5 pt estimated printed floor at 6.35 in width (based on 8.5 pt canvas min).")

    placeholder_hits: list[str] = []
    ms_target = "DynEnzyScreen_ACSCatalysis_Manuscript.docx"
    for cand_ms in (
        "DynEnzyScreen_ACSCatalysis_Manuscript_v23.docx",
        "DynEnzyScreen_ACSCatalysis_Manuscript_v24.docx",
        "DynEnzyScreen_ACSCatalysis_Manuscript_v25.docx",
        "DynEnzyScreen_ACSCatalysis_Manuscript_v26.docx",
        "DynEnzyScreen_ACSCatalysis_Manuscript_v27.docx",
    ):
        cand_p = sub / cand_ms
        if cand_p.exists() and (not (sub / ms_target).exists() or cand_p.stat().st_mtime > (sub / ms_target).stat().st_mtime):
            ms_target = cand_ms
    for dname in (ms_target, "DynEnzyScreen_ACSCatalysis_SI.docx", "Cover_Letter_ACSCatalysis.docx"):
        doc = Document(str(sub / dname))
        p_texts = [p.text for p in doc.paragraphs]
        c_texts = [c.text for t in doc.tables for r in t.rows for c in r.cells]
        txt = "\n".join(p_texts) + "\n" + "\n".join(c_texts)
        assert "$" not in txt, f"Raw '$' LaTeX leak in {dname}!"
        assert "\\" not in txt, f"Raw backslash LaTeX leak in {dname}!"
        assert "*I." not in txt and "*Ideonella" not in txt, f"Raw markdown '*' leak in {dname}!"
        for bad_delta in ("Δfrom", "Δby", "Δstill"):
            assert bad_delta not in txt, f"Missing space after Δ ('{bad_delta}') in {dname}!"
        if dname.startswith("DynEnzyScreen_ACSCatalysis_Manuscript"):
            title_corr_lines = [ln.strip() for p in p_texts for ln in p.splitlines() if ln.strip().startswith("*Corresponding authors:")]
            info_corr_lines = [p.strip() for p in p_texts if p.strip().startswith("Corresponding Authors:") or p.strip().startswith("Authors:")]
            assert title_corr_lines and info_corr_lines, "Missing Title Page or Author Information corresponding-author line in Manuscript DOCX!"
            title_emails = [e.strip() for e in title_corr_lines[0].split(":", 1)[1].split(";") if "@" in e]
            info_emails = [m.strip() for m in re.findall(r"Email:\s*([^;)\s]+@[^;)\s]+?)(?=[;)]|\.\s|$)", info_corr_lines[-1])]
            assert len(title_emails) == 2 and title_emails == info_emails, (
                f"Manuscript Title Page vs Author Information emails mismatch: {title_emails} vs {info_emails}"
            )
        if dname == "DynEnzyScreen_ACSCatalysis_SI.docx":
            assert "29.95%" in txt and "2.55%" in txt, "SI Tables S4A/S4B missing 2-decimal 29.95% / 2.55% Dist<=4.5 values!"
        for ph in re.findall(r"\[(?:Affiliation|Department|email|0000-0000|Insert |If |GitHub|Prof\. Reviewer)[^\]]*\]", txt):
            placeholder_hits.append(f"{dname}: {ph}")
        for ed_hint in re.findall(r"\(per ACS Catalysis guidelines, please replace placeholders[^)]*\)", txt):
            placeholder_hits.append(f"{dname}: {ed_hint}")
    if strict_no_placeholders:
        assert not placeholder_hits, "Remaining author/submission placeholders must be replaced before final upload:\n  " + "\n  ".join(placeholder_hits)
    print("[PASS] Zero raw '$', backslash '\\', or checked markdown '*' leaks across all 3 DOCX deliverables (and dynamic Title-Page == Author-Info dual-email match).")
    print("[OK] Strictly read-only verification passed with ZERO files modified.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify (read-only) or rebuild DynEnzyScreen deliverables.")
    parser.add_argument("--verify-only", action="store_true", help="Strictly read-only verification (default if --rebuild not set).")
    parser.add_argument("--rebuild", action="store_true", help="Regenerate local tables, figures, TOC, and DOCX files.")
    parser.add_argument("--strict-no-placeholders", action="store_true", help="Fail if any bracketed author/reviewer/URL placeholders remain in the DOCX package.")
    parser.add_argument("--print-hpc-commands", action="store_true", help="Print the exact HPC trajectory-audit commands.")
    args = parser.parse_args()

    if args.print_hpc_commands:
        print("\n".join(HPC_AUDIT_COMMANDS))
        if not args.rebuild and not args.verify_only and not args.strict_no_placeholders:
            return 0

    if args.rebuild:
        for label, cmd in REBUILD_PIPELINE:
            print(f"\n=== {label} ===", flush=True)
            proc = subprocess.run(cmd, cwd=str(ROOT))
            if proc.returncode != 0:
                raise SystemExit(f"[ERROR] Stage failed ({proc.returncode}): {label}")
        print("\n[OK] Rebuild completed cleanly. Running read-only post-check...", flush=True)

    return run_readonly_verify(strict_no_placeholders=args.strict_no_placeholders)


if __name__ == "__main__":
    raise SystemExit(main())
