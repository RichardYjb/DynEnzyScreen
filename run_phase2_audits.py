#!/usr/bin/env python3
"""
DynEnzyScreen Phase 2b Comprehensive Audits (Second-Round Review Hardened)
==========================================================================
Runs directly on cached hash-verified solute trajectories (zero new MD):
  1. 3U7Q Nitrogenase E2 (7 runs):
     - Strictly O<->O1 swap-invariant dual-oxygen windows:
       * dual_sym_60_120: 60 <= ang_O <= 120 AND 60 <= ang_O1 <= 120
       * dual_sym_45_135: 45 <= ang_O <= 135 AND 45 <= ang_O1 <= 135
       * dual_minO_ge70 : min(ang_O, ang_O1) >= 70
       plus single-oxygen orig_O_70_135, swap_O1_70_135, single_O_60_120, dist_only_4p5
     - Strictly protein-only (excl. FeMo-co, P-cluster, CA/MG, IMD, CO2) vs
       selected solute environment (excl. FeMo-co + CO2 only) on exact same dual_sym_60_120 frames
     - Exact same-frame additive breakdown for ALL 7 runs (Total mean, pos192, Rest, CA/MG, P-cluster)
     - Time-block convergence (2 halves & 4 quarters) & actual 300 K vs 310.15 K dG_conf
  2. AOX1 (6 runs):
     - Strictly protein-only vs solute-with-cofactors (FES/FAD) + 300 K vs 310.15 K dG_conf
  3. PLA2G15 (4 runs):
     - 2D (d, theta) export, 4-quarter DPG temporal split, all-frame carbonyl C=O decomposition,
       + geometric angle-window perturbation audit (85 deg & 95 deg lower bounds)
  4. IsPETase (4 runs):
     - Pre-MD & bound-state audit (unchanged clean verification)
"""
from __future__ import annotations

import json
import math
import pathlib
import time
import tomllib
from typing import Any, Dict, List, Optional

import numpy as np
from scipy.io import netcdf_file

import dynenzy_amber as da
import dynenzy_core as core

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYX", "CYM", "GLN", "GLU", "GLH",
    "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE",
    "PRO", "SER", "THR", "TRP", "TYR", "VAL", "ACE", "NME", "NHE",
}


def estimate_neff(series: np.ndarray, max_lag: Optional[int] = None) -> Dict[str, Any]:
    x = np.asarray(series, dtype=np.float64)
    n = len(x)
    if n < 10:
        return {"n": n, "tau_int": 1.0, "n_eff": float(n), "rho1": None}
    xc = x - float(np.mean(x))
    var = float(np.dot(xc, xc))
    if var < 1e-12:
        return {"n": n, "tau_int": 1.0, "n_eff": float(n), "rho1": 0.0}
    if max_lag is None:
        max_lag = min(n // 2, 500)
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(xc, n=nfft)
    acf = np.fft.irfft(f * np.conjugate(f), n=nfft)[: max_lag + 1]
    acf /= acf[0]
    tau = 1.0
    for m in range(1, max_lag // 2):
        pair = float(acf[2 * m - 1] + acf[2 * m])
        if pair <= 0.0:
            break
        tau += 2.0 * pair
    tau = max(1.0, tau)
    return {"n": n, "rho1": round(float(acf[1]), 4), "tau_int": round(tau, 2), "n_eff": round(n / tau, 1)}


def _load_cached_solute(export_dir: pathlib.Path):
    top = da.parse_amber_prmtop(export_dir / "stripped.prmtop")
    with netcdf_file(str(export_dir / "stripped_aligned.nc"), "r", mmap=False) as nc:
        xyz = np.array(nc.variables["coordinates"][:], dtype=np.float64)
    return top, xyz


def audit_3u7q(bench_root: pathlib.Path, cfg: Dict[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    u7q_entries = [s for s in cfg["systems"] if s["family"] == "3U7Q_Nitrogenase"]

    for sys_cfg in u7q_entries:
        sid = sys_cfg["id"]
        top, xyz = _load_cached_solute(bench_root / "exports" / sid)
        n_frames = xyz.shape[0]

        s_co2, e_co2 = top.residue_atom_range(1041)
        co2_atoms = top.atom_names[s_co2:e_co2]
        oxy_names = [a for a in co2_atoms if a.upper().startswith("O")]

        ia_fe = top.resolve_atom(1027, "FE")
        ib_c = top.resolve_atom(1041, "C")
        ic_o1 = top.resolve_atom(1041, oxy_names[0])
        ic_o2 = top.resolve_atom(1041, oxy_names[1])

        dist = da.distances_series(xyz, ia_fe, ib_c)
        ang1 = da.angles_series_deg(xyz, ia_fe, ib_c, ic_o1)
        ang2 = da.angles_series_deg(xyz, ia_fe, ib_c, ic_o2)
        oco_ang = da.angles_series_deg(xyz, ic_o1, ib_c, ic_o2)

        # Two environment definitions:
        #   (A) selected_solute: excludes FeMo-co + CO2 (v1.1 default, includes P-cluster, CA/MG, IMD)
        #   (B) protein_only   : excludes ALL non-standard amino acid residues
        solute_excl = da.expand_residue_spec(sys_cfg["lef_exclude_residues"])
        non_aa = [(r + 1, rn) for r, rn in enumerate(top.residue_labels) if rn not in STANDARD_AA]
        prot_only_excl = solute_excl | {r for r, _ in non_aa}

        def _series_e_eps4(excl_set):
            env_idx = np.array([i for i in range(top.n_atoms) if int(top.atom_res_idx_1based[i]) not in excl_set], dtype=np.int32)
            env_q = top.charges_e[env_idx]
            scale = core.EFIELD_E_A2_TO_MV_CM / 4.0
            arr = np.empty(n_frames, dtype=np.float64)
            for t in range(n_frames):
                pa, pb = xyz[t, ia_fe], xyz[t, ib_c]
                bvec = pb - pa
                u_ab = bvec / max(float(np.linalg.norm(bvec)), 1e-12)
                rv = pb[None, :] - xyz[t, env_idx]
                r2 = np.sum(rv * rv, axis=1)
                ok = r2 > 0.25
                ir3 = np.zeros_like(r2)
                ir3[ok] = 1.0 / (r2[ok] * np.sqrt(r2[ok]))
                arr[t] = float(np.dot(scale * np.sum((env_q * ir3)[:, None] * rv, axis=0), u_ab))
            return arr

        e_sol_eps4 = _series_e_eps4(solute_excl)
        e_prot_eps4 = _series_e_eps4(prot_only_excl)

        d_ok = dist <= 4.5
        defs = {
            f"orig_{oxy_names[0]}_70_135": d_ok & (ang1 >= 70.0) & (ang1 <= 135.0),
            f"swap_{oxy_names[1]}_70_135": d_ok & (ang2 >= 70.0) & (ang2 <= 135.0),
            "single_O_45_135": d_ok & (ang1 >= 45.0) & (ang1 <= 135.0),
            "single_O_60_120": d_ok & (ang1 >= 60.0) & (ang1 <= 120.0),
            "dual_sym_45_135": d_ok & (ang1 >= 45.0) & (ang1 <= 135.0) & (ang2 >= 45.0) & (ang2 <= 135.0),
            "dual_sym_60_120": d_ok & (ang1 >= 60.0) & (ang1 <= 120.0) & (ang2 >= 60.0) & (ang2 <= 120.0),
            "dual_minO_ge70":  d_ok & (np.minimum(ang1, ang2) >= 70.0),
            "dist_only_4p5":   d_ok,
        }

        def_stats: Dict[str, Any] = {}
        for dname, mask in defs.items():
            cnt = int(np.sum(mask))
            frac = cnt / n_frames
            dg_300 = core.conformational_penalty(frac, temp_k=300.0)
            dg_310 = core.conformational_penalty(frac, temp_k=310.15)
            def_stats[dname] = {
                "nac_count": cnt,
                "nac_pct": round(frac * 100.0, 2),
                "dG_conf_300K_kcal": round(dg_300, 4) if dg_300 is not None else None,
                "dG_conf_310K_kcal": round(dg_310, 4) if dg_310 is not None else None,
                "E_solute_eps4_nac_median": round(float(np.median(e_sol_eps4[mask])), 3) if cnt > 0 else None,
                "E_solute_eps4_nac_mean": round(float(np.mean(e_sol_eps4[mask])), 4) if cnt > 0 else None,
                "E_prot_only_eps4_nac_median": round(float(np.median(e_prot_eps4[mask])), 3) if cnt > 0 else None,
                "E_prot_only_eps4_nac_mean": round(float(np.mean(e_prot_eps4[mask])), 4) if cnt > 0 else None,
            }

        # Frame-by-frame discrepancy between single-O 60-120 and strict dual-O 60-120
        n_diff_60_120 = int(np.sum(defs["single_O_60_120"] != defs["dual_sym_60_120"]))
        n_diff_45_135 = int(np.sum(defs["single_O_45_135"] != defs["dual_sym_45_135"]))

        # Time-block convergence under strict dual_sym_60_120 & dual_minO_ge70
        def _blocks(n_blocks: int) -> List[Dict[str, Any]]:
            edges = np.linspace(0, n_frames, n_blocks + 1, dtype=int)
            blks = []
            for b in range(n_blocks):
                s, e = int(edges[b]), int(edges[b + 1])
                m_d60 = defs["dual_sym_60_120"][s:e]
                m_d70 = defs["dual_minO_ge70"][s:e]
                eb_s = e_sol_eps4[s:e]
                eb_p = e_prot_eps4[s:e]
                blks.append({
                    "block": b + 1,
                    "frame_range": [s, e],
                    "n_frames": e - s,
                    "dual60_120_count": int(np.sum(m_d60)),
                    "dual60_120_nac_pct": round(float(np.mean(m_d60) * 100.0), 2),
                    "dual_min70_count": int(np.sum(m_d70)),
                    "dual_min70_nac_pct": round(float(np.mean(m_d70) * 100.0), 2),
                    "E_solute_dual60_med": round(float(np.median(eb_s[m_d60])), 3) if np.any(m_d60) else None,
                    "E_prot_dual60_med": round(float(np.median(eb_p[m_d60])), 3) if np.any(m_d60) else None,
                })
            return blks

        # Full additive decomposition on strict dual_sym_60_120 AND dual_minO_ge70 (both solute & protein-only)
        key_resids = [67, 93, 188, 192, 274, 356, 378, 383]
        lef_sol_d60 = da.compute_lef_trajectory(
            xyz, top, ia_fe, ib_c, solute_excl, probe_mode="atom_b", eps_eff=4.0,
            nac_mask=defs["dual_sym_60_120"], top_k_residues=10, min_probe_env_dist_A=1.5, close_bond_cutoff_A=5.0,
        )
        lef_prot_d60 = da.compute_lef_trajectory(
            xyz, top, ia_fe, ib_c, prot_only_excl, probe_mode="atom_b", eps_eff=4.0,
            nac_mask=defs["dual_sym_60_120"], top_k_residues=10, min_probe_env_dist_A=1.5, close_bond_cutoff_A=5.0,
        )
        nac_map_sol = lef_sol_d60["residue_mean_nac_clean_MV_cm"] or {}
        nac_map_prot = lef_prot_d60["residue_mean_nac_clean_MV_cm"] or {}

        # Non-AA cofactor breakdown inside selected_solute on dual_sym_60_120 NAC frames
        ca_mg_sum = sum(nac_map_sol.get(f"{rn}{r}", 0.0) for r, rn in non_aa if rn in ("CA", "MG"))
        imd_sum = sum(nac_map_sol.get(f"{rn}{r}", 0.0) for r, rn in non_aa if rn == "IMD")
        pclus_sum = sum(nac_map_sol.get(f"{rn}{r}", 0.0) for r, rn in non_aa if rn.startswith(("CP", "SP", "FP")))

        key_res_summary = {}
        for rid in key_resids:
            rlabel = f"{top.residue_labels[rid - 1]}{rid}"
            key_res_summary[f"pos_{rid}"] = {
                "residue": rlabel,
                "dual60_120_nac_eps4_mean": nac_map_prot.get(rlabel),
                "all_clean_eps4_mean": (lef_prot_d60["residue_mean_all_clean_MV_cm"] or {}).get(rlabel),
            }
        tot_sol_mean = lef_sol_d60["residue_additivity_check"]["nac_clean_total_mean"]
        tot_prot_mean = lef_prot_d60["residue_additivity_check"]["nac_clean_total_mean"]
        p192_val = key_res_summary["pos_192"]["dual60_120_nac_eps4_mean"]

        out[sid] = {
            "variant": sys_cfg["variant"],
            "n_frames": n_frames,
            "md_temp_K": 300.0,
            "co2_atoms": co2_atoms,
            "co2_O_C_O_angle_median_deg": round(float(np.median(oco_ang)), 2),
            "n_diff_single_vs_dual_60_120": n_diff_60_120,
            "n_diff_single_vs_dual_45_135": n_diff_45_135,
            "symmetry_definitions": def_stats,
            "halves_convergence": _blocks(2),
            "quarters_convergence": _blocks(4),
            "neff_dist": estimate_neff(dist),
            "neff_E_solute": estimate_neff(e_sol_eps4),
            "neff_E_prot_only": estimate_neff(e_prot_eps4),
            "neff_dual60_120_indicator": estimate_neff(defs["dual_sym_60_120"].astype(np.float64)),
            "dual60_120_env_breakdown_eps4": {
                "solute_total_mean": tot_sol_mean,
                "protein_only_total_mean": tot_prot_mean,
                "pos192_mean": p192_val,
                "rest_of_protein_minus_pos192": round(tot_prot_mean - p192_val, 4) if (tot_prot_mean is not None and p192_val is not None) else None,
                "ca_mg_ions_sum": round(ca_mg_sum, 4),
                "imd_sum": round(imd_sum, 4),
                "p_cluster_sum": round(pclus_sum, 4),
            },
            "key_second_sphere_residues_eps4": key_res_summary,
            "additivity_solute_dual60": lef_sol_d60["residue_additivity_check"],
            "additivity_prot_dual60": lef_prot_d60["residue_additivity_check"],
        }
    return out


def audit_aox1_cofactors(bench_root: pathlib.Path, cfg: Dict[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    aox_entries = [s for s in cfg["systems"] if s["family"] == "AOX1"]

    for sys_cfg in aox_entries:
        sid = sys_cfg["id"]
        top, xyz = _load_cached_solute(bench_root / "exports" / sid)
        non_aa = [(r + 1, rn) for r, rn in enumerate(top.residue_labels) if rn not in STANDARD_AA]
        orig_excl = da.expand_residue_spec(sys_cfg["lef_exclude_residues"])
        all_cofactor_excl = orig_excl | {r for r, _ in non_aa}

        ch0 = sys_cfg["nac_channels"][0]
        hit = np.ones(xyz.shape[0], dtype=bool)
        for dc in ch0.get("distances", []):
            hit &= da.distances_series(xyz, top.resolve_atom(dc["res_a"], dc["atom_a"]), top.resolve_atom(dc["res_b"], dc["atom_b"])) <= float(dc["max_A"])
        for ac in ch0.get("angles", []):
            ang = da.angles_series_deg(xyz, top.resolve_atom(ac["res_a"], ac["atom_a"]), top.resolve_atom(ac["res_b"], ac["atom_b"]), top.resolve_atom(ac["res_c"], ac["atom_c"]))
            hit &= (ang >= float(ac["min_deg"])) & (ang <= float(ac["max_deg"]))

        frac = float(np.mean(hit))
        axes_cmp: Dict[str, Any] = {}
        for ax in sys_cfg["lef_axes"]:
            ia = top.resolve_atom(ax["res_a"], ax["atom_a"])
            ib = top.resolve_atom(ax["res_b"], ax["atom_b"])
            r_with = da.compute_lef_trajectory(
                xyz, top, ia, ib, orig_excl, probe_mode=ax.get("probe_mode", "midpoint"), eps_eff=4.0,
                nac_mask=hit, top_k_residues=10, min_probe_env_dist_A=1.5, close_bond_cutoff_A=float(ax.get("close_bond_cutoff_A", 5.0)),
            )
            r_prot = da.compute_lef_trajectory(
                xyz, top, ia, ib, all_cofactor_excl, probe_mode=ax.get("probe_mode", "midpoint"), eps_eff=4.0,
                nac_mask=hit, top_k_residues=10, min_probe_env_dist_A=1.5, close_bond_cutoff_A=float(ax.get("close_bond_cutoff_A", 5.0)),
            )
            axes_cmp[ax["name"]] = {
                "with_cofactors_clean_eps4": r_with["clean_frames_E_parallel_MV_cm"],
                "protein_only_clean_eps4": r_prot["clean_frames_E_parallel_MV_cm"],
                "with_cofactors_nac_eps4": r_with.get("nac_frames_E_parallel_MV_cm"),
                "protein_only_nac_eps4": r_prot.get("nac_frames_E_parallel_MV_cm"),
                "cofactor_contribs_close_eps4": {f"{rn}{r}": (r_with["residue_mean_close_clean_MV_cm"] or {}).get(f"{rn}{r}") for r, rn in non_aa if r not in orig_excl},
                "cofactor_contribs_nac_eps4": {f"{rn}{r}": (r_with["residue_mean_nac_clean_MV_cm"] or {}).get(f"{rn}{r}") for r, rn in non_aa if r not in orig_excl},
            }

        out[sid] = {
            "variant": sys_cfg["variant"],
            "md_temp_K": 300.0,
            "nac_count": int(np.sum(hit)),
            "n_frames": int(len(hit)),
            "dG_conf_300K_kcal": round(core.conformational_penalty(frac, 300.0), 4) if frac > 0 else None,
            "dG_conf_310K_kcal": round(core.conformational_penalty(frac, 310.15), 4) if frac > 0 else None,
            "non_aa_residues": [f"{rn}{r}" for r, rn in non_aa],
            "axes": axes_cmp,
        }
    return out


def audit_pla2g15_2d(bench_root: pathlib.Path, cfg: Dict[str, Any], out_dir: pathlib.Path) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    npz_payload: Dict[str, np.ndarray] = {}
    pla_entries = [s for s in cfg["systems"] if s["family"] == "PLA2G15"]
    key_res = [13, 164, 166, 214, 327, 359]

    for sys_cfg in pla_entries:
        sid = sys_cfg["id"]
        top, xyz = _load_cached_solute(bench_root / "exports" / sid)
        ch0 = sys_cfg["nac_channels"][0]
        dc, ac = ch0["distances"][0], ch0["angles"][0]
        dist = da.distances_series(xyz, top.resolve_atom(dc["res_a"], dc["atom_a"]), top.resolve_atom(dc["res_b"], dc["atom_b"]))
        ang = da.angles_series_deg(xyz, top.resolve_atom(ac["res_a"], ac["atom_a"]), top.resolve_atom(ac["res_b"], ac["atom_b"]), top.resolve_atom(ac["res_c"], ac["atom_c"]))
        nac_90 = (dist <= 3.5) & (ang >= 90.0) & (ang <= 120.0)
        nac_85 = (dist <= 3.5) & (ang >= 85.0) & (ang <= 120.0)
        nac_95 = (dist <= 3.5) & (ang >= 95.0) & (ang <= 120.0)
        npz_payload[f"{sid}_dist"] = dist.astype(np.float32)
        npz_payload[f"{sid}_ang"] = ang.astype(np.float32)

        # 4-quarter temporal split
        edges = np.linspace(0, len(dist), 5, dtype=int)
        q_nacs = [round(float(np.mean(nac_90[edges[i]:edges[i+1]]) * 100.0), 2) for i in range(4)]

        ax_co = [a for a in sys_cfg["lef_axes"] if a["name"] == "carbonyl_C_to_O"][0]
        excl = da.expand_residue_spec(sys_cfg["lef_exclude_residues"])
        lef_co = da.compute_lef_trajectory(
            xyz, top, top.resolve_atom(ax_co["res_a"], ax_co["atom_a"]), top.resolve_atom(ax_co["res_b"], ax_co["atom_b"]),
            excl, probe_mode=ax_co["probe_mode"], eps_eff=4.0, nac_mask=nac_90, top_k_residues=10,
            min_probe_env_dist_A=1.5, close_bond_cutoff_A=3.0,
        )
        key_map = {}
        for rid in key_res:
            rlabel = f"{top.residue_labels[rid - 1]}{rid}"
            key_map[rlabel] = {
                "all_clean_eps4_mean": (lef_co["residue_mean_all_clean_MV_cm"] or {}).get(rlabel),
                "nac_clean_eps4_mean": (lef_co["residue_mean_nac_clean_MV_cm"] or {}).get(rlabel),
            }

        out[sid] = {
            "variant": sys_cfg["variant"],
            "md_temp_K": 310.0,
            "n_frames": int(len(dist)),
            "dist_le_3p5_pct": round(float(np.mean(dist <= 3.5) * 100.0), 2),
            "ang_90_120_pct": round(float(np.mean((ang >= 90.0) & (ang <= 120.0)) * 100.0), 2),
            "nac_pct": round(float(np.mean(nac_90) * 100.0), 2),
            "nac_85_120_pct": round(float(np.mean(nac_85) * 100.0), 2),
            "nac_95_120_pct": round(float(np.mean(nac_95) * 100.0), 2),
            "quarters_nac_pct": q_nacs,
            "dist_summary_A": da._summarize_array(dist),
            "ang_summary_deg": da._summarize_array(ang),
            "carbonyl_C_to_O_clean_eps4": lef_co["clean_frames_E_parallel_MV_cm"],
            "carbonyl_C_to_O_nac_eps4": lef_co.get("nac_frames_E_parallel_MV_cm"),
            "carbonyl_oxyanion_residues_eps4": key_map,
        }

    np.savez_compressed(out_dir / "pla2g15_2d_dist_ang.npz", **npz_payload)
    return out


def main() -> int:
    t0 = time.time()
    code_dir = pathlib.Path("/public/home/jbyin/DynEnzyScreen_work/code")
    bench_root = pathlib.Path("/public/home/jbyin/DynEnzyScreen_work/benchmark_v1_1")
    out_dir = pathlib.Path("/public/home/jbyin/DynEnzyScreen_work/phase2_audits")
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg_v11 = tomllib.loads((code_dir / "configs/benchmark_v1_1.toml").read_text(encoding="utf-8"))

    print("=== [1/3] 3U7Q Strict Dual-O Symmetry & Protein-Only vs Solute Audit ===", flush=True)
    res_3u7q = audit_3u7q(bench_root, cfg_v11)
    (out_dir / "audit_3u7q_sensitivity.json").write_text(json.dumps(res_3u7q, indent=2), encoding="utf-8")
    for sid, r in res_3u7q.items():
        sd = r["symmetry_definitions"]
        eb = r["dual60_120_env_breakdown_eps4"]
        print(
            f"  {sid:17s} | diff(s vs d60)={r['n_diff_single_vs_dual_60_120']:2d} | "
            f"dual60={sd['dual_sym_60_120']['nac_pct']:5.2f}% | min70={sd['dual_minO_ge70']['nac_pct']:5.2f}% | "
            f"E_sol={sd['dual_sym_60_120']['E_solute_eps4_nac_median']} | E_prot={sd['dual_sym_60_120']['E_prot_only_eps4_nac_median']} | "
            f"pos192={eb['pos192_mean']} | CaMg={eb['ca_mg_ions_sum']} | Pcl={eb['p_cluster_sum']}",
            flush=True,
        )

    print("\n=== [2/3] AOX1 Cofactor & 300K Audit ===", flush=True)
    res_aox = audit_aox1_cofactors(bench_root, cfg_v11)
    (out_dir / "audit_aox1_cofactors.json").write_text(json.dumps(res_aox, indent=2), encoding="utf-8")
    for sid, r in res_aox.items():
        print(f"  {sid:18s} | {r['variant']} | dG(300K)={r['dG_conf_300K_kcal']} vs dG(310K)={r['dG_conf_310K_kcal']}", flush=True)

    print("\n=== [3/3] PLA2G15 2D, Quarters & Angle-Window Audit ===", flush=True)
    res_pla = audit_pla2g15_2d(bench_root, cfg_v11, out_dir)
    (out_dir / "audit_pla2g15_2d.json").write_text(json.dumps(res_pla, indent=2), encoding="utf-8")
    for sid, r in res_pla.items():
        print(f"  {sid:17s} | 85°={r['nac_85_120_pct']:5.2f}% | 90°={r['nac_pct']:5.2f}% | 95°={r['nac_95_120_pct']:5.2f}% | Q1-Q4={r['quarters_nac_pct']}", flush=True)

    print(f"\n[DONE] Phase 2b audits complete in {time.time() - t0:.1f}s.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
