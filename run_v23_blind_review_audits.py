#!/usr/bin/env python3
"""
DynEnzyScreen v24.0 Self-Contained Blind-Review Post-Processing Audits
======================================================================
100% Read-Only, Zero New MD, Zero Manual Post-Hoc JSON Edits.
Generates every key in `results/phase2_audits/audit_v23_blind_review.json`
in a single deterministic execution directly from archived trajectories & restarts:
  1. Point 04 & 06: Fixed-C, bend-preserving uniform SO(3) (576 vs 2,304 & Haar-random 2,000)
     + pocket steric-excluded-volume rotational reference (2.20 / 2.40 / 2.60 A) + actual-MD
     hard-sphere clash rates for all 12 Group B 3U7Q trajectories, plus exact TOML
     `selected_solute` (`[272, 439, 1000, "1005-1014", "1025-1032", 1041]` + 1.5 A guard)
     reconciled 100% with `audit_3u7q_sensitivity.json`, plus `protein_only`.
  2. Point 03, 07 & 08: Backbone vs side-chain electric-field split for 3U7Q (`pos192`,
     `pos70`, top contributing residues under both `protein_only` and `selected_solute`,
     exact dual-O `frame0` angles/flags, explicit duplicate-alias tags) and PLA2G15
     (6 selected residues + Other closure + sub-backbone `N-H` amide vs `CA-HA + C=O` split
     + oxyanion-hole H-bond geometry).
  3. Point 10: Complete stage-by-stage IsPETase geometry (`initial_solv_inpcrd` -> `min1` ->
     `min2` -> `heat` -> `eq1a` -> `eq1` -> `eq2` -> `prod_frame0` raw & imaged -> `prod_end_50ns`
     raw & imaged).
  4. Point 05 & 09: Complete inventory of all attempt directories under
     `3U7Q/E2/{mutate_Ala,mutate_Gln,double_mutate}` (including top-level `attempt_*`),
     exact coordinate-fingerprint mapping of retained `data/md1..3` trajectories, summary of
     all >=2,000-frame trajectories, fixed early-window (0-2.0 ns & 0-5.0 ns) first-exit
     (`min(Fe2-C,O,O1) > 9.0 A`) & first-contact census, water-ablation subset breakdown
     (`all_clean=181`, `nac_clean=32`, `non_nac_clean=149`), and exact full-box `<=8.0 A`
     water oxygen counts on the 10 spot frames of `3U7Q_E2_A67_md1`.
  5. Point 07 & 09: Self-contained AOX1 quarter occupancies (`aox1_quarters`), exact Frame-0
     flags, paired `AOX1_E2M_tail_md1` 2-hit fields on both `Midpoint` and `CET`, and
     same-frame mean vs median cofactor shifts for `ERL_tail`, `E2M_tail`, and `ETH_tail`.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import math
import os
import pathlib
import subprocess
import sys
import tempfile
import time
import tomllib
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.io import netcdf_file

WORK = pathlib.Path("/public/home/jbyin/DynEnzyScreen_work")
CPPTRAJ = pathlib.Path("/public/home/jbyin/software/ambertools26/bin/cpptraj")
sys.path.insert(0, str(WORK / "code"))
import dynenzy_amber as da
import dynenzy_core as core

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYX", "CYM", "GLN", "GLU", "GLH",
    "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE",
    "PRO", "SER", "THR", "TRP", "TYR", "VAL", "ACE", "NME", "NHE",
}
BACKBONE_NAMES = {"N", "H", "H1", "H2", "H3", "HN", "CA", "HA", "HA2", "HA3", "C", "O", "OXT"}
NH_AMIDE_NAMES = {"N", "H", "H1", "H2", "H3", "HN"}
CA_CO_BB_NAMES = {"CA", "HA", "HA2", "HA3", "C", "O", "OXT"}


def load_solute(export_dir: pathlib.Path):
    top = da.parse_amber_prmtop(export_dir / "stripped.prmtop")
    nc_p = export_dir / "stripped_aligned.nc"
    if not nc_p.exists():
        nc_p = export_dir / "stripped_s1.nc"
    with netcdf_file(str(nc_p), "r", mmap=False) as nc:
        xyz = np.array(nc.variables["coordinates"][:], dtype=np.float64)
    return top, xyz


def read_rst7_coords(path: pathlib.Path, n_atoms_limit: int) -> np.ndarray:
    """Read Amber ASCII .inpcrd / .rst7 or NetCDF restart coordinates (first n_atoms_limit atoms)."""
    with open(path, "rb") as fb:
        magic = fb.read(4)
    if magic[:3] == b"CDF":
        with netcdf_file(str(path), "r", mmap=False) as nc:
            c = np.array(nc.variables["coordinates"][:], dtype=np.float64)
            if c.ndim == 3:
                c = c[0]
            return c[:n_atoms_limit]
    vals: List[float] = []
    need = n_atoms_limit * 3
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        _title = f.readline()
        _hdr = f.readline()
        for line in f:
            for j in range(0, len(line) - 1, 12):
                chunk = line[j : j + 12].strip()
                if chunk:
                    vals.append(float(chunk))
                    if len(vals) >= need:
                        return np.array(vals[:need], dtype=np.float64).reshape(n_atoms_limit, 3)
    return np.array(vals[:need], dtype=np.float64).reshape(n_atoms_limit, 3)


def build_so3_rotation_matrices(n_dirs: int = 72, n_rolls: int = 8) -> np.ndarray:
    """Deterministic uniform SO(3) grid (n_dirs Fibonacci directions x n_rolls roll angles)."""
    mats = []
    golden = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n_dirs):
        z = 1.0 - 2.0 * (i + 0.5) / n_dirs
        r = math.sqrt(max(0.0, 1.0 - z * z))
        phi = golden * i
        u = np.array([r * math.cos(phi), r * math.sin(phi), z], dtype=np.float64)
        ref = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        v1 = np.cross(u, ref)
        v1 /= np.linalg.norm(v1)
        v2 = np.cross(u, v1)
        for k in range(n_rolls):
            psi = 2.0 * math.pi * k / n_rolls
            c, s = math.cos(psi), math.sin(psi)
            w1 = c * v1 + s * v2
            w2 = -s * v1 + c * v2
            mats.append(np.column_stack([w1, w2, u]))
    return np.stack(mats, axis=0)


def build_haar_random_so3_matrices(n_samples: int = 2000, seed: int = 20261229) -> np.ndarray:
    """Haar-uniform random SO(3) rotation matrices via unit quaternions."""
    rng = np.random.default_rng(seed)
    q = rng.normal(size=(n_samples, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
    mats = np.empty((n_samples, 3, 3), dtype=np.float64)
    mats[:, 0, 0] = 1 - 2 * (y * y + z * z)
    mats[:, 0, 1] = 2 * (x * y - z * w)
    mats[:, 0, 2] = 2 * (x * z + y * w)
    mats[:, 1, 0] = 2 * (x * y + z * w)
    mats[:, 1, 1] = 1 - 2 * (x * x + z * z)
    mats[:, 1, 2] = 2 * (y * z - x * w)
    mats[:, 2, 0] = 2 * (x * z - y * w)
    mats[:, 2, 1] = 2 * (y * z + x * w)
    mats[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return mats


def audit_1_and_2_and_3_3u7q() -> Dict[str, Any]:
    rot_mats_576 = build_so3_rotation_matrices(72, 8)
    rot_mats_2304 = build_so3_rotation_matrices(144, 16)
    rot_mats_rand = build_haar_random_so3_matrices(2000, seed=20261229)

    # Exact TOML exclusion spec for 3U7Q selected-solute LEF:
    # [272, 439, 1000, "1005-1014", "1025-1032", 1041]
    toml_solute_excl = da.expand_residue_spec([272, 439, 1000, "1005-1014", "1025-1032", 1041])

    group_b_map = {
        "WT_md1": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_WT_md1",
        "WT_md2": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_WT_md2",
        "WT_md3": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_WT_md3",
        "V70A_data_md1": WORK / "3u7q_retained_audit" / "V70A_data_md1",
        "V70A_data_md2": WORK / "3u7q_retained_audit" / "V70A_data_md2",
        "V70A_data_md3": WORK / "3u7q_retained_audit" / "V70A_data_md3",
        "DM_data_md1": WORK / "3u7q_retained_audit" / "DM_data_md1",
        "DM_data_md2": WORK / "3u7q_retained_audit" / "DM_data_md2",
        "DM_data_md3": WORK / "3u7q_retained_audit" / "DM_data_md3",
        "H195Q_data_md1": WORK / "3u7q_retained_audit" / "H195Q_data_md1",
        "H195Q_data_md2": WORK / "3u7q_retained_audit" / "H195Q_data_md2",
        "H195Q_data_md3": WORK / "3u7q_retained_audit" / "H195Q_data_md3",
    }
    extra_u7q_map = {
        "3U7Q_E2_A67_md1": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_A67_md1",
        "3U7Q_E2_A67_md2": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_A67_md2",
        "3U7Q_E2_A67_md3": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_A67_md3",
        "3U7Q_E2_A67_unfilt_md2": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_A67_unfilt_md2",
        "3U7Q_E2_A67_unfilt_md3": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_A67_unfilt_md3",
        "3U7Q_E2_Q192_md1": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_Q192_md1",
        "3U7Q_E2_Q192_unfilt_md2": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_Q192_unfilt_md2",
        "3U7Q_E2_Q192_unfilt_md3": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_Q192_unfilt_md3",
        "3U7Q_E2_DM_md1": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_DM_md1",
        "3U7Q_E2_DM_md2": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_DM_md2",
    }
    alias_map = {
        "3U7Q_E2_A67_unfilt_md2": "3U7Q_E2_A67_md2",
        "3U7Q_E2_A67_unfilt_md3": "3U7Q_E2_A67_md3",
        "3U7Q_E2_DM_md1": "DM_data_md1",
        "3U7Q_E2_DM_md2": "DM_data_md2",
    }

    rot_ref_out: Dict[str, Any] = {}
    bb_sc_out: Dict[str, Any] = {}
    unified_u7q: Dict[str, Any] = {}
    top_res_out: Dict[str, Any] = {}

    scale = core.EFIELD_E_A2_TO_MV_CM / 4.0

    for rname, edir in list(group_b_map.items()) + list(extra_u7q_map.items()):
        if not (edir / "stripped.prmtop").exists():
            continue
        top, xyz = load_solute(edir)
        nf = xyz.shape[0]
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

        dual60 = (dist <= 4.50) & (ang1 >= 60.0) & (ang1 <= 120.0) & (ang2 >= 60.0) & (ang2 <= 120.0)
        orig70 = (dist <= 4.50) & (ang1 >= 70.0) & (ang1 <= 135.0)

        non_aa = {r + 1 for r, rn in enumerate(top.residue_labels) if rn not in STANDARD_AA}
        prot_excl = toml_solute_excl | non_aa

        prot_idx = np.array([i for i in range(top.n_atoms) if int(top.atom_res_idx_1based[i]) not in prot_excl], dtype=np.int32)
        sol_idx = np.array([i for i in range(top.n_atoms) if int(top.atom_res_idx_1based[i]) not in toml_solute_excl], dtype=np.int32)

        def clean_mask_for(guard_indices: np.ndarray, base_mask: np.ndarray) -> np.ndarray:
            out_m = base_mask.copy()
            for t in np.where(base_mask)[0]:
                pb = xyz[t, ib_c]
                if np.any(np.sum((xyz[t, guard_indices] - pb[None, :]) ** 2, axis=1) < 2.25):
                    out_m[t] = False
            return out_m

        dual60_clean_prot = clean_mask_for(prot_idx, dual60)
        dual60_clean_sol = clean_mask_for(sol_idx, dual60)
        orig70_clean_prot = clean_mask_for(prot_idx, orig70)
        orig70_clean_sol = clean_mask_for(sol_idx, orig70)

        def calc_subset_field(atom_indices: np.ndarray, clean_frame_mask: np.ndarray) -> List[float]:
            fidx = np.where(clean_frame_mask)[0]
            if len(fidx) == 0 or len(atom_indices) == 0:
                return []
            q = top.charges_e[atom_indices]
            vals = []
            for t in fidx:
                pa, pb = xyz[t, ia_fe], xyz[t, ib_c]
                bv = pb - pa
                u = bv / max(float(np.linalg.norm(bv)), 1e-12)
                rv = pb[None, :] - xyz[t, atom_indices]
                r2 = np.sum(rv * rv, axis=1)
                ir3 = 1.0 / (r2 * np.sqrt(r2))
                vals.append(float(np.dot(scale * np.sum((q * ir3)[:, None] * rv, axis=0), u)))
            return vals

        e_prot_dual = calc_subset_field(prot_idx, dual60_clean_prot)
        e_sol_dual = calc_subset_field(sol_idx, dual60_clean_sol)
        e_prot_orig = calc_subset_field(prot_idx, orig70_clean_prot)
        e_sol_orig = calc_subset_field(sol_idx, orig70_clean_sol)

        n_d60 = int(np.sum(dual60))
        n_o70 = int(np.sum(orig70))
        f_d60 = n_d60 / nf
        f_o70 = n_o70 / nf

        unified_u7q[rname] = {
            "alias_of": alias_map.get(rname),
            "is_duplicate_alias": rname in alias_map,
            "n_frames": int(nf),
            "n_prox_4p5": int(np.sum(dist <= 4.50)),
            "prox_4p5_pct": round(100.0 * int(np.sum(dist <= 4.50)) / nf, 2),
            "frame0_dist_A": round(float(dist[0]), 3),
            "frame0_theta_O_deg": round(float(ang1[0]), 2),
            "frame0_theta_O1_deg": round(float(ang2[0]), 2),
            "frame0_is_dual60": bool(dual60[0]),
            "frame0_is_orig70": bool(orig70[0]),
            "dual60_count": n_d60,
            "dual60_pct": round(100.0 * f_d60, 2),
            "dual60_app_RTlnf_300K": round(core.conformational_penalty(f_d60, 300.0), 2) if n_d60 > 0 else None,
            "dual60_E_prot_med": round(float(np.median(e_prot_dual)), 2) if e_prot_dual else None,
            "dual60_E_prot_mean": round(float(np.mean(e_prot_dual)), 3) if e_prot_dual else None,
            "dual60_E_sol_med": round(float(np.median(e_sol_dual)), 2) if e_sol_dual else None,
            "dual60_E_sol_mean": round(float(np.mean(e_sol_dual)), 3) if e_sol_dual else None,
            "orig70_count": n_o70,
            "orig70_pct": round(100.0 * f_o70, 2),
            "orig70_app_RTlnf_300K": round(core.conformational_penalty(f_o70, 300.0), 2) if n_o70 > 0 else None,
            "orig70_E_sol_med": round(float(np.median(e_sol_orig)), 2) if e_sol_orig else None,
            "orig70_E_prot_med": round(float(np.median(e_prot_orig)), 2) if e_prot_orig else None,
        }

        # Self-contained top contributing residues on dual60 NAC frames for Figure 5c4 & SI (single vectorized pass!)
        if rname in ("WT_md1", "3U7Q_E2_A67_md1", "3U7Q_E2_Q192_md1", "3U7Q_E2_DM_md1", "3U7Q_E2_DM_md2") and n_d60 > 0:
            key_id = "3U7Q_E2_WT_md1" if rname == "WT_md1" else rname

            def per_atom_mean_contrib(clean_mask: np.ndarray, valid_idx: np.ndarray) -> np.ndarray:
                fidx = np.where(clean_mask)[0]
                acc = np.zeros(top.n_atoms, dtype=np.float64)
                if len(fidx) == 0:
                    return acc
                q_sub = top.charges_e[valid_idx]
                for t in fidx:
                    pa, pb = xyz[t, ia_fe], xyz[t, ib_c]
                    bv = pb - pa
                    u = bv / max(float(np.linalg.norm(bv)), 1e-12)
                    rv = pb[None, :] - xyz[t, valid_idx]
                    r2 = np.sum(rv * rv, axis=1)
                    ir3 = 1.0 / (r2 * np.sqrt(r2))
                    acc[valid_idx] += scale * q_sub * ir3 * (rv @ u)
                acc /= len(fidx)
                return acc

            atom_sol_mean = per_atom_mean_contrib(dual60_clean_sol, sol_idx)
            atom_prot_mean = per_atom_mean_contrib(dual60_clean_prot, prot_idx)
            prot_res_means = []
            sol_res_means = []
            for rid in range(1, top.n_residues + 1):
                if rid in toml_solute_excl:
                    continue
                sr, er = top.residue_atom_range(rid)
                rlabel = f"{top.residue_labels[rid - 1]}{rid}"
                if np.any(dual60_clean_sol):
                    sol_res_means.append((rlabel, float(np.sum(atom_sol_mean[sr:er]))))
                if rid not in prot_excl and np.any(dual60_clean_prot):
                    prot_res_means.append((rlabel, float(np.sum(atom_prot_mean[sr:er]))))

            prot_sorted_pos = sorted(prot_res_means, key=lambda x: x[1], reverse=True)[:5]
            prot_sorted_neg = sorted(prot_res_means, key=lambda x: x[1])[:5]
            sol_sorted_pos = sorted(sol_res_means, key=lambda x: x[1], reverse=True)[:5]
            sol_sorted_neg = sorted(sol_res_means, key=lambda x: x[1])[:5]
            top_res_out[key_id] = {
                "frame0_is_dual60": bool(dual60[0]),
                "top_pos": [{"residue": k, "mean_eps4": round(v, 4)} for k, v in prot_sorted_pos[:4]],
                "top_neg": [{"residue": k, "mean_eps4": round(v, 4)} for k, v in prot_sorted_neg[:4]],
                "protein_only_top_pos": [{"residue": k, "mean_eps4": round(v, 4)} for k, v in prot_sorted_pos],
                "protein_only_top_neg": [{"residue": k, "mean_eps4": round(v, 4)} for k, v in prot_sorted_neg],
                "selected_solute_top_pos": [{"residue": k, "mean_eps4": round(v, 4)} for k, v in sol_sorted_pos],
                "selected_solute_top_neg": [{"residue": k, "mean_eps4": round(v, 4)} for k, v in sol_sorted_neg],
            }

        # Group B specific: SO(3) + Steric Excluded-Volume Reference + Grid Refinement + Actual MD Clash + BB/SC Split
        if rname in group_b_map:
            heavy_env_idx = np.array([
                i for i in range(top.n_atoms)
                if int(top.atom_res_idx_1based[i]) != 1041
                and not top.atom_names[i].strip().upper().startswith("H")
            ], dtype=np.int32)

            shells = {
                "proximal": dist <= 4.50,
                "inner": dist <= 4.15,
                "outer": (dist > 4.15) & (dist <= 4.50),
            }

            def eval_rot_grid(fidx: np.ndarray, r_mats: np.ndarray):
                unif_list = []
                s22_list, s24_list, s26_list = [], [], []
                f22_list, f24_list, f26_list = [], [], []
                md_free22, md_free24, md_free26 = 0, 0, 0
                M_grid = r_mats.shape[0]
                for t in fidx:
                    p_fe = xyz[t, ia_fe]
                    p_c = xyz[t, ib_c]
                    v_o1 = xyz[t, ic_o1] - p_c
                    v_o2 = xyz[t, ic_o2] - p_c
                    ro1 = np.einsum("mij,j->mi", r_mats, v_o1)
                    ro2 = np.einsum("mij,j->mi", r_mats, v_o2)
                    v_cfe = p_fe - p_c
                    u_cfe = v_cfe / max(float(np.linalg.norm(v_cfe)), 1e-12)
                    c1 = np.einsum("mi,i->m", ro1, u_cfe) / np.maximum(np.linalg.norm(ro1, axis=1), 1e-12)
                    c2 = np.einsum("mi,i->m", ro2, u_cfe) / np.maximum(np.linalg.norm(ro2, axis=1), 1e-12)
                    geom_ok = (np.abs(c1) <= 0.5) & (np.abs(c2) <= 0.5)
                    unif_list.append(float(np.mean(geom_ok)))

                    env_xyz = xyz[t, heavy_env_idx]
                    near_mask = np.sum((env_xyz - p_c[None, :]) ** 2, axis=1) <= 36.0
                    near_xyz = env_xyz[near_mask]
                    if len(near_xyz) > 0:
                        # Actual MD conformation oxygen min distance to heavy env atoms
                        md_d1 = float(np.min(np.sum((xyz[t, ic_o1][None, :] - near_xyz) ** 2, axis=1)))
                        md_d2 = float(np.min(np.sum((xyz[t, ic_o2][None, :] - near_xyz) ** 2, axis=1)))
                        md_min_d = math.sqrt(min(md_d1, md_d2))
                        # Rotated orientations
                        p_o1 = p_c[None, :] + ro1
                        p_o2 = p_c[None, :] + ro2
                        d2_1 = np.min(np.sum((p_o1[:, None, :] - near_xyz[None, :, :]) ** 2, axis=2), axis=1)
                        d2_2 = np.min(np.sum((p_o2[:, None, :] - near_xyz[None, :, :]) ** 2, axis=2), axis=1)
                        min_d = np.sqrt(np.minimum(d2_1, d2_2))
                    else:
                        md_min_d = 10.0
                        min_d = np.full(M_grid, 10.0)
                    if md_min_d >= 2.2:
                        md_free22 += 1
                    if md_min_d >= 2.4:
                        md_free24 += 1
                    if md_min_d >= 2.6:
                        md_free26 += 1
                    for cut, acc, facc in [
                        (2.2, s22_list, f22_list),
                        (2.4, s24_list, f24_list),
                        (2.6, s26_list, f26_list),
                    ]:
                        free = min_d >= cut
                        facc.append(float(np.mean(free)))
                        if np.any(free):
                            acc.append(float(np.mean(geom_ok[free])))
                return {
                    "unif_list": unif_list,
                    "s22": s22_list, "s24": s24_list, "s26": s26_list,
                    "f22": f22_list, "f24": f24_list, "f26": f26_list,
                    "md_free22": md_free22, "md_free24": md_free24, "md_free26": md_free26,
                }

            r_entry: Dict[str, Any] = {}
            for sname, smask in shells.items():
                fidx = np.where(smask)[0]
                n_s = len(fidx)
                n_h = int(np.sum(smask & dual60))
                if n_s == 0:
                    r_entry[sname] = {"n_shell": 0, "n_hits": 0, "obs_pass_pct": None}
                    continue
                res576 = eval_rot_grid(fidx, rot_mats_576)
                entry_s: Dict[str, Any] = {
                    "n_shell": n_s,
                    "n_hits": n_h,
                    "obs_pass_pct": round(100.0 * n_h / n_s, 2),
                    "uniform_so3_pass_pct": round(100.0 * float(np.mean(res576["unif_list"])), 2),
                    "steric_2p2A_free_orient_pct": round(100.0 * float(np.mean(res576["f22"])), 2),
                    "steric_2p4A_free_orient_pct": round(100.0 * float(np.mean(res576["f24"])), 2),
                    "steric_2p6A_free_orient_pct": round(100.0 * float(np.mean(res576["f26"])), 2),
                    "steric_2p2A_ref_pass_pct": round(100.0 * float(np.mean(res576["s22"])), 2) if res576["s22"] else None,
                    "steric_2p4A_ref_pass_pct": round(100.0 * float(np.mean(res576["s24"])), 2) if res576["s24"] else None,
                    "steric_2p6A_ref_pass_pct": round(100.0 * float(np.mean(res576["s26"])), 2) if res576["s26"] else None,
                    "n_clash_free_frames_2p2A": len(res576["s22"]),
                    "n_clash_free_frames_2p4A": len(res576["s24"]),
                    "n_clash_free_frames_2p6A": len(res576["s26"]),
                    "obs_md_clash_free_pct_2p2A": round(100.0 * res576["md_free22"] / n_s, 2),
                    "obs_md_clash_free_pct_2p4A": round(100.0 * res576["md_free24"] / n_s, 2),
                    "obs_md_clash_free_pct_2p6A": round(100.0 * res576["md_free26"] / n_s, 2),
                }
                if sname == "outer":
                    res2304 = eval_rot_grid(fidx, rot_mats_2304)
                    resrand = eval_rot_grid(fidx, rot_mats_rand)
                    entry_s["grid2304_uniform_so3_pass_pct"] = round(100.0 * float(np.mean(res2304["unif_list"])), 2)
                    entry_s["grid2304_steric_2p4A_ref_pass_pct"] = round(100.0 * float(np.mean(res2304["s24"])), 2) if res2304["s24"] else None
                    entry_s["rand2000_steric_2p4A_ref_pass_pct"] = round(100.0 * float(np.mean(resrand["s24"])), 2) if resrand["s24"] else None
                r_entry[sname] = entry_s
            rot_ref_out[rname] = r_entry

            # Backbone vs Side-Chain LEF split for pos192 (Amber res 192), pos70 (Amber res 67)
            res_splits = {}
            for tag, res_id in [("pos192", 192), ("pos70", 67)]:
                s_r, e_r = top.residue_atom_range(res_id)
                bb_i = np.array([i for i in range(s_r, e_r) if top.atom_names[i].strip().upper() in BACKBONE_NAMES], dtype=np.int32)
                sc_i = np.array([i for i in range(s_r, e_r) if top.atom_names[i].strip().upper() not in BACKBONE_NAMES], dtype=np.int32)
                tot_i = np.arange(s_r, e_r, dtype=np.int32)
                res_splits[tag] = {"resname": top.residue_labels[res_id - 1]}
                for sname, smask in [("all_hits", dual60_clean_prot), ("inner_hits", (dist <= 4.15) & dual60_clean_prot), ("outer_hits", (dist > 4.15) & dual60_clean_prot)]:
                    v_tot = calc_subset_field(tot_i, smask)
                    v_bb = calc_subset_field(bb_i, smask)
                    v_sc = calc_subset_field(sc_i, smask)
                    res_splits[tag][sname] = {
                        "n": len(v_tot),
                        "whole_mean": round(float(np.mean(v_tot)), 3) if v_tot else None,
                        "bb_mean": round(float(np.mean(v_bb)), 3) if v_bb else None,
                        "sc_mean": round(float(np.mean(v_sc)), 3) if v_sc else None,
                    }
            bb_sc_out[rname] = res_splits

    return {
        "rotational_null_group_b": rot_ref_out,
        "bb_sc_3u7q_group_b": bb_sc_out,
        "unified_3u7q_runs": unified_u7q,
        "u7q_dual60_top_residues": top_res_out,
    }


def audit_2b_pla2g15_bb_sc() -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    pla_runs = ["PLA2G15_DPG_md1", "PLA2G15_R22_md1", "PLA2G15_B23_md1", "PLA2G15_B23_md2"]
    # Mature/model residue index -> full-length precursor residue index (+33 offset)
    target_res = {
        "ASH13": (13, "Asp46"),
        "MET166": (166, "Met199"),
        "ASP327": (327, "Asp360"),
        "HID359": (359, "His392"),
        "ARG214": (214, "Arg247"),
        "HIE164": (164, "His197"),
    }
    scale = core.EFIELD_E_A2_TO_MV_CM / 4.0
    cfg = tomllib.loads((WORK / "code" / "configs" / "benchmark_v1_1.toml").read_text(encoding="utf-8"))

    for sid in pla_runs:
        edir = WORK / "benchmark_v1_1" / "exports" / sid
        top, xyz = load_solute(edir)
        nf = xyz.shape[0]
        scfg = [s for s in cfg["systems"] if s["id"] == sid][0]
        excl = da.expand_residue_spec(scfg["lef_exclude_residues"])
        c_ax = [a for a in scfg["lef_axes"] if a["name"] == "carbonyl_C_to_O"][0]
        ia = top.resolve_atom(c_ax["res_a"], c_ax["atom_a"])  # carbonyl C
        ib = top.resolve_atom(c_ax["res_b"], c_ax["atom_b"])  # carbonyl O

        env_idx = np.array([i for i in range(top.n_atoms) if int(top.atom_res_idx_1based[i]) not in excl], dtype=np.int32)
        clean = np.ones(nf, dtype=bool)
        for t in range(nf):
            pm = 0.5 * (xyz[t, ia] + xyz[t, ib])
            d2 = np.sum((xyz[t, env_idx] - pm[None, :]) ** 2, axis=1)
            if np.any(d2 < 2.25):
                clean[t] = False
        fidx = np.where(clean)[0]

        def mean_proj(aidx: np.ndarray) -> float:
            if len(aidx) == 0:
                return 0.0
            q = top.charges_e[aidx]
            vals = []
            for t in fidx:
                pa, pb = xyz[t, ia], xyz[t, ib]
                pm = 0.5 * (pa + pb)
                u = (pb - pa) / max(float(np.linalg.norm(pb - pa)), 1e-12)
                rv = pm[None, :] - xyz[t, aidx]
                r2 = np.sum(rv * rv, axis=1)
                ir3 = 1.0 / (r2 * np.sqrt(r2))
                vals.append(float(np.dot(scale * np.sum((q * ir3)[:, None] * rv, axis=0), u)))
            return float(np.mean(vals))

        tot_mean = mean_proj(env_idx)
        res_info = {}
        six_sum = 0.0
        for label, (rid, precursor_label) in target_res.items():
            sr, er = top.residue_atom_range(rid)
            tot_i = np.arange(sr, er, dtype=np.int32)
            bb_i = np.array([i for i in range(sr, er) if top.atom_names[i].strip().upper() in BACKBONE_NAMES], dtype=np.int32)
            nh_i = np.array([i for i in range(sr, er) if top.atom_names[i].strip().upper() in NH_AMIDE_NAMES], dtype=np.int32)
            caco_i = np.array([i for i in range(sr, er) if top.atom_names[i].strip().upper() in CA_CO_BB_NAMES], dtype=np.int32)
            sc_i = np.array([i for i in range(sr, er) if top.atom_names[i].strip().upper() not in BACKBONE_NAMES], dtype=np.int32)
            wm = mean_proj(tot_i)
            bm = mean_proj(bb_i)
            nhm = mean_proj(nh_i)
            cacom = mean_proj(caco_i)
            sm = mean_proj(sc_i)
            six_sum += wm
            entry_r: Dict[str, Any] = {
                "amber_res": f"{top.residue_labels[rid - 1]}{rid}",
                "precursor_res": precursor_label,
                "whole_mean": round(wm, 4),
                "bb_mean": round(bm, 4),
                "bb_nh_amide_mean": round(nhm, 4),
                "bb_ca_co_mean": round(cacom, 4),
                "sc_mean": round(sm, 4),
                "q_nh_sum_e": round(float(np.sum(top.charges_e[nh_i])), 4),
                "q_caco_sum_e": round(float(np.sum(top.charges_e[caco_i])), 4),
            }
            if rid in (13, 166):
                i_n = top.resolve_atom(rid, "N")
                h_candidates = [i for i in range(sr, er) if top.atom_names[i].strip().upper() in ("H", "HN")]
                d_no = da.distances_series(xyz, i_n, ib)[fidx]
                entry_r["mean_d_N_Ocarb_A"] = round(float(np.mean(d_no)), 3)
                entry_r["pct_d_N_Ocarb_le_3p5A"] = round(100.0 * float(np.mean(d_no <= 3.5)), 2)
                if h_candidates:
                    d_ho = da.distances_series(xyz, h_candidates[0], ib)[fidx]
                    entry_r["mean_d_H_Ocarb_A"] = round(float(np.mean(d_ho)), 3)
            res_info[label] = entry_r
        out[sid] = {
            "n_clean": int(len(fidx)),
            "numbering_offset_to_precursor": 33,
            "total_included_mean": round(tot_mean, 4),
            "six_selected_sum": round(six_sum, 4),
            "other_included_residues_mean": round(tot_mean - six_sum, 4),
            "residues": res_info,
        }
    return out


def audit_4_ispetase_stages() -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    pet_root = WORK / "external_petase"
    for var in ["WT", "ThermoPETase", "DuraPETase", "FAST_PETase"]:
        prm = pet_root / "systems" / var / f"{var}_solv.prmtop"
        inp = pet_root / "systems" / var / f"{var}_solv.inpcrd"
        top = da.parse_amber_prmtop(prm)
        _, e_sol = top.residue_atom_range(257)
        ia_og = top.resolve_atom(127, "OG")
        ib_c09 = top.resolve_atom(257, "C09")
        ic_o10 = top.resolve_atom(257, "O10")

        def geom_from_xyz(c: np.ndarray, idx_og: int = ia_og, idx_c: int = ib_c09, idx_o: int = ic_o10) -> Dict[str, Any]:
            p_og, p_c, p_o = c[idx_og], c[idx_c], c[idx_o]
            d = float(np.linalg.norm(p_c - p_og))
            v1 = p_og - p_c
            v2 = p_o - p_c
            cos_a = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
            ang = math.degrees(math.acos(max(-1.0, min(1.0, cos_a))))
            return {
                "d_OG_C09_A": round(d, 3),
                "ang_OG_C09_O10_deg": round(ang, 2),
                "strict_nac_3p5_90_120": bool((d <= 3.5) and (90.0 <= ang <= 120.0)),
            }

        md_dir = pet_root / "md_runs" / var
        stages = [
            ("initial_solv_inpcrd", inp),
            ("min1_rst7", md_dir / "min1.rst7"),
            ("min2_rst7", md_dir / "min2.rst7"),
            ("heat_rst7", md_dir / "heat.rst7"),
            ("eq1a_rst7", md_dir / "eq1a.rst7"),
            ("eq1_rst7", md_dir / "eq1.rst7"),
            ("eq2_rst7", md_dir / "eq2.rst7"),
        ]
        s_dict: Dict[str, Any] = {}
        for sname, spath in stages:
            if spath.exists():
                c = read_rst7_coords(spath, e_sol)
                s_dict[sname] = geom_from_xyz(c)
            else:
                s_dict[sname] = None
        # Imaged production frame 0 and final frame from cpptraj autoimaged export
        exp_dir = pet_root / "analysis_v1" / "exports" / f"IsPETase_{var}"
        if (exp_dir / "stripped.prmtop").exists():
            etop, exyz = load_solute(exp_dir)
            e_og = etop.resolve_atom(127, "OG")
            e_c09 = etop.resolve_atom(257, "C09")
            e_o10 = etop.resolve_atom(257, "O10")
            s_dict["prod_frame0"] = geom_from_xyz(exyz[0], e_og, e_c09, e_o10)
            s_dict["prod_end_50ns_imaged"] = geom_from_xyz(exyz[-1], e_og, e_c09, e_o10)
        with netcdf_file(str(md_dir / "prod_50ns.nc"), "r", mmap=False) as nc:
            c0_raw = np.array(nc.variables["coordinates"][0, :e_sol, :], dtype=np.float64)
        s_dict["prod_frame0_unimaged_raw"] = geom_from_xyz(c0_raw)
        if (md_dir / "prod_50ns.rst7").exists():
            cf = read_rst7_coords(md_dir / "prod_50ns.rst7", e_sol)
            s_dict["prod_end_50ns_rst7"] = geom_from_xyz(cf)
        out[var] = s_dict
    return out


def audit_5_attempts_and_water10() -> Dict[str, Any]:
    e2_root = pathlib.Path("/public/home/jbyin/amber26/protein/3U7Q/E2")
    inv: Dict[str, Any] = {}

    # Also fingerprint retained Group B & Group A runs so we can map every retained trajectory
    # unambiguously to its exact archival source file!
    retained_fps: Dict[str, Tuple[int, float, float, float]] = {}
    retained_d_series: Dict[str, np.ndarray] = {}
    ret_dirs = {
        "V70A_data_md1": WORK / "3u7q_retained_audit" / "V70A_data_md1",
        "V70A_data_md2": WORK / "3u7q_retained_audit" / "V70A_data_md2",
        "V70A_data_md3": WORK / "3u7q_retained_audit" / "V70A_data_md3",
        "H195Q_data_md1": WORK / "3u7q_retained_audit" / "H195Q_data_md1",
        "H195Q_data_md2": WORK / "3u7q_retained_audit" / "H195Q_data_md2",
        "H195Q_data_md3": WORK / "3u7q_retained_audit" / "H195Q_data_md3",
        "DM_data_md1": WORK / "3u7q_retained_audit" / "DM_data_md1",
        "DM_data_md2": WORK / "3u7q_retained_audit" / "DM_data_md2",
        "DM_data_md3": WORK / "3u7q_retained_audit" / "DM_data_md3",
        "3U7Q_E2_A67_md1": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_A67_md1",
        "3U7Q_E2_A67_md2": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_A67_md2",
        "3U7Q_E2_A67_md3": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_A67_md3",
        "3U7Q_E2_Q192_md1": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_Q192_md1",
        "3U7Q_E2_Q192_unfilt_md2": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_Q192_unfilt_md2",
        "3U7Q_E2_Q192_unfilt_md3": WORK / "benchmark_v1_1" / "exports" / "3U7Q_E2_Q192_unfilt_md3",
    }
    for rk, rdir in ret_dirs.items():
        if (rdir / "stripped.prmtop").exists():
            rtop, rxyz = load_solute(rdir)
            ia = rtop.resolve_atom(1027, "FE")
            ib = rtop.resolve_atom(1041, "C")
            d_ser = da.distances_series(rxyz, ia, ib)
            retained_d_series[rk] = d_ser
            retained_fps[rk] = (
                int(len(d_ser)),
                round(float(d_ser[0]), 3),
                round(float(d_ser[len(d_ser) // 2]), 3),
                round(float(d_ser[-1]), 3),
            )

    for vdir_name in ["mutate_Ala", "mutate_Gln", "double_mutate"]:
        vdir = e2_root / vdir_name
        if not vdir.exists():
            continue
        prm = vdir / "3u7q_solv.prmtop"
        vtop = da.parse_amber_prmtop(prm)
        s_co2, e_co2 = vtop.residue_atom_range(1041)
        oxy = [a for a in vtop.atom_names[s_co2:e_co2] if a.upper().startswith("O")]
        ia_fe = vtop.resolve_atom(1027, "FE")
        ib_c = vtop.resolve_atom(1041, "C")
        ic_o1 = vtop.resolve_atom(1041, oxy[0])
        ic_o2 = vtop.resolve_atom(1041, oxy[1])
        atom4 = [ia_fe, ib_c, ic_o1, ic_o2]
        min4 = min(atom4)
        nspan4 = max(atom4) - min4 + 1
        rel4 = [a - min4 for a in atom4]

        def inspect_nc(nc_path: pathlib.Path, rel_label: str) -> Dict[str, Any]:
            try:
                f = netcdf_file(str(nc_path), "r", mmap=True)
                coords_var = f.variables["coordinates"]
                nf = int(coords_var.data.shape[0])
                if nf <= 0:
                    del coords_var
                    f.close()
                    return {"relpath": rel_label, "frames": 0, "ns": 0.0, "matches_retained": []}
                s0, s1 = int(coords_var.data.strides[0]), int(coords_var.data.strides[1])
                dt = coords_var.data.dtype
                mm_arr = np.frombuffer(f._mm, dtype=np.uint8)
                base_off = int(coords_var.data.__array_interface__["data"][0] - mm_arr.__array_interface__["data"][0])
                del coords_var, mm_arr
                f.close()

                full_read = (nf >= 2000) or (nf in (724, 1806))
                if full_read:
                    f_indices = list(range(nf))
                else:
                    f_indices = sorted(set(range(min(50, nf))) | {nf // 2} | set(range(max(0, nf - 15), nf)))

                fd = os.open(str(nc_path), os.O_RDONLY)
                try:
                    if hasattr(os, "posix_fadvise") and hasattr(os, "POSIX_FADV_RANDOM"):
                        os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_RANDOM)
                    nbytes = nspan4 * 12
                    atom_byte_off = min4 * s1
                    buf = b"".join(os.pread(fd, nbytes, base_off + t * s0 + atom_byte_off) for t in f_indices)
                finally:
                    os.close(fd)
                span_arr = np.frombuffer(buf, dtype=dt).reshape(len(f_indices), nspan4, 3).astype(np.float64)
                c4 = span_arr[:, rel4, :]
            except Exception:
                return {"relpath": rel_label, "frames": -1, "ns": None, "matches_retained": []}
            idx_map = {t: i for i, t in enumerate(f_indices)}
            fe, cc, o1, o2 = c4[:, 0, :], c4[:, 1, :], c4[:, 2, :], c4[:, 3, :]
            d_c = np.linalg.norm(cc - fe, axis=1)
            d_o1 = np.linalg.norm(o1 - fe, axis=1)
            d_o2 = np.linalg.norm(o2 - fe, axis=1)
            d_min3 = np.minimum(d_c, np.minimum(d_o1, d_o2))
            v_cfe = fe - cc
            u_cfe = v_cfe / np.maximum(np.linalg.norm(v_cfe, axis=1, keepdims=True), 1e-12)
            vo1 = o1 - cc
            vo2 = o2 - cc
            cos1 = np.sum(vo1 * u_cfe, axis=1) / np.maximum(np.linalg.norm(vo1, axis=1), 1e-12)
            cos2 = np.sum(vo2 * u_cfe, axis=1) / np.maximum(np.linalg.norm(vo2, axis=1), 1e-12)
            dual60 = (d_c <= 4.50) & (np.abs(cos1) <= 0.5) & (np.abs(cos2) <= 0.5)
            prox = d_c <= 4.50
            exit9_idx = np.flatnonzero(d_min3 > 9.0)
            exit9_ns = round(float((f_indices[int(exit9_idx[0])] + 1) * 0.1), 1) if len(exit9_idx) > 0 else None
            fp_here = (
                nf,
                round(float(d_c[idx_map[0]]), 3),
                round(float(d_c[idx_map[nf // 2]]), 3),
                round(float(d_c[idx_map[nf - 1]]), 3),
            )
            matched_retained = [rk for rk, rfp in retained_fps.items() if rfp == fp_here]
            full_matched: List[str] = []
            max_series_diffs: Dict[str, float] = {}
            coord4_sha = None
            if full_read:
                coord4_sha = hashlib.sha256(np.ascontiguousarray(c4.astype(np.float32)).tobytes()).hexdigest()[:16]
                for rk, r_ser in retained_d_series.items():
                    if len(r_ser) == nf:
                        mdiff = float(np.max(np.abs(d_c - r_ser)))
                        if mdiff < 5e-4:
                            full_matched.append(rk)
                            max_series_diffs[rk] = round(mdiff, 6)

            st_nc = nc_path.stat()
            mtime_iso = datetime.datetime.fromtimestamp(st_nc.st_mtime).strftime("%Y-%m-%d %H:%M:%S")
            w20 = min(20, nf)
            w50 = min(50, nf)
            return {
                "relpath": rel_label,
                "file_bytes": int(st_nc.st_size),
                "mtime_iso": mtime_iso,
                "frames": nf,
                "ns": round(nf * 0.1, 1),
                "n_prox_4p5": int(np.sum(prox)) if full_read else None,
                "n_dual60": int(np.sum(dual60)) if full_read else None,
                "n_inner_le4p15": int(np.sum(dual60 & (d_c <= 4.15))) if full_read else None,
                "n_outer_4p15_4p50": int(np.sum(dual60 & (d_c > 4.15))) if full_read else None,
                "exited_gt9A": bool(len(exit9_idx) > 0),
                "observed_exit_gt9A_ns": exit9_ns,
                "final_d_min3_A": round(float(d_min3[-1]), 2),
                "reached_2ns": nf >= 20,
                "early_2ns_prox_frames": int(np.sum(prox[:w20])),
                "early_2ns_dual60_frames": int(np.sum(dual60[:w20])),
                "reached_5ns": nf >= 50,
                "early_5ns_prox_frames": int(np.sum(prox[:w50])),
                "early_5ns_dual60_frames": int(np.sum(dual60[:w50])),
                "matches_retained": matched_retained,
                "matches_retained_full_series": full_matched if full_read else None,
                "max_abs_dist_diff_all_frames_A": max_series_diffs if full_read else None,
                "coord4_all_frames_sha256_16": coord4_sha,
            }

        from concurrent.futures import ThreadPoolExecutor

        tasks_rec: List[Tuple[Optional[pathlib.Path], str]] = []
        # 1) Top-level md*.nc
        for p in sorted(vdir.glob("md*.nc")):
            if p.name in ("md0.nc", "md_eq1.nc", "md_eq2.nc"):
                continue
            tasks_rec.append((p, p.name))

        # 2) Top-level attempt_* folders (present in mutate_Ala and mutate_Gln)
        for a in sorted(vdir.glob("attempt*")):
            if not a.is_dir():
                continue
            anc = a / "md1.nc"
            tasks_rec.append((anc if anc.exists() else None, f"{a.name}/md1.nc" if anc.exists() else a.name))

        # 3) Subdirectories md* and attempt* inside md*
        for sub in sorted(vdir.glob("md*")):
            if not sub.is_dir():
                continue
            direct_nc = sub / "md1.nc"
            if direct_nc.exists():
                tasks_rec.append((direct_nc, f"{sub.name}/md1.nc"))
            att_dirs = sorted([a for a in sub.iterdir() if a.is_dir() and a.name.startswith("attempt")])
            for a in att_dirs:
                anc = a / "md1.nc"
                tasks_rec.append((anc if anc.exists() else None, f"{sub.name}/{a.name}/md1.nc" if anc.exists() else f"{sub.name}/{a.name}"))

        def _eval_task(item: Tuple[Optional[pathlib.Path], str]) -> Dict[str, Any]:
            p_nc, lbl = item
            if p_nc is None:
                return {"relpath": lbl, "frames": 0, "ns": 0.0, "note": "no_md1_nc", "matches_retained": []}
            return inspect_nc(p_nc, lbl)

        with ThreadPoolExecutor(max_workers=20) as pool:
            records = list(pool.map(_eval_task, tasks_rec))

        # 4) Retained data/md* folders
        data_dir = vdir / "data"
        ret_tasks: List[pathlib.Path] = []
        if data_dir.exists():
            for dm in sorted(data_dir.glob("md*")):
                if dm.is_dir():
                    for ncp in sorted(dm.glob("*.nc")):
                        ret_tasks.append(ncp)

        def _eval_ret(ncp: pathlib.Path) -> Dict[str, Any]:
            rec = inspect_nc(ncp, f"data/{ncp.parent.name}/{ncp.name}")
            rec["is_symlink"] = ncp.is_symlink()
            rec["target"] = os.readlink(ncp) if ncp.is_symlink() else None
            return rec

        with ThreadPoolExecutor(max_workers=9) as pool:
            retained_records = list(pool.map(_eval_ret, ret_tasks))

        pos_recs = [r for r in records if r.get("frames", 0) > 0]
        ge20_recs = [r for r in pos_recs if r["frames"] >= 20]
        ge2000_recs = [r for r in pos_recs if r["frames"] >= 2000]
        exits = [r["observed_exit_gt9A_ns"] for r in pos_recs if r.get("observed_exit_gt9A_ns") is not None]

        inv[vdir_name] = {
            "monitor_rule": "min(Fe2-C, Fe2-O, Fe2-O1) > 9.0 A polled every 300 s (0.1 ns/frame)",
            "n_attempt_entries": len(records),
            "n_readable_positive_trajs": len(pos_recs),
            "n_ge_2000_frames": len(ge2000_recs),
            "n_partial_1_to_1999": sum(1 for r in records if 0 < r["frames"] < 2000),
            "n_zero_or_missing": sum(1 for r in records if r["frames"] <= 0),
            "min_positive_frames": min([r["frames"] for r in pos_recs], default=None),
            "max_frames": max([r["frames"] for r in records], default=None),
            "n_triggered_gt9A_exit": len(exits),
            "median_first_exit_gt9A_ns_among_exited": round(float(np.median(exits)), 2) if exits else None,
            "early_2ns_census": {
                "n_trajs_reaching_2ns": len(ge20_recs),
                "n_trajs_with_any_prox_in_2ns": sum(1 for r in ge20_recs if r["early_2ns_prox_frames"] > 0),
                "n_trajs_with_any_dual60_in_2ns": sum(1 for r in ge20_recs if r["early_2ns_dual60_frames"] > 0),
                "mean_prox_pct_in_first_2ns": round(100.0 * float(np.mean([r["early_2ns_prox_frames"] / 20.0 for r in ge20_recs])), 2) if ge20_recs else None,
                "mean_dual60_pct_in_first_2ns": round(100.0 * float(np.mean([r["early_2ns_dual60_frames"] / 20.0 for r in ge20_recs])), 2) if ge20_recs else None,
            },
            "all_ge_2000_trajs": ge2000_recs,
            "retained_data_dirs": retained_records,
            "entries": records,
        }

    # 5B. Water-ablation summary, subset breakdown (all_clean=181 vs nac_clean=32 vs non_nac_clean=149),
    # and exact full-box <=8.0 A water oxygen counts on the 10 spot frames!
    wsum_path = WORK / "water_ablation" / "water_ablation_summary.json"
    wsum = json.loads(wsum_path.read_text(encoding="utf-8")) if wsum_path.exists() else []
    spot_details: Dict[str, Any] = {}
    water_subsets: Dict[str, Any] = {}
    water_subsets_po: Dict[str, Any] = {}
    import water_shell_lef_ablation as wsla

    for case in wsla.CASES:
        cid = case["id"]
        cdir = WORK / "water_ablation" / cid
        if not (cdir / "solute_wat40.prmtop").exists():
            continue
        top = da.parse_amber_prmtop(cdir / "solute_wat40.prmtop")
        with netcdf_file(str(cdir / "solute_wat40.nc"), "r", mmap=False) as nc:
            xyz = np.array(nc.variables["coordinates"][:], dtype=np.float64)
        nf = xyz.shape[0]
        spot_all = np.linspace(0, nf - 1, min(10, nf), dtype=int)
        ax = case["axis"]
        ia = wsla._resolve_by_spec(top, ax.get("res_a"), ax.get("resname_a"), ax["atom_a"])
        ib = wsla._resolve_by_spec(top, ax.get("res_b"), ax.get("resname_b"), ax["atom_b"])
        ncfg = case["nac"]
        nia = wsla._resolve_by_spec(top, ncfg.get("res_a"), ncfg.get("resname_a"), ncfg["atom_a"])
        nib = wsla._resolve_by_spec(top, ncfg.get("res_b"), ncfg.get("resname_b"), ncfg["atom_b"])
        wat_o = np.array([
            i for i in range(top.n_atoms)
            if top.residue_labels[int(top.atom_res_idx_1based[i]) - 1] in ("WAT", "HOH")
            and top.atom_names[i].strip() == "O"
        ], dtype=np.int32)

        # Subset breakdown (all_clean, nac_clean, non_nac_clean, bound_non_nac_clean, dissociated_clean)
        # Recompute exact per-frame no_wat / cut5 / cut8 / close40 fields on solute_wat40.nc
        excl_set = set(case.get("exclude_residues", []))
        excl_rnames = set(case.get("exclude_resnames", []))
        wat_res = {i + 1 for i, rn in enumerate(top.residue_labels) if rn in ("WAT", "HOH")}
        sol_env = np.array([
            i for i in range(top.n_atoms)
            if int(top.atom_res_idx_1based[i]) not in excl_set
            and int(top.atom_res_idx_1based[i]) not in wat_res
            and top.residue_labels[int(top.atom_res_idx_1based[i]) - 1] not in excl_rnames
        ], dtype=np.int32)
        prot_only_env = np.array([
            i for i in sol_env
            if top.residue_labels[int(top.atom_res_idx_1based[i]) - 1] in STANDARD_AA
        ], dtype=np.int32)
        wat_res_list = sorted(wat_res)
        wat_atom_ranges = [top.residue_atom_range(wr) for wr in wat_res_list]
        wat_o_by_mol = np.array([
            next(i for i in range(sr, er) if top.atom_names[i].strip() == "O")
            for sr, er in wat_atom_ranges
        ], dtype=np.int32)
        all_wat_atoms = np.array([i for sr, er in wat_atom_ranges for i in range(sr, er)], dtype=np.int32)

        d_nac_all = da.distances_series(xyz, nia, nib)
        if ncfg["mode"] == "dual_sym":
            nic1 = wsla._resolve_by_spec(top, ncfg.get("res_c"), ncfg.get("resname_c"), ncfg["atom_c1"])
            nic2 = wsla._resolve_by_spec(top, ncfg.get("res_c"), ncfg.get("resname_c"), ncfg["atom_c2"])
            a1 = da.angles_series_deg(xyz, nia, nib, nic1)
            a2 = da.angles_series_deg(xyz, nia, nib, nic2)
            is_nac = (d_nac_all <= ncfg["d_max"]) & (a1 >= ncfg["ang_min"]) & (a1 <= ncfg["ang_max"]) & (a2 >= ncfg["ang_min"]) & (a2 <= ncfg["ang_max"])
        else:
            nic = wsla._resolve_by_spec(top, ncfg.get("res_c"), ncfg.get("resname_c"), ncfg["atom_c"])
            a1 = da.angles_series_deg(xyz, nia, nib, nic)
            is_nac = (d_nac_all <= ncfg["d_max"]) & (a1 >= ncfg["ang_min"]) & (a1 <= ncfg["ang_max"])

        scale = core.EFIELD_E_A2_TO_MV_CM / 4.0
        clean_f = np.ones(nf, dtype=bool)
        ep_arr = np.zeros(nf, dtype=np.float64)
        e5_arr = np.zeros(nf, dtype=np.float64)
        e8_arr = np.zeros(nf, dtype=np.float64)
        e40_arr = np.zeros(nf, dtype=np.float64)
        epo_arr = np.zeros(nf, dtype=np.float64)
        epo5_arr = np.zeros(nf, dtype=np.float64)
        epo8_arr = np.zeros(nf, dtype=np.float64)
        epo40_arr = np.zeros(nf, dtype=np.float64)

        for t in range(nf):
            pa, pb = xyz[t, ia], xyz[t, ib]
            probe = pb if ax["probe_mode"] == "atom_b" else 0.5 * (pa + pb)
            od = np.linalg.norm(xyz[t, wat_o_by_mol] - probe[None, :], axis=1)
            idx5 = np.array([i for m_i, (sr, er) in enumerate(wat_atom_ranges) if od[m_i] <= 5.0 for i in range(sr, er)], dtype=np.int32)
            idx8 = np.array([i for m_i, (sr, er) in enumerate(wat_atom_ranges) if od[m_i] <= 8.0 for i in range(sr, er)], dtype=np.int32)
            # Clean check >= 1.5 A against solute + <=8.0 A water shell (exact match to water_shell_lef_ablation.py!)
            chk_idx = np.concatenate([sol_env, idx8]) if len(idx8) > 0 else sol_env
            if np.any(np.sum((xyz[t, chk_idx] - probe[None, :]) ** 2, axis=1) < 2.25):
                clean_f[t] = False
                continue
            u = (pb - pa) / max(float(np.linalg.norm(pb - pa)), 1e-12)

            def f_of(idx_arr: np.ndarray) -> float:
                if len(idx_arr) == 0:
                    return 0.0
                rv = probe[None, :] - xyz[t, idx_arr]
                r2 = np.sum(rv * rv, axis=1)
                ir3 = 1.0 / (r2 * np.sqrt(r2))
                return float(np.dot(scale * np.sum((top.charges_e[idx_arr] * ir3)[:, None] * rv, axis=0), u))

            ep = f_of(sol_env)
            epo = f_of(prot_only_env)
            ew5 = f_of(idx5)
            ew8 = f_of(idx8)
            ew40 = f_of(all_wat_atoms)
            ep_arr[t] = ep
            e5_arr[t] = ep + ew5
            e8_arr[t] = ep + ew8
            e40_arr[t] = ep + ew40
            epo_arr[t] = epo
            epo5_arr[t] = epo + ew5
            epo8_arr[t] = epo + ew8
            epo40_arr[t] = epo + ew40

        def sub_stats(m: np.ndarray, a_dry=ep_arr, a_5=e5_arr, a_8=e8_arr, a_40=e40_arr) -> Dict[str, Any]:
            n_m = int(np.sum(m))
            if n_m == 0:
                return {"n": 0}
            return {
                "n": n_m,
                "no_wat_med": round(float(np.median(a_dry[m])), 2),
                "cut5_med": round(float(np.median(a_5[m])), 2),
                "cut8_med": round(float(np.median(a_8[m])), 2),
                "close40_med": round(float(np.median(a_40[m])), 2),
                "no_wat_mean": round(float(np.mean(a_dry[m])), 2),
                "cut8_mean": round(float(np.mean(a_8[m])), 2),
            }

        water_subsets[cid] = {
            "n_total_stride": nf,
            "all_clean": sub_stats(clean_f),
            "nac_clean": sub_stats(clean_f & is_nac),
            "non_nac_clean": sub_stats(clean_f & (~is_nac)),
            "bound_non_nac_clean": sub_stats(clean_f & (~is_nac) & (d_nac_all <= 5.0)),
            "dissociated_gt5A_clean": sub_stats(clean_f & (d_nac_all > 5.0)),
        }
        water_subsets_po[cid] = {
            "n_total_stride": nf,
            "all_clean": sub_stats(clean_f, epo_arr, epo5_arr, epo8_arr, epo40_arr),
            "nac_clean": sub_stats(clean_f & is_nac, epo_arr, epo5_arr, epo8_arr, epo40_arr),
            "non_nac_clean": sub_stats(clean_f & (~is_nac), epo_arr, epo5_arr, epo8_arr, epo40_arr),
            "bound_non_nac_clean": sub_stats(clean_f & (~is_nac) & (d_nac_all <= 5.0), epo_arr, epo5_arr, epo8_arr, epo40_arr),
            "dissociated_gt5A_clean": sub_stats(clean_f & (d_nac_all > 5.0), epo_arr, epo5_arr, epo8_arr, epo40_arr),
        }

        # Exact full-box <=8.0 A water oxygen counts via 27-image periodic Wigner-Seitz minimum-image distances (zero cpptraj subprocess!)
        fullbox_le8_by_fi: Dict[int, int] = {}
        if cid == "3U7Q_E2_A67_md1" and pathlib.Path(case["topology"]).exists() and pathlib.Path(case["traj_files"][0]).exists():
            ftop = da.parse_amber_prmtop(pathlib.Path(case["topology"]))
            f_ib = wsla._resolve_by_spec(ftop, ax.get("res_b"), ax.get("resname_b"), ax["atom_b"])
            f_wato = np.array([
                i for i in range(ftop.n_atoms)
                if ftop.residue_labels[int(ftop.atom_res_idx_1based[i]) - 1] in ("WAT", "HOH")
                and ftop.atom_names[i].strip() == "O"
            ], dtype=np.int32)
            shifts27 = np.array([[ii, jj, kk] for ii in (-1, 0, 1) for jj in (-1, 0, 1) for kk in (-1, 0, 1)], dtype=np.float64)
            fnc = netcdf_file(str(case["traj_files"][0]), "r", mmap=True)
            f_vc = fnc.variables["coordinates"]
            f_vl = fnc.variables["cell_lengths"]
            f_va = fnc.variables["cell_angles"]
            for fi in spot_all:
                raw_t = int(fi * case["stride"])
                xyz_r = np.array(f_vc.data[raw_t], dtype=np.float64, copy=True)
                box_r = np.array(f_vl.data[raw_t], dtype=np.float64, copy=True)
                ang_r = np.array(f_va.data[raw_t], dtype=np.float64, copy=True)
                aa, bb, cc = box_r
                al, be, ga = np.radians(ang_r)
                ca_v, cb_v, cg_v = np.cos(al), np.cos(be), np.cos(ga)
                sg_v = np.sin(ga)
                cx_v = cc * cb_v
                cy_v = cc * (ca_v - cb_v * cg_v) / sg_v
                cz_v = np.sqrt(max(0.0, cc * cc - cx_v * cx_v - cy_v * cy_v))
                cell_m = np.array([[aa, 0.0, 0.0], [bb * cg_v, bb * sg_v, 0.0], [cx_v, cy_v, cz_v]])
                inv_cell_m = np.linalg.inv(cell_m)
                dr_w = xyz_r[f_wato] - xyz_r[f_ib][None, :]
                df0 = (dr_w @ inv_cell_m)
                df0 -= np.round(df0)
                cand = df0[np.sum(df0 * df0, axis=1) < 0.1]
                d_cart = np.min(np.linalg.norm((cand[:, None, :] + shifts27[None, :, :]) @ cell_m, axis=2), axis=1)
                fullbox_le8_by_fi[int(fi)] = int(np.sum(d_cart <= 8.0))
            del f_vc, f_vl, f_va
            fnc.close()

        rows = []
        for fi in spot_all:
            pa, pb = xyz[fi, ia], xyz[fi, ib]
            probe = pb if ax["probe_mode"] == "atom_b" else 0.5 * (pa + pb)
            d_nac = float(np.linalg.norm(xyz[fi, nib] - xyz[fi, nia]))
            w_dists = np.linalg.norm(xyz[fi, wat_o] - probe[None, :], axis=1)
            n_le8 = int(np.sum(w_dists <= 8.0))
            max_w40_d = float(np.max(w_dists)) if len(w_dists) > 0 else 0.0
            row_d: Dict[str, Any] = {
                "frame_0based": int(fi),
                "raw_traj_frame_0based": int(fi * case["stride"]),
                "quarter": f"Q{min(4, int(fi * 4 // nf) + 1)}",
                "d_nac_A": round(d_nac, 3),
                "state": "bound_le5A" if d_nac <= 5.0 else "dissociated_gt5A",
                "n_close40_le8A": n_le8,
                "farthest_of_40_wat_A": round(max_w40_d, 3),
                "potentially_truncated_at_8A": bool(n_le8 == 40 and max_w40_d <= 8.0),
            }
            if int(fi) in fullbox_le8_by_fi:
                row_d["n_fullbox_le8A"] = fullbox_le8_by_fi[int(fi)]
                row_d["n_truncated_le8A"] = max(0, fullbox_le8_by_fi[int(fi)] - n_le8)
            rows.append(row_d)
        spot_details[cid] = rows

    return {
        "attempt_inventory": inv,
        "water_ablation_summary": wsum,
        "water_subset_breakdown": water_subsets,
        "water_subset_breakdown_protein_only": water_subsets_po,
        "water_spot10_details": spot_details,
    }


def audit_6_aox1_details() -> Dict[str, Any]:
    """Self-contained AOX1 quarter occupancies, Frame-0 status, paired E2M_tail 2-hit fields,
    and same-frame mean vs median cofactor offsets."""
    aox_ids = [
        "AOX1_ERL_md1", "AOX1_E2M_md1", "AOX1_ETH_md1",
        "AOX1_ERL_tail_md1", "AOX1_E2M_tail_md1", "AOX1_ETH_tail_md1",
    ]
    quarters_out: Dict[str, List[float]] = {}
    tail_details: Dict[str, Any] = {}
    scale = core.EFIELD_E_A2_TO_MV_CM / 4.0

    for sid in aox_ids:
        edir = WORK / "benchmark_v1_1" / "exports" / sid
        top, xyz = load_solute(edir)
        nf = xyz.shape[0]
        iso = top.resolve_atom(2682, "SO")
        ior = top.resolve_atom(2682, "OR")

        if "_tail_" not in sid:
            ic2 = top.resolve_atom(2685, "C2")
            d_c2_or = da.distances_series(xyz, ic2, ior)
            if "E2M" in sid:
                ic2m = top.resolve_atom(2685, "C2M")
                d_h = da.distances_series(xyz, ic2m, iso)
                nac = (d_c2_or <= 4.0) & (d_h <= 3.5)
            else:
                ih2 = top.resolve_atom(2685, "H2")
                d_h = da.distances_series(xyz, ih2, iso)
                ang = da.angles_series_deg(xyz, ic2, ih2, iso)
                nac = (d_c2_or <= 4.0) & (d_h <= 3.5) & (ang >= 110.0)
        else:
            icet = top.resolve_atom(2685, "CET")
            icin = top.resolve_atom(2685, "CIN")
            d_cet = da.distances_series(xyz, icet, iso)
            ang = da.angles_series_deg(xyz, iso, icet, icin)
            nac = (d_cet <= 4.0) & (ang >= 90.0) & (ang <= 145.0)

        q_splits = np.array_split(nac, 4)
        quarters_out[sid] = [round(100.0 * float(np.mean(qs)), 2) for qs in q_splits]

        if "_tail_" in sid:
            icet = top.resolve_atom(2685, "CET")
            excl_cof_incl = {2682, 2684, 2685}
            non_aa = {r + 1 for r, rn in enumerate(top.residue_labels) if rn not in STANDARD_AA}
            excl_prot_only = excl_cof_incl | non_aa
            idx_cof = np.array([i for i in range(top.n_atoms) if int(top.atom_res_idx_1based[i]) not in excl_cof_incl], dtype=np.int32)
            idx_prot = np.array([i for i in range(top.n_atoms) if int(top.atom_res_idx_1based[i]) not in excl_prot_only], dtype=np.int32)

            hit_frames = np.where(nac)[0]
            mid_cof, mid_prot, cet_cof, cet_prot = [], [], [], []
            per_hit_records = []
            for t in hit_frames:
                pa, pb = xyz[t, iso], xyz[t, icet]
                u = (pb - pa) / max(float(np.linalg.norm(pb - pa)), 1e-12)
                pm = 0.5 * (pa + pb)

                def eval_at(pr: np.ndarray, env_i: np.ndarray) -> Optional[float]:
                    rv = pr[None, :] - xyz[t, env_i]
                    r2 = np.sum(rv * rv, axis=1)
                    if np.any(r2 < 2.25):
                        return None
                    ir3 = 1.0 / (r2 * np.sqrt(r2))
                    return float(np.dot(scale * np.sum((top.charges_e[env_i] * ir3)[:, None] * rv, axis=0), u))

                mc = eval_at(pm, idx_cof)
                mp = eval_at(pm, idx_prot)
                cc = eval_at(pb, idx_cof)
                cp = eval_at(pb, idx_prot)
                if mc is not None and mp is not None:
                    mid_cof.append(mc)
                    mid_prot.append(mp)
                if cc is not None and cp is not None:
                    cet_cof.append(cc)
                    cet_prot.append(cp)
                if len(hit_frames) <= 5:
                    per_hit_records.append({
                        "frame_0based": int(t),
                        "frame_1based": int(t + 1),
                        "mid_with_cof": round(mc, 4) if mc is not None else None,
                        "mid_prot_only": round(mp, 4) if mp is not None else None,
                        "cet_with_cof": round(cc, 4) if cc is not None else None,
                        "cet_prot_only": round(cp, 4) if cp is not None else None,
                    })

            mc_arr, mp_arr = np.array(mid_cof), np.array(mid_prot)
            cc_arr, cp_arr = np.array(cet_cof), np.array(cet_prot)
            tail_details[sid] = {
                "n_frames": int(nf),
                "n_hits": int(len(hit_frames)),
                "frame0_is_nac": bool(nac[0]),
                "mid_with_cof_med": round(float(np.median(mc_arr)), 4),
                "mid_prot_only_med": round(float(np.median(mp_arr)), 4),
                "mid_same_frame_cof_shift_mean": round(float(np.mean(mc_arr - mp_arr)), 4),
                "mid_same_frame_cof_shift_med": round(float(np.median(mc_arr - mp_arr)), 4),
                "mid_diff_of_medians": round(float(np.median(mc_arr) - np.median(mp_arr)), 4),
                "mid_with_cof_pct_pos": round(100.0 * float(np.mean(mc_arr > 0)), 2),
                "mid_prot_only_pct_pos": round(100.0 * float(np.mean(mp_arr > 0)), 2),
                "cet_with_cof_med": round(float(np.median(cc_arr)), 4),
                "cet_prot_only_med": round(float(np.median(cp_arr)), 4),
                "cet_same_frame_cof_shift_mean": round(float(np.mean(cc_arr - cp_arr)), 4),
                "cet_same_frame_cof_shift_med": round(float(np.median(cc_arr - cp_arr)), 4),
                "cet_diff_of_medians": round(float(np.median(cc_arr) - np.median(cp_arr)), 4),
                "per_hit_records": per_hit_records if per_hit_records else None,
            }

    return {"aox1_quarters": quarters_out, "aox1_tail_details": tail_details}


def main() -> int:
    t0 = time.time()
    out: Dict[str, Any] = {}
    print("[1/5] Running 3U7Q SO(3)/steric rotational reference, grid refinement, actual-MD clash, BB/SC split & TOML-reconciled dual-O audit...", flush=True)
    out.update(audit_1_and_2_and_3_3u7q())
    print(f"      Done ({time.time() - t0:.1f}s)", flush=True)

    print("[2/5] Running PLA2G15 backbone (NH amide vs CA/C=O) vs side-chain & Other-residue closure audit...", flush=True)
    out["bb_sc_pla2g15"] = audit_2b_pla2g15_bb_sc()
    print(f"      Done ({time.time() - t0:.1f}s)", flush=True)

    print("[3/5] Running IsPETase 8-stage pre-MD & production (imaged + raw) geometry audit...", flush=True)
    out["ispetase_stages"] = audit_4_ispetase_stages()
    print(f"      Done ({time.time() - t0:.1f}s)", flush=True)

    print("[4/5] Auditing 3U7Q attempt directories, retained fingerprint mapping, early-window exits & water-ablation subsets...", flush=True)
    out.update(audit_5_attempts_and_water10())
    print(f"      Done ({time.time() - t0:.1f}s)", flush=True)

    print("[5/5] Auditing AOX1 quarters, paired E2M_tail frames & mean vs median cofactor shifts...", flush=True)
    out.update(audit_6_aox1_details())
    print(f"      All done in {time.time() - t0:.1f}s!", flush=True)

    dest = WORK / "phase2_audits" / "audit_v23_blind_review.json"
    dest.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[SAVED] {dest} ({dest.stat().st_size} bytes)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
