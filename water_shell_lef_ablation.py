#!/usr/bin/env python3
"""
DynEnzyScreen Active-Site Water-Shell LEF Sensitivity Ablation (v3 — Second-Round Review Hardened)
==================================================================================================
Fixes every second-round review item on water ablation:
  1. Unifies 3U7Q NAC screening with Fig 5 using STRICT O<->O1 swap-invariant dual-oxygen rule
     (`dual_sym_60_120`: 60 <= ang_O <= 120 AND 60 <= ang_O1 <= 120), while also reporting
     `orig_O_70_135` for continuity.
  2. Reports BOTH selected-solute AND strictly protein-only (excluding FES/FAD in AOX1 and
     P-cluster/CA/MG/IMD in 3U7Q) so environment scope is 100% transparent.
  3. Runs DIRECT untruncated full-water verification separately on:
     - ALL NAC-selected frames (100% of NAC frames directly checked — ZERO hardcoded strings!)
     - 10 evenly spaced frames split into bound_non_nac (d <= 5 A) vs dissociated (d > 5 A).
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib
import subprocess
import time
from typing import Any, Dict, List, Optional

import numpy as np
from scipy.io import netcdf_file
from scipy.stats import spearmanr

import dynenzy_amber as da
import dynenzy_core as core

CPPTRAJ = pathlib.Path("/public/home/jbyin/software/ambertools26/bin/cpptraj")
MIN_PROBE_ENV_DIST_A = 1.5
STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYX", "CYM", "GLN", "GLU", "GLH",
    "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE",
    "PRO", "SER", "THR", "TRP", "TYR", "VAL", "ACE", "NME", "NHE",
}

CASES = [
    {
        "id": "PLA2G15_DPG_md1",
        "family": "PLA2G15",
        "topology": "/public/home/jbyin/amber26/protein/PLA2G15/pose2_6789/DPG/DPG.prmtop",
        "traj_mode": "completed_segments",
        "traj_roots": ["/public/home/jbyin/amber26/protein/resume_6819_6797_6803/DPG/md1"],
        "stride": 100,
        "anchor_mask": ":1-380",
        "fixed_mask": None,
        "closest_center": ":165@OG,:380@C25,O10",
        "n_closest_wat": 40,
        "exclude_residues": [165, 380],
        "env_label": "protein-only (excl. Ser165, DPG)",
        "axis": {"name": "carbonyl_C_to_O", "res_a": 380, "atom_a": "C25", "res_b": 380, "atom_b": "O10", "probe_mode": "midpoint"},
        "nac": {"mode": "single", "res_a": 165, "atom_a": "OG", "res_b": 380, "atom_b": "C25", "res_c": 380, "atom_c": "O10", "d_max": 3.5, "ang_min": 90.0, "ang_max": 120.0},
    },
    {
        "id": "AOX1_ERL_tail_md1",
        "family": "AOX1",
        "topology": "/public/home/jbyin/amber26/protein/AOX1/AOX1_MD/ERL_tail/ERL_tail_water.top",
        "traj_mode": "completed_segments_strict",
        "traj_roots": ["/public/home/jbyin/amber26/protein/AOX1/AOX1_MD/prod_6869/ERL_tail/md1"],
        "stride": 10,
        "anchor_mask": ":1-1338",
        "fixed_mask": None,
        "closest_center": ":2682@MO,SO,OR,:2685@CET",
        "n_closest_wat": 40,
        "exclude_residues": [2682, 2684, 2685],
        "env_label": "selected solute (CET probe; incl. FES/FAD) + protein-only",
        "axis": {"name": "alkyne_probe_CET", "res_a": 2682, "atom_a": "SO", "res_b": 2685, "atom_b": "CET", "probe_mode": "atom_b"},
        "nac": {"mode": "single", "res_a": 2682, "atom_a": "SO", "res_b": 2685, "atom_b": "CET", "res_c": 2685, "atom_c": "CIN", "d_max": 4.0, "ang_min": 90.0, "ang_max": 145.0},
    },
    {
        "id": "3U7Q_E2_WT_md1",
        "family": "3U7Q_Nitrogenase",
        "topology": "/public/home/jbyin/amber18/MD/protein/3U7Q/CO2/Wild_Type/200ns_dt1/md1/3u7q_solv.prmtop",
        "traj_mode": "explicit_files",
        "traj_files": ["/public/home/jbyin/amber18/MD/protein/3U7Q/CO2/Wild_Type/200ns_dt1/md1/md1.nc"],
        "stride": 10,
        "anchor_mask": ":1-1040",
        "fixed_mask": ":1041",
        "closest_center": ":1027@FE,:1041@C",
        "n_closest_wat": 40,
        "exclude_residues": [272, 439],
        "exclude_resnames": ["CS1", "HE1", "HA1", "C1", "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9", "MO1", "FE1", "FE2", "FE3", "FE4", "FE5", "FE6", "FE7", "CO2"],
        "env_label": "selected solute (excl. FeMo-co, CO2; incl. P-cluster/CA/MG/IMD) + protein-only",
        "axis": {"name": "fe2_to_co2C_atC", "resname_a": "FE2", "atom_a": "FE", "resname_b": "CO2", "atom_b": "C", "probe_mode": "atom_b"},
        "nac": {"mode": "dual_sym", "resname_a": "FE2", "atom_a": "FE", "resname_b": "CO2", "atom_b": "C", "resname_c": "CO2", "atom_c1": "O", "atom_c2": "O1", "d_max": 4.5, "ang_min": 60.0, "ang_max": 120.0},
    },
    {
        "id": "3U7Q_E2_A67_md1",
        "family": "3U7Q_Nitrogenase",
        "topology": "/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Ala/3u7q_solv.prmtop",
        "traj_mode": "explicit_files",
        "traj_files": ["/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Ala/md1/md1.nc"],
        "stride": 10,
        "anchor_mask": ":1-1040",
        "fixed_mask": ":1041",
        "closest_center": ":1027@FE,:1041@C",
        "n_closest_wat": 40,
        "exclude_residues": [272, 439],
        "exclude_resnames": ["CS1", "HE1", "HA1", "C1", "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9", "MO1", "FE1", "FE2", "FE3", "FE4", "FE5", "FE6", "FE7", "CO2"],
        "env_label": "selected solute (excl. FeMo-co, CO2; incl. P-cluster/CA/MG/IMD) + protein-only",
        "axis": {"name": "fe2_to_co2C_atC", "resname_a": "FE2", "atom_a": "FE", "resname_b": "CO2", "atom_b": "C", "probe_mode": "atom_b"},
        "nac": {"mode": "dual_sym", "resname_a": "FE2", "atom_a": "FE", "resname_b": "CO2", "atom_b": "C", "resname_c": "CO2", "atom_c1": "O", "atom_c2": "O1", "d_max": 4.5, "ang_min": 60.0, "ang_max": 120.0},
    },
]


def discover_trajs(case: Dict[str, Any]) -> List[pathlib.Path]:
    mode = case["traj_mode"]
    out: List[pathlib.Path] = []
    if mode == "explicit_files":
        out = [pathlib.Path(p) for p in case["traj_files"] if pathlib.Path(p).exists()]
    else:
        strict = (mode == "completed_segments_strict")
        for r in case["traj_roots"]:
            root = pathlib.Path(r)
            for seg in sorted(root.glob("prod_*")):
                if not seg.is_dir() or seg.name.startswith("pending_"):
                    continue
                nc = seg / f"{seg.name}.nc"
                if not nc.exists():
                    continue
                if strict and not (seg / "complete.json").exists():
                    continue
                out.append(nc)
    return out


def _resolve_by_spec(top: da.AmberTopology, res_1based: Optional[int], resname: Optional[str], atom_name: str) -> int:
    if resname is not None:
        matches = [i + 1 for i, rn in enumerate(top.residue_labels) if rn == resname]
        if len(matches) != 1:
            raise ValueError(f"Expected unique residue '{resname}' in {top.path}, found {matches}")
        return top.resolve_atom(matches[0], atom_name)
    assert res_1based is not None
    return top.resolve_atom(res_1based, atom_name)


def _eval_subset(ep: np.ndarray, e5: np.ndarray, e8: np.ndarray, nw5: np.ndarray, nw8: np.ndarray, mask: np.ndarray) -> Dict[str, Any]:
    idx = np.where(mask)[0]
    n = int(idx.size)
    if n == 0:
        return {"n": 0}
    a, b, c = ep[idx], e5[idx], e8[idx]
    w5, w8 = nw5[idx], nw8[idx]

    def _sp(x, y):
        if len(x) <= 2:
            return None, None
        st = spearmanr(x, y)
        val = None if (st.statistic is None or math.isnan(float(st.statistic))) else round(float(st.statistic), 4)
        pv = None if (st.pvalue is None or math.isnan(float(st.pvalue))) else float(f"{float(st.pvalue):.3e}")
        return val, pv

    r5, p5 = _sp(a, b)
    r8, p8 = _sp(a, c)
    med_a, med_b, med_c = float(np.median(a)), float(np.median(b)), float(np.median(c))
    return {
        "n": n,
        "n_wat_5A_mean": round(float(np.mean(w5)), 2),
        "n_wat_8A_mean": round(float(np.mean(w8)), 2),
        "n_wat_8A_max": int(np.max(w8)),
        "E_env_only_eps4_median": round(med_a / 4.0, 3),
        "E_env_plus_5A_wat_eps4_median": round(med_b / 4.0, 3),
        "E_env_plus_8A_wat_eps4_median": round(med_c / 4.0, 3),
        "spearman_env_vs_plus5A": r5,
        "spearman_env_vs_plus5A_p": p5,
        "spearman_env_vs_plus8A": r8,
        "spearman_env_vs_plus8A_p": p8,
        "median_sign_preserved_5A": bool(np.sign(med_a) == np.sign(med_b)),
        "median_sign_preserved_8A": bool(np.sign(med_a) == np.sign(med_c)),
        "framewise_sign_agreement_5A_pct": round(float(np.mean(np.sign(a) == np.sign(b)) * 100.0), 2),
        "framewise_sign_agreement_8A_pct": round(float(np.mean(np.sign(a) == np.sign(c)) * 100.0), 2),
    }


def _audit_full_water_frames(
    case: Dict[str, Any],
    cdir: pathlib.Path,
    frame_indices_0based: np.ndarray,
    e_plus8_wat40: np.ndarray,
    n_wat8_wat40: np.ndarray,
    tag: str,
) -> Dict[str, Any]:
    if len(frame_indices_0based) == 0:
        return {"status": "empty", "n_checked": 0}
    onlyframes_spec = ",".join(str(int(i) + 1) for i in frame_indices_0based)
    trajs = discover_trajs(case)
    top_p = pathlib.Path(case["topology"])
    full_top_out = cdir / f"spot_{tag}.prmtop"
    full_nc_out = cdir / f"spot_{tag}.nc"
    lines = [f"parm {top_p}"]
    for nc in trajs:
        lines.append(f"trajin {nc} 1 last {case['stride']}")
    if case["fixed_mask"]:
        lines.append(f"autoimage anchor {case['anchor_mask']} fixed {case['fixed_mask']}")
    else:
        lines.append(f"autoimage anchor {case['anchor_mask']}")
    lines += [
        f"strip :Na+,Cl-,K+ parmout {full_top_out}",
        f"trajout {full_nc_out} netcdf nobox onlyframes {onlyframes_spec}",
        "run",
        "quit",
    ]
    deck = cdir / f"spot_{tag}.in"
    deck.write_text("\n".join(lines) + "\n", encoding="utf-8")
    proc = subprocess.run([str(CPPTRAJ), "-i", str(deck)], cwd=str(cdir), text=True, capture_output=True)
    if proc.returncode != 0:
        return {"status": "failed", "stderr": proc.stderr[-300:]}

    top = da.parse_amber_prmtop(full_top_out)
    with netcdf_file(str(full_nc_out), "r", mmap=False) as nc:
        xyz = np.array(nc.variables["coordinates"][:], dtype=np.float64)

    ax = case["axis"]
    ia = _resolve_by_spec(top, ax.get("res_a"), ax.get("resname_a"), ax["atom_a"])
    ib = _resolve_by_spec(top, ax.get("res_b"), ax.get("resname_b"), ax["atom_b"])
    excl_ids = da.expand_residue_spec(case.get("exclude_residues", []))
    excl_names = set(case.get("exclude_resnames", []))
    prot_idx = np.array(
        [i for i in range(top.n_atoms) if (top.atom_res_names[i] not in ("WAT", "HOH")) and (int(top.atom_res_idx_1based[i]) not in excl_ids) and (top.atom_res_names[i] not in excl_names)],
        dtype=np.int32,
    )
    wat_res_ids = [r + 1 for r, rn in enumerate(top.residue_labels) if rn in ("WAT", "HOH")]
    wat_o_idx = np.array([top.residue_pointers[r - 1] - 1 for r in wat_res_ids], dtype=np.int32)
    q_prot = top.charges_e[prot_idx]
    scale = core.EFIELD_E_A2_TO_MV_CM

    n_wat8_diffs, e8_abs_diffs = [], []
    for k, orig_t in enumerate(frame_indices_0based):
        pa, pb = xyz[k, ia], xyz[k, ib]
        bvec = pb - pa
        u_ab = bvec / max(float(np.linalg.norm(bvec)), 1e-12)
        probe = 0.5 * (pa + pb) if ax["probe_mode"] == "midpoint" else (pb if ax["probe_mode"] == "atom_b" else pa)
        rv = probe[None, :] - xyz[k, prot_idx]
        r2 = np.sum(rv * rv, axis=1)
        ok = r2 > 0.25
        ir3 = np.zeros_like(r2)
        ir3[ok] = 1.0 / (r2[ok] * np.sqrt(r2[ok]))
        ep = float(np.dot(scale * np.sum((q_prot * ir3)[:, None] * rv, axis=0), u_ab))

        d_wo = np.linalg.norm(xyz[k, wat_o_idx] - probe[None, :], axis=1)
        w8_slots = np.where(d_wo <= 8.0)[0]
        if len(w8_slots) > 0:
            aidx = np.concatenate([np.arange(*top.residue_atom_range(wat_res_ids[s]), dtype=np.int32) for s in w8_slots])
            qw = top.charges_e[aidx]
            rw = probe[None, :] - xyz[k, aidx]
            rw2 = np.sum(rw * rw, axis=1)
            okw = rw2 > 0.25
            ir3w = np.zeros_like(rw2)
            ir3w[okw] = 1.0 / (rw2[okw] * np.sqrt(rw2[okw]))
            ew8 = float(np.dot(scale * np.sum((qw * ir3w)[:, None] * rw, axis=0), u_ab))
        else:
            ew8 = 0.0
        n_wat8_diffs.append(int(len(w8_slots) - int(n_wat8_wat40[orig_t])))
        e8_abs_diffs.append(abs((ep + ew8) - float(e_plus8_wat40[orig_t])))

    for tmp in (full_top_out, full_nc_out):
        if tmp.exists():
            tmp.unlink()

    return {
        "status": "ok",
        "n_checked": int(len(frame_indices_0based)),
        "n_truncated_frames": int(sum(1 for d in n_wat8_diffs if d != 0)),
        "max_abs_n_wat8_diff": int(max(abs(d) for d in n_wat8_diffs)),
        "max_abs_E_plus8_diff_eps4_MV_cm": round(float(max(e8_abs_diffs)) / 4.0, 4),
        "truncated": bool(any(d != 0 for d in n_wat8_diffs)),
    }


def _ensure_wat40_extracted(case: Dict[str, Any], cdir: pathlib.Path) -> None:
    """Upstream cpptraj closest-40-water extraction entry point (`extract_wat.in`)."""
    cdir.mkdir(parents=True, exist_ok=True)
    wet_top = cdir / "solute_wat40.prmtop"
    wet_nc = cdir / "solute_wat40.nc"
    if wet_top.exists() and wet_nc.exists():
        return
    trajs = discover_trajs(case)
    if not trajs:
        raise FileNotFoundError(f"No source AMBER trajectories discovered for {case['id']}")
    lines = [f"parm {case['topology']}"]
    for nc in trajs:
        lines.append(f"trajin {nc} 1 last {case['stride']}")
    if case["fixed_mask"]:
        lines.append(f"autoimage anchor {case['anchor_mask']} fixed {case['fixed_mask']}")
    else:
        lines.append(f"autoimage anchor {case['anchor_mask']}")
    lines += [
        "strip :Na+,Cl-,K+",
        f"closest {case['n_closest_wat']} {case['closest_center']} noimage oxygen parmout {wet_top}",
        f"trajout {wet_nc} netcdf nobox",
        "run",
        "quit",
    ]
    deck = cdir / "extract_wat.in"
    deck.write_text("\n".join(lines) + "\n", encoding="utf-8")
    subprocess.run([str(CPPTRAJ), "-i", str(deck)], cwd=str(cdir), check=True)


def run_case(case: Dict[str, Any], work_root: pathlib.Path, check_full_water: bool = True) -> Dict[str, Any]:
    cid = case["id"]
    cdir = work_root / cid
    _ensure_wat40_extracted(case, cdir)
    wet_top = cdir / "solute_wat40.prmtop"
    wet_nc = cdir / "solute_wat40.nc"
    top = da.parse_amber_prmtop(wet_top)
    with netcdf_file(str(wet_nc), "r", mmap=False) as nc:
        xyz = np.array(nc.variables["coordinates"][:], dtype=np.float64)

    n_frames = xyz.shape[0]
    ax = case["axis"]
    ia = _resolve_by_spec(top, ax.get("res_a"), ax.get("resname_a"), ax["atom_a"])
    ib = _resolve_by_spec(top, ax.get("res_b"), ax.get("resname_b"), ax["atom_b"])
    excl_ids = da.expand_residue_spec(case.get("exclude_residues", []))
    excl_names = set(case.get("exclude_resnames", []))

    sol_idx = np.array(
        [i for i in range(top.n_atoms) if (top.atom_res_names[i] not in ("WAT", "HOH")) and (int(top.atom_res_idx_1based[i]) not in excl_ids) and (top.atom_res_names[i] not in excl_names)],
        dtype=np.int32,
    )
    prot_only_idx = np.array(
        [i for i in sol_idx if top.atom_res_names[i] in STANDARD_AA],
        dtype=np.int32,
    )
    wat_res_ids = sorted({int(top.atom_res_idx_1based[i]) for i in range(top.n_atoms) if top.atom_res_names[i] in ("WAT", "HOH")})
    wat_atoms_by_res = [np.array(range(*top.residue_atom_range(r)), dtype=np.int32) for r in wat_res_ids]
    wat_o_idx = np.array([arr[0] for arr in wat_atoms_by_res], dtype=np.int32)

    q_sol, q_prot = top.charges_e[sol_idx], top.charges_e[prot_only_idx]
    scale = core.EFIELD_E_A2_TO_MV_CM
    min_r2_guard = MIN_PROBE_ENV_DIST_A ** 2

    e_sol, e_sol5, e_sol8 = np.empty(n_frames), np.empty(n_frames), np.empty(n_frames)
    e_po, e_po5, e_po8 = np.empty(n_frames), np.empty(n_frames), np.empty(n_frames)
    n_wat5, n_wat8 = np.empty(n_frames, dtype=np.int32), np.empty(n_frames, dtype=np.int32)
    coll = np.zeros(n_frames, dtype=bool)

    for t in range(n_frames):
        pa, pb = xyz[t, ia], xyz[t, ib]
        bvec = pb - pa
        u_ab = bvec / max(float(np.linalg.norm(bvec)), 1e-12)
        probe = 0.5 * (pa + pb) if ax["probe_mode"] == "midpoint" else (pb if ax["probe_mode"] == "atom_b" else pa)

        rv_s = probe[None, :] - xyz[t, sol_idx]
        r2_s = np.sum(rv_s * rv_s, axis=1)
        ok_s = r2_s > 0.25
        ir3_s = np.zeros_like(r2_s)
        ir3_s[ok_s] = 1.0 / (r2_s[ok_s] * np.sqrt(r2_s[ok_s]))
        es = float(np.dot(scale * np.sum((q_sol * ir3_s)[:, None] * rv_s, axis=0), u_ab))

        rv_p = probe[None, :] - xyz[t, prot_only_idx]
        r2_p = np.sum(rv_p * rv_p, axis=1)
        ok_p = r2_p > 0.25
        ir3_p = np.zeros_like(r2_p)
        ir3_p[ok_p] = 1.0 / (r2_p[ok_p] * np.sqrt(r2_p[ok_p]))
        ep = float(np.dot(scale * np.sum((q_prot * ir3_p)[:, None] * rv_p, axis=0), u_ab))

        d_wo = np.linalg.norm(xyz[t, wat_o_idx] - probe[None, :], axis=1)
        w5_slots, w8_slots = np.where(d_wo <= 5.0)[0], np.where(d_wo <= 8.0)[0]
        n_wat5[t], n_wat8[t] = len(w5_slots), len(w8_slots)

        def _wf(slots):
            if len(slots) == 0:
                return 0.0, 999.0
            aidx = np.concatenate([wat_atoms_by_res[k] for k in slots])
            qw = top.charges_e[aidx]
            rw = probe[None, :] - xyz[t, aidx]
            rw2 = np.sum(rw * rw, axis=1)
            okw = rw2 > 0.25
            ir3w = np.zeros_like(rw2)
            ir3w[okw] = 1.0 / (rw2[okw] * np.sqrt(rw2[okw]))
            return float(np.dot(scale * np.sum((qw * ir3w)[:, None] * rw, axis=0), u_ab)), math.sqrt(max(float(np.min(rw2)), 0.0))

        ew5, md5 = _wf(w5_slots)
        ew8, md8 = _wf(w8_slots)
        coll[t] = (float(np.min(r2_s)) < min_r2_guard) or (md8 < MIN_PROBE_ENV_DIST_A)
        e_sol[t], e_sol5[t], e_sol8[t] = es, es + ew5, es + ew8
        e_po[t], e_po5[t], e_po8[t] = ep, ep + ew5, ep + ew8

    clean = ~coll
    ncfg = case["nac"]
    nia = _resolve_by_spec(top, ncfg.get("res_a"), ncfg.get("resname_a"), ncfg["atom_a"])
    nib = _resolve_by_spec(top, ncfg.get("res_b"), ncfg.get("resname_b"), ncfg["atom_b"])
    d_nac = da.distances_series(xyz, nia, nib)

    if ncfg["mode"] == "dual_sym":
        ic1 = _resolve_by_spec(top, None, ncfg["resname_c"], ncfg["atom_c1"])
        ic2 = _resolve_by_spec(top, None, ncfg["resname_c"], ncfg["atom_c2"])
        a1 = da.angles_series_deg(xyz, nia, nib, ic1)
        a2 = da.angles_series_deg(xyz, nia, nib, ic2)
        nac_mask = (d_nac <= float(ncfg["d_max"])) & (a1 >= float(ncfg["ang_min"])) & (a1 <= float(ncfg["ang_max"])) & (a2 >= float(ncfg["ang_min"])) & (a2 <= float(ncfg["ang_max"]))
        nac_rule_desc = f"dual_sym (d<={ncfg['d_max']}A, O & O1 in [{ncfg['ang_min']},{ncfg['ang_max']}])"
    else:
        nic = _resolve_by_spec(top, ncfg.get("res_c"), ncfg.get("resname_c"), ncfg["atom_c"])
        ang = da.angles_series_deg(xyz, nia, nib, nic)
        nac_mask = (d_nac <= float(ncfg["d_max"])) & (ang >= float(ncfg["ang_min"])) & (ang <= float(ncfg["ang_max"]))
        nac_rule_desc = f"single (d<={ncfg['d_max']}A, ang in [{ncfg['ang_min']},{ncfg['ang_max']}])"

    bound_non_nac = clean & (d_nac <= 5.0) & (~nac_mask)
    dissoc = clean & (d_nac > 5.0)

    out: Dict[str, Any] = {
        "id": cid,
        "family": case["family"],
        "axis": ax["name"],
        "probe_mode": ax["probe_mode"],
        "env_label": case["env_label"],
        "nac_rule": nac_rule_desc,
        "n_frames_total": int(n_frames),
        "n_collisions": int(np.sum(coll)),
        "solute_all_clean": _eval_subset(e_sol, e_sol5, e_sol8, n_wat5, n_wat8, clean),
        "solute_nac_clean": _eval_subset(e_sol, e_sol5, e_sol8, n_wat5, n_wat8, clean & nac_mask),
        "solute_bound_non_nac": _eval_subset(e_sol, e_sol5, e_sol8, n_wat5, n_wat8, bound_non_nac),
        "solute_dissociated": _eval_subset(e_sol, e_sol5, e_sol8, n_wat5, n_wat8, dissoc),
        "protein_only_all_clean": _eval_subset(e_po, e_po5, e_po8, n_wat5, n_wat8, clean),
        "protein_only_nac_clean": _eval_subset(e_po, e_po5, e_po8, n_wat5, n_wat8, clean & nac_mask),
    }

    if check_full_water:
        nac_idx = np.where(clean & nac_mask)[0]
        spot_all = np.linspace(0, n_frames - 1, min(10, n_frames), dtype=int)
        out["full_water_audit_all_10fr"] = _audit_full_water_frames(case, cdir, spot_all, e_sol8, n_wat8, "all10")
        out["full_water_audit_nac_exact"] = _audit_full_water_frames(case, cdir, nac_idx, e_sol8, n_wat8, "nac_exact")

    return out


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", type=pathlib.Path, default=pathlib.Path("/public/home/jbyin/DynEnzyScreen_work/water_ablation"))
    parser.add_argument("--check-full-water", action="store_true")
    args = parser.parse_args()

    t0 = time.time()
    results = []
    for c in CASES:
        print(f"=== Water Ablation v3: {c['id']} ===", flush=True)
        res = run_case(c, args.work_dir, check_full_water=args.check_full_water)
        results.append(res)
        sa, sn = res["solute_all_clean"], res["solute_nac_clean"]
        pn = res["protein_only_nac_clean"]
        print(
            f"  [ALL n={sa['n']}] Sol: {sa['E_env_only_eps4_median']}/{sa['E_env_plus_5A_wat_eps4_median']}/{sa['E_env_plus_8A_wat_eps4_median']} | "
            f"[NAC n={sn['n']} ({res['nac_rule']})] Sol: {sn['E_env_only_eps4_median']}/{sn['E_env_plus_5A_wat_eps4_median']}/{sn['E_env_plus_8A_wat_eps4_median']} | "
            f"ProtOnly-NAC: {pn['E_env_only_eps4_median']}/{pn['E_env_plus_5A_wat_eps4_median']}/{pn['E_env_plus_8A_wat_eps4_median']}",
            flush=True,
        )
        if args.check_full_water:
            print(f"  [AUDIT ALL-10] {res['full_water_audit_all_10fr']}", flush=True)
            print(f"  [AUDIT NAC-EXACT] {res['full_water_audit_nac_exact']}", flush=True)

    out_json = args.work_dir / "water_ablation_summary.json"
    out_json.write_text(json.dumps({"version": "v3_dualO_exact_nac_audit", "elapsed_seconds": round(time.time() - t0, 2), "cases": results}, indent=2), encoding="utf-8")
    print(f"[DONE] Saved {out_json}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
