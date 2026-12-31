#!/usr/bin/env python3
"""
DynEnzyScreen AMBER Comparative Engine (Project P7)
===================================================
Bridges `dynenzy_core.py` to AMBER `.prmtop`/`.top` + `.nc` trajectories with
deterministic, SHA-256 hash-bound solute export and verification modeled after
`qmmm-agent-v5.5p/scripts/trajectory.py` and `contracts/evaluation.schema.json`.

Capabilities:
  1. Pure-NumPy/SciPy AMBER topology parser (%FLAG ATOM_NAME, CHARGE,
     RESIDUE_LABEL, RESIDUE_POINTER, ATOMIC_NUMBER) — zero ParmEd dependency
     required on HPC compute nodes (works on Python 3.11+ with numpy/scipy).
  2. Hash-verified cpptraj solute export (`stripped.prmtop`, `init.inpcrd`,
     `stripped_aligned.nc`) checking atom count, atom/residue ordering,
     charge conservation, and finite coordinates.
  3. Vectorized comparative descriptors across trajectories:
     - Static Frame-0 (initial `crd`/trajectory frame) vs Dynamic Ensemble ablation
     - Oriented NAC% & conformational penalty dG_conf = -RT ln(f)
     - Nucleophilic / Burgi-Dunitz attack angle distributions
     - Protein Local Electric Field (LEF) projection E_parallel (MV/cm)
       along multiple target bond vectors (all frames, NAC-only, non-NAC)
     - Per-residue LEF decomposition (Top-10 stabilizing & destabilizing residues)
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
import shlex
import subprocess
import time
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.io import netcdf_file

import dynenzy_core as core

# AMBER prmtop CHARGE section is stored in units of e * sqrt(332.0522173) = e * 18.2223
AMBER_CHARGE_SCALE = 18.2223


def sha256_file(path: pathlib.Path, chunk_size: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            buf = fh.read(chunk_size)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


@dataclass
class AmberTopology:
    path: pathlib.Path
    atom_names: List[str]
    charges_e: np.ndarray            # shape (N,), in elementary charge e
    residue_labels: List[str]        # 0-based list, length N_res
    residue_pointers: List[int]      # 1-based start atom index per residue
    atom_res_idx_1based: np.ndarray  # shape (N,), 1-based residue index per atom
    atom_res_names: List[str]        # shape (N,)
    atomic_numbers: Optional[np.ndarray] = None

    @property
    def n_atoms(self) -> int:
        return len(self.atom_names)

    @property
    def n_residues(self) -> int:
        return len(self.residue_labels)

    def resolve_atom(self, res_1based: int, atom_name: str) -> int:
        """Return 0-based atom index for (1-based residue index, atom_name)."""
        if res_1based < 1 or res_1based > self.n_residues:
            raise ValueError(f"Residue {res_1based} out of range 1..{self.n_residues} in {self.path}")
        start = self.residue_pointers[res_1based - 1] - 1
        end = (self.residue_pointers[res_1based] - 1) if res_1based < self.n_residues else self.n_atoms
        target = atom_name.strip()
        for idx in range(start, end):
            if self.atom_names[idx] == target:
                return idx
        avail = self.atom_names[start:end]
        raise KeyError(
            f"Atom '{target}' not found in residue {res_1based} ({self.residue_labels[res_1based - 1]}) "
            f"of {self.path}. Available (first 25): {avail[:25]}"
        )

    def residue_atom_range(self, res_1based: int) -> Tuple[int, int]:
        start = self.residue_pointers[res_1based - 1] - 1
        end = (self.residue_pointers[res_1based] - 1) if res_1based < self.n_residues else self.n_atoms
        return start, end


def _parse_fixed_width_strings(lines: List[str], width: int) -> List[str]:
    out: List[str] = []
    for line in lines:
        raw = line.rstrip("\r\n")
        for i in range(0, len(raw), width):
            chunk = raw[i : i + width].strip()
            if chunk:
                out.append(chunk)
    return out


def parse_amber_prmtop(path: pathlib.Path) -> AmberTopology:
    """Parse essential sections of an AMBER prmtop/top file using pure Python/NumPy."""
    sections: Dict[str, List[str]] = {}
    formats: Dict[str, str] = {}
    cur_flag: Optional[str] = None
    needed = {"ATOM_NAME", "CHARGE", "RESIDUE_LABEL", "RESIDUE_POINTER", "ATOMIC_NUMBER"}

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("%FLAG"):
                cur_flag = line.split()[1].strip()
                if cur_flag in needed:
                    sections[cur_flag] = []
                continue
            if line.startswith("%FORMAT"):
                if cur_flag in needed:
                    formats[cur_flag] = line.strip()
                continue
            if line.startswith("%"):
                continue
            if cur_flag in needed:
                sections[cur_flag].append(line)

    for req in ("ATOM_NAME", "CHARGE", "RESIDUE_LABEL", "RESIDUE_POINTER"):
        if req not in sections or not sections[req]:
            raise ValueError(f"Missing required %FLAG {req} in {path}")

    atom_names = _parse_fixed_width_strings(sections["ATOM_NAME"], 4)
    residue_labels = _parse_fixed_width_strings(sections["RESIDUE_LABEL"], 4)
    charges_raw = np.fromstring(" ".join(sections["CHARGE"]), sep=" ", dtype=np.float64)
    charges_e = charges_raw / AMBER_CHARGE_SCALE
    res_ptrs = [int(x) for x in " ".join(sections["RESIDUE_POINTER"]).split()]

    n_atoms = len(atom_names)
    if len(charges_e) != n_atoms:
        raise ValueError(f"Atom count mismatch in {path}: ATOM_NAME={n_atoms}, CHARGE={len(charges_e)}")
    if len(res_ptrs) != len(residue_labels):
        raise ValueError(
            f"Residue count mismatch in {path}: RESIDUE_LABEL={len(residue_labels)}, RESIDUE_POINTER={len(res_ptrs)}"
        )

    atom_res_idx = np.empty(n_atoms, dtype=np.int32)
    atom_res_names: List[str] = [""] * n_atoms
    n_res = len(residue_labels)
    for r in range(n_res):
        s = res_ptrs[r] - 1
        e = (res_ptrs[r + 1] - 1) if (r + 1 < n_res) else n_atoms
        atom_res_idx[s:e] = r + 1
        rname = residue_labels[r]
        for idx in range(s, e):
            atom_res_names[idx] = rname

    atomic_numbers = None
    if "ATOMIC_NUMBER" in sections and sections["ATOMIC_NUMBER"]:
        z = np.fromstring(" ".join(sections["ATOMIC_NUMBER"]), sep=" ", dtype=np.int32)
        if len(z) == n_atoms:
            atomic_numbers = z

    return AmberTopology(
        path=path,
        atom_names=atom_names,
        charges_e=charges_e,
        residue_labels=residue_labels,
        residue_pointers=res_ptrs,
        atom_res_idx_1based=atom_res_idx,
        atom_res_names=atom_res_names,
        atomic_numbers=atomic_numbers,
    )


def expand_residue_spec(specs: Sequence[Any]) -> set[int]:
    """Expand list of ints or 'start-end' strings into a 1-based residue index set."""
    out: set[int] = set()
    for item in specs:
        if isinstance(item, int):
            out.add(item)
        elif isinstance(item, str):
            for part in item.split(","):
                part = part.strip()
                if not part:
                    continue
                if "-" in part:
                    a, b = part.split("-", 1)
                    out.update(range(int(a), int(b) + 1))
                else:
                    out.add(int(part))
        else:
            raise TypeError(f"Unsupported residue spec: {item!r}")
    return out


def cpptraj_quote(path: pathlib.Path) -> str:
    s = str(path)
    q = shlex.quote(s)
    return s if s == q else f'"{s}"'


def export_solute_with_cpptraj(
    cpptraj_bin: pathlib.Path,
    top_path: pathlib.Path,
    traj_entries: List[Dict[str, Any]],
    out_dir: pathlib.Path,
    anchor_mask: str,
    solute_mask: str,
    align_mask: str,
    default_stride: int = 10,
    fixed_mask: Optional[str] = None,
    force_rerun: bool = False,
) -> Dict[str, Any]:
    """
    Export hash-verified solute-only `stripped.prmtop`, Frame-1 `init.inpcrd`,
    and aligned `stripped_aligned.nc` following `qmmm-agent-v5.5p/scripts/trajectory.py`.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    receipt_path = out_dir / "export_receipt.json"
    stripped_top = out_dir / "stripped.prmtop"
    stripped_nc = out_dir / "stripped_aligned.nc"
    init_crd = out_dir / "init.inpcrd"

    if not force_rerun and receipt_path.exists() and stripped_top.exists() and stripped_nc.exists():
        rec = json.loads(receipt_path.read_text(encoding="utf-8"))
        if (
            rec.get("default_stride") == default_stride
            and rec.get("solute_mask") == solute_mask
            and rec.get("anchor_mask") == anchor_mask
            and rec.get("align_mask") == align_mask
            and rec.get("n_input_trajs") == len(traj_entries)
        ):
            return rec

    lines = [f"parm {cpptraj_quote(top_path)}"]
    for ent in traj_entries:
        p = pathlib.Path(ent["path"])
        start = ent.get("start", 1)
        stop = ent.get("stop", "last")
        stride = ent.get("stride", default_stride)
        lines.append(f"trajin {cpptraj_quote(p)} {start} {stop} {stride}")

    if fixed_mask:
        lines.append(f"autoimage anchor {anchor_mask} fixed {fixed_mask}")
    else:
        lines.append(f"autoimage anchor {anchor_mask}")

    lines += [
        f"rms SoluteAlign first {align_mask} out {cpptraj_quote(out_dir / 'align_rmsd.dat')}",
        f"strip !({solute_mask}) nobox parmout {cpptraj_quote(stripped_top)}",
        f"trajout {cpptraj_quote(init_crd)} restart onlyframes 1",
        f"trajout {cpptraj_quote(stripped_nc)} netcdf nobox",
        "run",
        "quit",
    ]
    deck_path = out_dir / "export.in"
    deck_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    t0 = time.time()
    proc = subprocess.run(
        [str(cpptraj_bin), "-i", str(deck_path)],
        cwd=str(out_dir),
        text=True,
        capture_output=True,
    )
    (out_dir / "cpptraj.log").write_text(proc.stdout + "\n" + proc.stderr, encoding="utf-8")
    if proc.returncode != 0:
        raise RuntimeError(f"cpptraj failed ({proc.returncode}) in {out_dir}. See cpptraj.log")

    # Verification gate (inspired by qmmm-agent-v5.5p/scripts/trajectory.py)
    full_top = parse_amber_prmtop(top_path)
    dry_top = parse_amber_prmtop(stripped_top)
    keep_res = expand_residue_spec([solute_mask.lstrip(":")])
    expected_atoms = [
        (full_top.atom_names[i], full_top.atom_res_names[i], float(full_top.charges_e[i]))
        for i in range(full_top.n_atoms)
        if int(full_top.atom_res_idx_1based[i]) in keep_res
    ]
    actual_atoms = [
        (dry_top.atom_names[i], dry_top.atom_res_names[i], float(dry_top.charges_e[i]))
        for i in range(dry_top.n_atoms)
    ]
    if len(expected_atoms) != len(actual_atoms):
        raise ValueError(
            f"Solute export atom count mismatch in {out_dir}: expected {len(expected_atoms)}, got {len(actual_atoms)}"
        )
    for idx, (exp, act) in enumerate(zip(expected_atoms, actual_atoms)):
        if exp[0] != act[0] or exp[1] != act[1] or abs(exp[2] - act[2]) > 1e-4:
            raise ValueError(f"Solute export atom {idx} mismatch: expected {exp}, got {act}")

    with netcdf_file(str(stripped_nc), "r", mmap=False) as nc:
        coords = nc.variables["coordinates"][:]
        n_frames, n_atoms, n_dim = coords.shape
        if n_frames <= 0 or n_atoms != dry_top.n_atoms or n_dim != 3:
            raise ValueError(f"Invalid exported trajectory shape {coords.shape} vs top {dry_top.n_atoms}")
        if not np.isfinite(coords).all():
            raise ValueError(f"Non-finite coordinates detected in {stripped_nc}")

    receipt = {
        "schema": "dynenzy-solute-export-v1",
        "source_topology": str(top_path),
        "source_topology_sha256": sha256_file(top_path),
        "n_input_trajs": len(traj_entries),
        "default_stride": default_stride,
        "solute_mask": solute_mask,
        "anchor_mask": anchor_mask,
        "align_mask": align_mask,
        "full_atoms": full_top.n_atoms,
        "solute_atoms": dry_top.n_atoms,
        "solute_net_charge_e": round(float(np.sum(dry_top.charges_e)), 4),
        "frames": int(n_frames),
        "stripped_prmtop": str(stripped_top),
        "stripped_prmtop_sha256": sha256_file(stripped_top),
        "stripped_nc": str(stripped_nc),
        "stripped_nc_sha256": sha256_file(stripped_nc),
        "init_inpcrd": str(init_crd) if init_crd.exists() else None,
        "verification": {
            "atom_order_verified": True,
            "charge_conserved": True,
            "coords_finite": True,
        },
        "elapsed_seconds": round(time.time() - t0, 2),
    }
    receipt_path.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    return receipt


# ---------------------------------------------------------------------------
# Vectorized Geometry & LEF Evaluation
# ---------------------------------------------------------------------------
def distances_series(xyz: np.ndarray, idx_a: int, idx_b: int) -> np.ndarray:
    """Compute distance time series (Å) between two atom indices across (T, N, 3)."""
    return np.linalg.norm(xyz[:, idx_a, :] - xyz[:, idx_b, :], axis=1)


def angles_series_deg(xyz: np.ndarray, idx_a: int, idx_b: int, idx_c: int) -> np.ndarray:
    """Compute angle A-B-C (degrees) across (T, N, 3)."""
    v1 = xyz[:, idx_a, :] - xyz[:, idx_b, :]
    v2 = xyz[:, idx_c, :] - xyz[:, idx_b, :]
    n1 = np.linalg.norm(v1, axis=1)
    n2 = np.linalg.norm(v2, axis=1)
    cos_th = np.sum(v1 * v2, axis=1) / np.maximum(n1 * n2, 1e-12)
    return np.degrees(np.arccos(np.clip(cos_th, -1.0, 1.0)))


def _summarize_array(arr: np.ndarray) -> Dict[str, Optional[float]]:
    if arr.size == 0:
        return {
            "n": 0, "mean": None, "sd": None, "median": None,
            "iqr": None, "p10": None, "p25": None, "p75": None, "p90": None,
        }
    p25 = float(np.percentile(arr, 25))
    p75 = float(np.percentile(arr, 75))
    return {
        "n": int(arr.size),
        "mean": round(float(np.mean(arr)), 4),
        "sd": round(float(np.std(arr, ddof=1)) if arr.size > 1 else 0.0, 4),
        "median": round(float(np.median(arr)), 4),
        "iqr": round(p75 - p25, 4),
        "p10": round(float(np.percentile(arr, 10)), 4),
        "p25": round(p25, 4),
        "p75": round(p75, 4),
        "p90": round(float(np.percentile(arr, 90)), 4),
    }


def compute_lef_trajectory(
    xyz: np.ndarray,
    top: AmberTopology,
    idx_a: int,
    idx_b: int,
    exclude_residues_1based: set[int],
    probe_mode: str = "midpoint",
    eps_eff: float = 1.0,
    nac_mask: Optional[np.ndarray] = None,
    top_k_residues: int = 10,
    min_probe_env_dist_A: float = 1.5,
    close_bond_cutoff_A: Optional[float] = 5.0,
) -> Dict[str, Any]:
    """
    Compute protein LEF projection E_parallel (MV/cm) along unit vector u_AB = (B - A)/|B - A|
    across all frames in `xyz` (T, N, 3), plus:
      - Frame-0 static value (for static vs dynamic ablation)
      - Probe-collision guard (flags frames where probe lands < min_probe_env_dist_A from
        an intervening environment atom on dissociated intermolecular pairs)
      - All-frame, collision-free close-frame (bond_len <= close_bond_cutoff_A),
        NAC-subset, and non-NAC-subset statistics (median/IQR + mean/SD)
      - Clean per-residue decomposition (computed on collision-free close frames when
        available, falling back to collision-free all frames)
    """
    n_frames = xyz.shape[0]
    env_mask = np.array(
        [int(top.atom_res_idx_1based[i]) not in exclude_residues_1based for i in range(top.n_atoms)],
        dtype=bool,
    )
    env_indices = np.where(env_mask)[0]
    env_q = top.charges_e[env_indices]
    env_res = top.atom_res_idx_1based[env_indices]
    unique_res = np.unique(env_res)
    res_to_slot = {int(r): k for k, r in enumerate(unique_res)}
    env_res_slot = np.array([res_to_slot[int(r)] for r in env_res], dtype=np.int32)

    e_par = np.empty(n_frames, dtype=np.float64)
    e_mag = np.empty(n_frames, dtype=np.float64)
    bond_lens = np.empty(n_frames, dtype=np.float64)
    probe_collision = np.zeros(n_frames, dtype=bool)
    min_r_series = np.empty(n_frames, dtype=np.float64)

    res_contrib_clean_sum = np.zeros(len(unique_res), dtype=np.float64)
    res_contrib_close_sum = np.zeros(len(unique_res), dtype=np.float64)
    res_contrib_nac_sum = np.zeros(len(unique_res), dtype=np.float64)
    n_clean_frames = 0
    n_close_frames = 0
    n_nac_clean_frames = 0

    scale = core.EFIELD_E_A2_TO_MV_CM / eps_eff
    min_r2_guard = min_probe_env_dist_A * min_probe_env_dist_A

    for t in range(n_frames):
        pa = xyz[t, idx_a, :]
        pb = xyz[t, idx_b, :]
        bvec = pb - pa
        blen = float(np.linalg.norm(bvec))
        u_ab = bvec / max(blen, 1e-12)
        if probe_mode == "midpoint":
            probe = 0.5 * (pa + pb)
        elif probe_mode == "atom_a":
            probe = pa
        elif probe_mode == "atom_b":
            probe = pb
        else:
            raise ValueError(f"Unknown probe_mode: {probe_mode}")

        r_vec = probe[None, :] - xyz[t, env_indices, :]
        r2 = np.sum(r_vec * r_vec, axis=1)
        min_r2 = float(np.min(r2)) if r2.size else 999.0
        min_r_series[t] = math.sqrt(max(min_r2, 0.0))
        is_collision = min_r2 < min_r2_guard
        probe_collision[t] = is_collision

        valid = r2 > 0.25  # matches dynenzy_core.py core singularity guard (> 0.5 A)
        inv_r3 = np.zeros_like(r2)
        inv_r3[valid] = 1.0 / (r2[valid] * np.sqrt(r2[valid]))

        atom_e = (scale * (env_q * inv_r3))[:, None] * r_vec
        e_vec = np.sum(atom_e, axis=0)
        atom_e_par = atom_e @ u_ab

        e_par[t] = float(np.dot(e_vec, u_ab))
        e_mag[t] = float(np.linalg.norm(e_vec))
        bond_lens[t] = blen

        if not is_collision:
            np.add.at(res_contrib_clean_sum, env_res_slot, atom_e_par)
            n_clean_frames += 1
            if close_bond_cutoff_A is None or blen <= close_bond_cutoff_A:
                np.add.at(res_contrib_close_sum, env_res_slot, atom_e_par)
                n_close_frames += 1
            if nac_mask is not None and bool(nac_mask[t]):
                np.add.at(res_contrib_nac_sum, env_res_slot, atom_e_par)
                n_nac_clean_frames += 1

    clean_mask = ~probe_collision
    if close_bond_cutoff_A is not None:
        close_mask = clean_mask & (bond_lens <= close_bond_cutoff_A)
    else:
        close_mask = clean_mask

    # Choose cleanest denominator for per-residue ranking: close_clean > all_clean > fallback
    if n_close_frames > 0:
        mean_res_e = res_contrib_close_sum / n_close_frames
        res_decomp_scope = f"close_clean (d<={close_bond_cutoff_A}A, n={n_close_frames})"
    elif n_clean_frames > 0:
        mean_res_e = res_contrib_clean_sum / n_clean_frames
        res_decomp_scope = f"all_clean (n={n_clean_frames})"
    else:
        mean_res_e = np.zeros(len(unique_res), dtype=np.float64)
        res_decomp_scope = "empty"

    order_desc = np.argsort(mean_res_e)[::-1]
    order_asc = np.argsort(mean_res_e)

    mean_res_clean = (res_contrib_clean_sum / n_clean_frames) if n_clean_frames > 0 else np.zeros(len(unique_res))
    mean_res_close = (res_contrib_close_sum / n_close_frames) if n_close_frames > 0 else None
    mean_res_nac = (res_contrib_nac_sum / n_nac_clean_frames) if n_nac_clean_frames > 0 else None

    def _fmt_top(indices: np.ndarray, arr: np.ndarray) -> List[Dict[str, Any]]:
        out = []
        for slot in indices[:top_k_residues]:
            r1 = int(unique_res[slot])
            entry = {
                "residue": f"{top.residue_labels[r1 - 1]}{r1}",
                "resid": r1,
                "mean_E_parallel_MV_cm": round(float(arr[slot]), 4),
            }
            if mean_res_nac is not None:
                entry["nac_E_parallel_MV_cm"] = round(float(mean_res_nac[slot]), 4)
            out.append(entry)
        return out

    def _full_res_dict(arr: Optional[np.ndarray]) -> Optional[Dict[str, float]]:
        if arr is None:
            return None
        return {
            f"{top.residue_labels[int(unique_res[slot]) - 1]}{int(unique_res[slot])}": round(float(arr[slot]), 4)
            for slot in range(len(unique_res))
        }

    # Cross-check frame 0 against dynenzy_core.compute_lef_projection_mv_cm directly
    p0_a, p0_b = xyz[0, idx_a, :], xyz[0, idx_b, :]
    p0_probe = 0.5 * (p0_a + p0_b) if probe_mode == "midpoint" else (p0_a if probe_mode == "atom_a" else p0_b)
    core_ref0 = core.compute_lef_projection_mv_cm(
        xyz[0, env_indices, :], env_q, p0_a, p0_b, probe_xyz=p0_probe, eps_eff=eps_eff
    )
    if abs(core_ref0["E_parallel_MV_cm"] - e_par[0]) > 0.005:
        raise AssertionError(
            f"Vectorized LEF disagrees with dynenzy_core on frame 0: {e_par[0]} vs {core_ref0['E_parallel_MV_cm']}"
        )

    additivity_check: Dict[str, Any] = {
        "all_clean_res_sum": round(float(np.sum(mean_res_clean)), 4) if n_clean_frames > 0 else None,
        "all_clean_total_mean": round(float(np.mean(e_par[clean_mask])), 4) if n_clean_frames > 0 else None,
        "close_clean_res_sum": round(float(np.sum(mean_res_close)), 4) if mean_res_close is not None else None,
        "close_clean_total_mean": round(float(np.mean(e_par[close_mask])), 4) if n_close_frames > 0 else None,
        "nac_clean_res_sum": round(float(np.sum(mean_res_nac)), 4) if mean_res_nac is not None else None,
        "nac_clean_total_mean": (
            round(float(np.mean(e_par[np.asarray(nac_mask, dtype=bool) & clean_mask])), 4)
            if (nac_mask is not None and n_nac_clean_frames > 0)
            else None
        ),
    }
    for prefix in ("all_clean", "close_clean", "nac_clean"):
        rs = additivity_check[f"{prefix}_res_sum"]
        tm = additivity_check[f"{prefix}_total_mean"]
        if rs is not None and tm is not None:
            if abs(rs - tm) > 1e-3:
                raise AssertionError(f"Residue additivity failed on {prefix}: sum={rs} vs total_mean={tm}")

    res: Dict[str, Any] = {
        "probe_mode": probe_mode,
        "eps_eff": eps_eff,
        "min_probe_env_dist_A": min_probe_env_dist_A,
        "close_bond_cutoff_A": close_bond_cutoff_A,
        "n_env_atoms": int(len(env_indices)),
        "env_net_charge_e": round(float(np.sum(env_q)), 4),
        "n_probe_collision_frames": int(np.sum(probe_collision)),
        "min_probe_env_dist_observed_A": round(float(np.min(min_r_series)), 3),
        "static_frame0_E_parallel_MV_cm": round(float(e_par[0]), 4),
        "static_frame0_E_mag_MV_cm": round(float(e_mag[0]), 4),
        "all_frames_E_parallel_MV_cm": _summarize_array(e_par),
        "clean_frames_E_parallel_MV_cm": _summarize_array(e_par[clean_mask]),
        "close_frames_E_parallel_MV_cm": _summarize_array(e_par[close_mask]),
        "all_frames_E_mag_MV_cm": _summarize_array(e_mag),
        "bond_len_A": _summarize_array(bond_lens),
        "residue_decomp_scope": res_decomp_scope,
        "residue_additivity_check": additivity_check,
        "top_positive_residues": _fmt_top(order_desc, mean_res_e),
        "top_negative_residues": _fmt_top(order_asc, mean_res_e),
        "nac_top_positive_residues": _fmt_top(np.argsort(mean_res_nac)[::-1], mean_res_nac) if mean_res_nac is not None else [],
        "nac_top_negative_residues": _fmt_top(np.argsort(mean_res_nac), mean_res_nac) if mean_res_nac is not None else [],
        "residue_mean_all_clean_MV_cm": _full_res_dict(mean_res_clean if n_clean_frames > 0 else None),
        "residue_mean_close_clean_MV_cm": _full_res_dict(mean_res_close),
        "residue_mean_nac_clean_MV_cm": _full_res_dict(mean_res_nac),
    }

    if nac_mask is not None:
        nac_bool = np.asarray(nac_mask, dtype=bool) & clean_mask
        non_nac_bool = (~np.asarray(nac_mask, dtype=bool)) & clean_mask
        res["nac_frames_E_parallel_MV_cm"] = _summarize_array(e_par[nac_bool])
        res["non_nac_frames_E_parallel_MV_cm"] = _summarize_array(e_par[non_nac_bool])
        if np.any(nac_bool) and np.any(non_nac_bool):
            res["delta_E_nac_minus_non_nac_MV_cm"] = round(
                float(np.mean(e_par[nac_bool]) - np.mean(e_par[non_nac_bool])), 4
            )
            res["delta_E_nac_minus_non_nac_median_MV_cm"] = round(
                float(np.median(e_par[nac_bool]) - np.median(e_par[non_nac_bool])), 4
            )
        else:
            res["delta_E_nac_minus_non_nac_MV_cm"] = None
            res["delta_E_nac_minus_non_nac_median_MV_cm"] = None

    return res


def evaluate_comparative_entry(
    top: AmberTopology,
    xyz: np.ndarray,
    entry_cfg: Dict[str, Any],
    temp_k: float = 310.15,
) -> Dict[str, Any]:
    """
    Evaluate all configured NAC channels and LEF projection axes on (top, xyz).
    Includes explicit Frame-0 static vs dynamic ensemble comparison.
    """
    n_frames = xyz.shape[0]
    channels_out: Dict[str, Any] = {}
    primary_nac_mask: Optional[np.ndarray] = None

    for ch in entry_cfg.get("nac_channels", []):
        ch_name = ch["name"]
        d_conds = []
        dist_summaries = {}
        static_dists = {}
        primary_dist_arr = None

        for dc in ch.get("distances", []):
            ia = top.resolve_atom(dc["res_a"], dc["atom_a"])
            ib = top.resolve_atom(dc["res_b"], dc["atom_b"])
            arr = distances_series(xyz, ia, ib)
            if primary_dist_arr is None:
                primary_dist_arr = arr
            d_max = float(dc["max_A"])
            d_conds.append(arr <= d_max)
            dist_summaries[dc["label"]] = _summarize_array(arr)
            static_dists[dc["label"]] = round(float(arr[0]), 3)

        a_conds = []
        ang_summaries = {}
        static_angs = {}
        primary_ang_arr = None

        for ac in ch.get("angles", []):
            ia = top.resolve_atom(ac["res_a"], ac["atom_a"])
            ib = top.resolve_atom(ac["res_b"], ac["atom_b"])
            ic = top.resolve_atom(ac["res_c"], ac["atom_c"])
            arr = angles_series_deg(xyz, ia, ib, ic)
            if primary_ang_arr is None:
                primary_ang_arr = arr
            a_min = float(ac.get("min_deg", 0.0))
            a_max = float(ac.get("max_deg", 180.0))
            a_conds.append((arr >= a_min) & (arr <= a_max))
            ang_summaries[ac["label"]] = _summarize_array(arr)
            static_angs[ac["label"]] = round(float(arr[0]), 2)

        hit = np.ones(n_frames, dtype=bool)
        for m in d_conds + a_conds:
            hit &= m

        frac = float(np.mean(hit))
        dg_conf = core.conformational_penalty(frac, temp_k=temp_k)
        static_hit = bool(hit[0])

        # Verify against dynenzy_core.evaluate_nac_series when channel is 1-dist + 1-angle
        core_check = None
        if len(ch.get("distances", [])) == 1 and len(ch.get("angles", [])) == 1:
            dc0 = ch["distances"][0]
            ac0 = ch["angles"][0]
            core_check = core.evaluate_nac_series(
                primary_dist_arr,
                primary_ang_arr,
                d_max=float(dc0["max_A"]),
                ang_min=float(ac0.get("min_deg", 0.0)),
                ang_max=float(ac0.get("max_deg", 180.0)),
                temp_k=temp_k,
            )

        channels_out[ch_name] = {
            "n_frames": int(n_frames),
            "nac_count": int(np.sum(hit)),
            "nac_frac": round(frac, 6),
            "nac_pct": round(frac * 100.0, 2),
            "dG_conf_kcal": round(dg_conf, 4) if dg_conf is not None else None,
            "static_frame0_is_nac": static_hit,
            "static_frame0_distances_A": static_dists,
            "static_frame0_angles_deg": static_angs,
            "distances_A": dist_summaries,
            "angles_deg": ang_summaries,
            "core_nac_crosscheck": core_check,
        }
        if ch.get("primary", False) or primary_nac_mask is None:
            primary_nac_mask = hit

    # LEF axes
    lef_out: Dict[str, Any] = {}
    exclude_set = expand_residue_spec(entry_cfg.get("lef_exclude_residues", []))
    for ax in entry_cfg.get("lef_axes", []):
        ia = top.resolve_atom(ax["res_a"], ax["atom_a"])
        ib = top.resolve_atom(ax["res_b"], ax["atom_b"])
        lef_out[ax["name"]] = compute_lef_trajectory(
            xyz=xyz,
            top=top,
            idx_a=ia,
            idx_b=ib,
            exclude_residues_1based=exclude_set,
            probe_mode=ax.get("probe_mode", "midpoint"),
            eps_eff=float(ax.get("eps_eff", 1.0)),
            nac_mask=primary_nac_mask,
            top_k_residues=int(ax.get("top_k_residues", 10)),
            min_probe_env_dist_A=float(ax.get("min_probe_env_dist_A", 1.5)),
            close_bond_cutoff_A=float(ax["close_bond_cutoff_A"]) if "close_bond_cutoff_A" in ax else 5.0,
        )

    return {
        "n_frames": int(n_frames),
        "temp_K": temp_k,
        "lef_excluded_residues_count": len(exclude_set),
        "nac_channels": channels_out,
        "lef_axes": lef_out,
    }


def _synthetic_self_test():
    """Local zero-external-data self-test verifying prmtop parser, NAC, LEF & residue decomposition."""
    print("=== DynEnzyScreen AMBER Engine Self-Test ===")
    # Construct a synthetic 3-residue system:
    # Res 1 (PRO): +1e charge behind atom A at (-3, 0, 0)
    # Res 2 (CAT): nucleophile OG at (0, 3, 0) -> excluded
    # Res 3 (SUB): carbonyl C at (0, 0, 0), O at (-0.4, 0, 1.15) -> excluded
    top = AmberTopology(
        path=pathlib.Path("<synthetic>"),
        atom_names=["N", "OG", "C", "O"],
        charges_e=np.array([1.0, -0.5, 0.7, -0.6]),
        residue_labels=["ARG", "SER", "SUB"],
        residue_pointers=[1, 2, 3],
        atom_res_idx_1based=np.array([1, 2, 3, 3], dtype=np.int32),
        atom_res_names=["ARG", "SER", "SUB", "SUB"],
    )
    # 4 frames: 2 NAC frames, 2 frustrated frames (angle shifted)
    xyz = np.zeros((4, 4, 3), dtype=np.float64)
    for t in range(4):
        xyz[t, 0] = [-3.0, 0.0, 0.0]  # ARG:N (+1e)
        xyz[t, 1] = [0.0, 3.0, 0.0]   # SER:OG
        xyz[t, 2] = [0.0, 0.0, 0.0]   # SUB:C
        xyz[t, 3] = [-0.4, 0.0, 1.15] if t < 2 else [0.4, 2.5, 0.0]  # 2 good, 2 bad angles

    cfg = {
        "lef_exclude_residues": [2, 3],
        "nac_channels": [
            {
                "name": "primary_attack",
                "primary": True,
                "distances": [{"label": "OG_C", "res_a": 2, "atom_a": "OG", "res_b": 3, "atom_b": "C", "max_A": 3.5}],
                "angles": [{"label": "OG_C_O", "res_a": 2, "atom_a": "OG", "res_b": 3, "atom_b": "C", "res_c": 3, "atom_c": "O", "min_deg": 90.0, "max_deg": 120.0}],
            }
        ],
        "lef_axes": [
            {"name": "C_to_O", "res_a": 3, "atom_a": "C", "res_b": 3, "atom_b": "O", "probe_mode": "atom_a"}
        ],
    }
    res = evaluate_comparative_entry(top, xyz, cfg, temp_k=310.15)
    ch = res["nac_channels"]["primary_attack"]
    ax = res["lef_axes"]["C_to_O"]
    assert ch["nac_count"] == 2 and abs(ch["nac_frac"] - 0.5) < 1e-6
    assert abs(ch["dG_conf_kcal"] - core.conformational_penalty(0.5)) < 1e-3
    assert ax["top_positive_residues"][0]["residue"] == "ARG1" or ax["top_negative_residues"][0]["residue"] == "ARG1"
    print(f"  NAC: {ch['nac_count']}/{ch['n_frames']} ({ch['nac_pct']}%), dG_conf={ch['dG_conf_kcal']} kcal/mol")
    print(f"  LEF C_to_O frame0={ax['static_frame0_E_parallel_MV_cm']} MV/cm, NAC={ax['nac_frames_E_parallel_MV_cm']['mean']} vs non-NAC={ax['non_nac_frames_E_parallel_MV_cm']['mean']} MV/cm")
    print("[OK] dynenzy_amber self-test passed.")


if __name__ == "__main__":
    _synthetic_self_test()
