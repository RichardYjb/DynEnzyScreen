#!/usr/bin/env python3
"""
Upstream Group B & Additional No-Exit Solute Export & Per-Frame NPZ Builder
===========================================================================
Documents and executes the exact upstream coordinate-to-NPZ pipeline (Note S1, Tier 3 -> Tier 1)
for both `3u7q_group_b_per_frame.npz` (12 Group B runs) and `3u7q_extra_noexit_per_frame.npz`
(3 additional qualifying no-exit 200 ns runs from the original mutant campaign directories).
Requires Python 3.10+, NumPy, and SciPy (`scipy.io.netcdf_file`).

Modes:
  1. `--verify-local` (also default when no build/export flags are given):
     Verifies exact SHA-256 file digests, array counts/shapes, and reference trajectory checksums
     for both archived local bundles (`3u7q_group_b_per_frame.npz` and `3u7q_extra_noexit_per_frame.npz`).
  2. `--build-solute-exports` / `--export-npz` (HPC with AmberTools26 `cpptraj`):
     Rebuilds the 12-trajectory Group B solute exports and per-frame NPZ bundle.
  3. `--build-extra-solute-exports` / `--export-extra-npz` (HPC with AmberTools26 `cpptraj`):
     Rebuilds the 3 additional qualifying 200 ns solute exports (`mutate_Ala/md4/attempt_011/md1.nc`,
     `double_mutate/md4/attempt_035/md1.nc`, `double_mutate/md6/attempt_024/md1.nc`) using the exact
     same `autoimage anchor :1-1040 fixed :1041` + `strip :WAT,HOH,Na+,Cl-,K+` protocol and strictly
     `protein-only` mask at `CO2:C` (`eps_eff = 4`, 1.5 A guard, 0 collisions). Note: regenerating
     arrays from `float32` NetCDF trajectory exports agrees within `max|dE| <= 2e-4 MV/cm`, whereas
     `--verify-local` checks exact SHA-256 digests of the archived `.npz` files.
"""
from __future__ import annotations

import argparse
import hashlib
import pathlib
import subprocess
import sys

import numpy as np
from scipy.io import netcdf_file

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import dynenzy_amber as da
import dynenzy_core as core

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYX", "CYM", "GLN", "GLU", "GLH",
    "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE",
    "PRO", "SER", "THR", "TRP", "TYR", "VAL", "ACE", "NME", "NHE",
}
TOML_SOLUTE_EXCL = da.expand_residue_spec([272, 439, 1000, "1005-1014", "1025-1032", 1041])
EXPECTED_NPZ_SHA256 = "d8ce84cdcb0cd645276285c60ba1b6b11b97bd6a28c0c2cc9f32ebc21840cf5e"
EXPECTED_EXTRA_NPZ_SHA256 = "6ac76ecf88d5588e9177d09b95e04b3a1c8aa53ba0f6507a19debb180cf1f55a"

RETAINED_RAW_SOURCES = {
    "V70A_data_md1": ("/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Ala/3u7q_solv.prmtop",
                      "/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Ala/data/md1/md1.nc"),
    "V70A_data_md2": ("/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Ala/3u7q_solv.prmtop",
                      "/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Ala/data/md2/md1.nc"),
    "V70A_data_md3": ("/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Ala/3u7q_solv.prmtop",
                      "/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Ala/data/md3/md1.nc"),
    "DM_data_md1":   ("/public/home/jbyin/amber26/protein/3U7Q/E2/double_mutate/3u7q_solv.prmtop",
                      "/public/home/jbyin/amber26/protein/3U7Q/E2/double_mutate/data/md1/md1.nc"),
    "DM_data_md2":   ("/public/home/jbyin/amber26/protein/3U7Q/E2/double_mutate/3u7q_solv.prmtop",
                      "/public/home/jbyin/amber26/protein/3U7Q/E2/double_mutate/data/md2/md1.nc"),
    "DM_data_md3":   ("/public/home/jbyin/amber26/protein/3U7Q/E2/double_mutate/3u7q_solv.prmtop",
                      "/public/home/jbyin/amber26/protein/3U7Q/E2/double_mutate/data/md3/md1.nc"),
    "H195Q_data_md1": ("/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Gln/3u7q_solv.prmtop",
                       "/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Gln/data/md1/md1.nc"),
    "H195Q_data_md2": ("/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Gln/3u7q_solv.prmtop",
                       "/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Gln/data/md2/md1.nc"),
    "H195Q_data_md3": ("/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Gln/3u7q_solv.prmtop",
                       "/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Gln/data/md3/md1.nc"),
}

EXTRA_NOEXIT_RAW_SOURCES = {
    "V70A_extra_md4_att011": ("/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Ala/3u7q_solv.prmtop",
                              "/public/home/jbyin/amber26/protein/3U7Q/E2/mutate_Ala/md4/attempt_011/md1.nc"),
    "DM_extra_md4_att035":   ("/public/home/jbyin/amber26/protein/3U7Q/E2/double_mutate/3u7q_solv.prmtop",
                              "/public/home/jbyin/amber26/protein/3U7Q/E2/double_mutate/md4/attempt_035/md1.nc"),
    "DM_extra_md6_att024":   ("/public/home/jbyin/amber26/protein/3U7Q/E2/double_mutate/3u7q_solv.prmtop",
                              "/public/home/jbyin/amber26/protein/3U7Q/E2/double_mutate/md6/attempt_024/md1.nc"),
}


def _run_cpptraj_solute_strip(sources: dict[str, tuple[str, str]], out_root: pathlib.Path, cpptraj_bin: str = "cpptraj", align_ca: bool = True) -> None:
    for rk, (prm, nc) in sources.items():
        odir = out_root / rk
        odir.mkdir(parents=True, exist_ok=True)
        sp_top = odir / "stripped.prmtop"
        sp_nc = odir / "stripped_s1.nc"
        if sp_top.exists() and sp_nc.exists():
            continue
        rms_line = "rms first :1-999@CA\n" if align_ca else ""
        deck = odir / "exp_s1.in"
        deck.write_text(
            f"parm {prm}\n"
            f"trajin {nc} 1 last 1\n"
            f"autoimage anchor :1-1040 fixed :1041\n"
            f"strip :WAT,HOH,Na+,Cl-,K+ parmout {sp_top}\n"
            f"{rms_line}"
            f"trajout {sp_nc} netcdf nobox\n"
            f"run\nquit\n",
            encoding="utf-8",
        )
        subprocess.run([cpptraj_bin, "-i", str(deck)], cwd=str(odir), check=True)


def build_solute_exports(work_dir: pathlib.Path, cpptraj_bin: str = "cpptraj") -> None:
    _run_cpptraj_solute_strip(RETAINED_RAW_SOURCES, work_dir / "3u7q_retained_audit", cpptraj_bin=cpptraj_bin, align_ca=True)


def build_extra_solute_exports(work_dir: pathlib.Path, cpptraj_bin: str = "cpptraj") -> None:
    _run_cpptraj_solute_strip(EXTRA_NOEXIT_RAW_SOURCES, work_dir / "3u7q_extra_completed_audit", cpptraj_bin=cpptraj_bin, align_ca=False)


def _compute_per_frame_bundle(export_dirs: dict[str, pathlib.Path], out_npz: pathlib.Path) -> None:
    arrays: dict[str, np.ndarray] = {}
    scale = core.EFIELD_E_A2_TO_MV_CM / 4.0
    for rk, edir in export_dirs.items():
        top = da.parse_amber_prmtop(edir / "stripped.prmtop")
        nc_p = edir / "stripped_aligned.nc" if (edir / "stripped_aligned.nc").exists() else (edir / "stripped_s1.nc")
        with netcdf_file(str(nc_p), "r", mmap=False) as f:
            xyz = np.array(f.variables["coordinates"][:], dtype=np.float64)
        s_co2, e_co2 = top.residue_atom_range(1041)
        oxy = [a for a in top.atom_names[s_co2:e_co2] if a.upper().startswith("O")]
        ia_fe = top.resolve_atom(1027, "FE")
        ib_c = top.resolve_atom(1041, "C")
        ic_o1 = top.resolve_atom(1041, oxy[0])
        ic_o2 = top.resolve_atom(1041, oxy[1])
        dist = da.distances_series(xyz, ia_fe, ib_c)
        ang1 = da.angles_series_deg(xyz, ia_fe, ib_c, ic_o1)
        ang2 = da.angles_series_deg(xyz, ia_fe, ib_c, ic_o2)
        non_aa = {r + 1 for r, rn in enumerate(top.residue_labels) if rn not in STANDARD_AA}
        prot_excl = TOML_SOLUTE_EXCL | non_aa
        prot_idx = np.array([i for i in range(top.n_atoms) if int(top.atom_res_idx_1based[i]) not in prot_excl], dtype=np.int32)
        q = top.charges_e[prot_idx]
        e_prot = np.empty(len(xyz), dtype=np.float64)
        for t in range(len(xyz)):
            pa, pb = xyz[t, ia_fe], xyz[t, ib_c]
            u = (pb - pa) / max(float(np.linalg.norm(pb - pa)), 1e-12)
            rv = pb[None, :] - xyz[t, prot_idx]
            r2 = np.sum(rv * rv, axis=1)
            if np.any(r2 < 2.25):
                raise RuntimeError(f"Probe collision (<1.5 A) in {rk} frame {t}")
            ir3 = 1.0 / (r2 * np.sqrt(r2))
            e_prot[t] = float(np.dot(scale * np.sum((q * ir3)[:, None] * rv, axis=0), u))
        arrays[f"{rk}_frame"] = np.arange(len(xyz), dtype=np.int32)
        arrays[f"{rk}_dist_A"] = dist.astype(np.float64)
        arrays[f"{rk}_theta_O_deg"] = ang1.astype(np.float64)
        arrays[f"{rk}_theta_O1_deg"] = ang2.astype(np.float64)
        arrays[f"{rk}_E_prot_eps4"] = e_prot.astype(np.float64)
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out_npz, **arrays)
    print(f"[SAVED] {out_npz} ({out_npz.stat().st_size} bytes)")


def export_group_b_npz(work_dir: pathlib.Path, out_npz: pathlib.Path) -> None:
    export_dirs = {
        "WT_md1": work_dir / "benchmark_v1_1" / "exports" / "3U7Q_E2_WT_md1",
        "WT_md2": work_dir / "benchmark_v1_1" / "exports" / "3U7Q_E2_WT_md2",
        "WT_md3": work_dir / "benchmark_v1_1" / "exports" / "3U7Q_E2_WT_md3",
    }
    for rk in RETAINED_RAW_SOURCES:
        export_dirs[rk] = work_dir / "3u7q_retained_audit" / rk
    _compute_per_frame_bundle(export_dirs, out_npz)


def export_extra_noexit_npz(work_dir: pathlib.Path, out_extra_npz: pathlib.Path) -> None:
    export_dirs = {rk: work_dir / "3u7q_extra_completed_audit" / rk for rk in EXTRA_NOEXIT_RAW_SOURCES}
    _compute_per_frame_bundle(export_dirs, out_extra_npz)


def verify_local_npz(npz_path: pathlib.Path, extra_npz_path: pathlib.Path) -> int:
    raw = npz_path.read_bytes()
    dig = hashlib.sha256(raw).hexdigest()
    assert dig == EXPECTED_NPZ_SHA256, f"SHA-256 mismatch on {npz_path.name}: {dig}"
    z = np.load(npz_path, allow_pickle=False)
    assert len(z.files) == 60
    d = z["V70A_data_md1_dist_A"].astype(float)
    a1 = z["V70A_data_md1_theta_O_deg"].astype(float)
    a2 = z["V70A_data_md1_theta_O1_deg"].astype(float)
    e = z["V70A_data_md1_E_prot_eps4"].astype(float)
    hit = (d <= 4.50) & (a1 >= 60.0) & (a1 <= 120.0) & (a2 >= 60.0) & (a2 <= 120.0)
    assert len(d) == 2000 and int((d <= 4.50).sum()) == 72 and int(hit.sum()) == 12
    assert round(float(e[hit].mean()), 6) == 2.365907 and round(float(e.mean()), 6) == -3.189241
    print(f"[PASS] {npz_path.name}: sha256={dig[:16]}..., 60 arrays (12x2000), V70A_data_md1 (72 prox, 12 hits, hit mean=+2.365907, all mean=-3.189241 MV/cm)")

    if extra_npz_path.exists():
        eraw = extra_npz_path.read_bytes()
        edig = hashlib.sha256(eraw).hexdigest()
        assert edig == EXPECTED_EXTRA_NPZ_SHA256, f"SHA-256 mismatch on {extra_npz_path.name}: {edig}"
        ez = np.load(extra_npz_path, allow_pickle=False)
        assert len(ez.files) == 15
        for rk, exp_prox, exp_hits, exp_out, exp_fmean in [
            ("V70A_extra_md4_att011", 1182, 79, 51, -2.467919),
            ("DM_extra_md4_att035", 10, 9, 9, 3.486375),
            ("DM_extra_md6_att024", 269, 101, 76, -4.682983),
        ]:
            ed = ez[f"{rk}_dist_A"].astype(float)
            ea1 = ez[f"{rk}_theta_O_deg"].astype(float)
            ea2 = ez[f"{rk}_theta_O1_deg"].astype(float)
            ee = ez[f"{rk}_E_prot_eps4"].astype(float)
            ehit = (ed <= 4.50) & (ea1 >= 60.0) & (ea1 <= 120.0) & (ea2 >= 60.0) & (ea2 <= 120.0)
            assert len(ed) == 2000 and int((ed <= 4.50).sum()) == exp_prox
            assert int(ehit.sum()) == exp_hits and int((ehit & (ed > 4.15)).sum()) == exp_out
            assert round(float(ee[ehit].mean()), 6) == exp_fmean
        print(f"[PASS] {extra_npz_path.name}: sha256={edig[:16]}..., 15 arrays (3x2000), all 3 extra no-exit runs verified.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-dir", type=pathlib.Path, default=pathlib.Path("/public/home/jbyin/DynEnzyScreen_work"))
    ap.add_argument("--out-npz", type=pathlib.Path, default=ROOT / "results" / "phase2_audits" / "3u7q_group_b_per_frame.npz")
    ap.add_argument("--out-extra-npz", type=pathlib.Path, default=ROOT / "results" / "phase2_audits" / "3u7q_extra_noexit_per_frame.npz")
    ap.add_argument("--verify-local", action="store_true", help="Verify local archived NPZ SHA-256 digests and checksums (default if no build/export flags are set).")
    ap.add_argument("--build-solute-exports", action="store_true")
    ap.add_argument("--export-npz", action="store_true")
    ap.add_argument("--build-extra-solute-exports", action="store_true")
    ap.add_argument("--export-extra-npz", action="store_true")
    args = ap.parse_args()
    if args.build_solute_exports:
        build_solute_exports(args.work_dir)
    if args.export_npz:
        export_group_b_npz(args.work_dir, args.out_npz)
    if args.build_extra_solute_exports:
        build_extra_solute_exports(args.work_dir)
    if args.export_extra_npz:
        export_extra_noexit_npz(args.work_dir, args.out_extra_npz)
    return verify_local_npz(args.out_npz, args.out_extra_npz)


if __name__ == "__main__":
    raise SystemExit(main())
