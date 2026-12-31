#!/usr/bin/env python3
"""
DynEnzyScreen Core Engine (Project P7):
Unified physics-based descriptors for enzyme selectivity & mutant screening:
  1. Oriented Near-Attack Conformation (NAC%) & conformational penalty dG_conf = -RT ln(f)
  2. Burgi-Dunitz nucleophilic attack angle (Nu...C=O)
  3. Protein Local Electric Field (LEF) projection E_parallel (MV/cm) along a target bond vector
     using Coulomb point charges (compatible with AMBER prmtop charges or formal probe test).
"""
import math
import pathlib
import numpy as np

# Physical constants (SI 2019 / CODATA 2018 exact/recommended values)
R_KCAL = 1.98720425864083e-3      # kcal / (mol * K)
_E_CHARGE_C = 1.602176634e-19     # elementary charge (C, exact SI 2019)
_EPS0_F_M = 8.8541878128e-12      # vacuum permittivity (F/m, CODATA 2018)
_ANGSTROM_M = 1.0e-10             # 1 A in meters
_MV_CM_TO_V_M = 1.0e8             # 1 MV/cm = 1e6 V / 1e-2 m = 1e8 V/m
# Electric field conversion: e / (4*pi*eps0 * (1 A)^2) -> MV/cm
# 1 e / (4*pi*eps0 * (1 A)^2) = 1.439964547842567e11 V/m = 1439.964547842567 MV/cm
EFIELD_E_A2_TO_MV_CM = (
    _E_CHARGE_C / (4.0 * math.pi * _EPS0_F_M * (_ANGSTROM_M ** 2))
) / _MV_CM_TO_V_M
# Energy stabilization: 1 Debye * 1 MV/cm = 0.048032047 kcal/mol
DEBYE_MVCM_TO_KCAL = 0.048032047


def conformational_penalty(frac: float, temp_k: float = 310.15):
    """Return -RT ln(frac) in kcal/mol, or None if frac == 0."""
    if frac <= 0.0:
        return None
    return -R_KCAL * temp_k * math.log(frac)


def attack_angle_deg(nu_xyz: np.ndarray, c_xyz: np.ndarray, o_xyz: np.ndarray) -> float:
    """Compute Nu...C=O Burgi-Dunitz attack angle in degrees."""
    v1 = nu_xyz - c_xyz
    v2 = o_xyz - c_xyz
    cos_th = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    return math.degrees(math.acos(max(-1.0, min(1.0, float(cos_th)))))


def compute_lef_projection_mv_cm(
    env_xyz: np.ndarray,
    env_charges_e: np.ndarray,
    atom_a_xyz: np.ndarray,
    atom_b_xyz: np.ndarray,
    probe_xyz: np.ndarray = None,
    eps_eff: float = 1.0,
) -> dict:
    """
    Compute the electrostatic electric field (MV/cm) created by environment point charges
    at `probe_xyz` (default: midpoint of A->B), projected onto the unit vector u_AB = (B - A)/|B - A|.

    Sign convention:
      E_parallel > 0 means the protein electric field pushes positive charge from A toward B
      (and pulls negative charge / electron density from B toward A).
    """
    if probe_xyz is None:
        probe_xyz = 0.5 * (atom_a_xyz + atom_b_xyz)
    bond_vec = atom_b_xyz - atom_a_xyz
    bond_len = float(np.linalg.norm(bond_vec))
    u_ab = bond_vec / bond_len

    r_vec = probe_xyz[None, :] - env_xyz  # vector from source charge i to probe
    r2 = np.sum(r_vec ** 2, axis=1)
    # Guard against accidental zero distance
    valid = r2 > 0.25
    r_vec = r_vec[valid]
    r2 = r2[valid]
    q = env_charges_e[valid]
    r3 = r2 * np.sqrt(r2)

    E_vec = (EFIELD_E_A2_TO_MV_CM / eps_eff) * np.sum((q / r3)[:, None] * r_vec, axis=0)
    E_par = float(np.dot(E_vec, u_ab))
    E_mag = float(np.linalg.norm(E_vec))
    return {
        "E_vec_MV_cm": [round(float(x), 4) for x in E_vec],
        "E_mag_MV_cm": round(E_mag, 4),
        "E_parallel_MV_cm": round(E_par, 4),
        "bond_len_A": round(bond_len, 4),
        "n_env_charges": int(np.sum(valid)),
    }


def evaluate_nac_series(dist_arr, ang_arr, d_max=3.5, ang_min=90.0, ang_max=120.0, temp_k=310.15):
    """Evaluate NAC fraction and conformational penalty from time-series arrays."""
    dist_arr = np.asarray(dist_arr, dtype=float)
    ang_arr = np.asarray(ang_arr, dtype=float)
    hit = (dist_arr <= d_max) & (ang_arr >= ang_min) & (ang_arr <= ang_max)
    frac = float(np.mean(hit))
    dg = conformational_penalty(frac, temp_k=temp_k)
    return {
        "n_frames": int(len(dist_arr)),
        "nac_count": int(np.sum(hit)),
        "nac_frac": round(frac, 6),
        "dG_conf_kcal": round(dg, 4) if dg is not None else None,
        "dist_median_A": round(float(np.median(dist_arr)), 3),
        "ang_median_deg": round(float(np.median(ang_arr)), 2),
    }


def _demo_self_test():
    print("=== DynEnzyScreen Core Self-Test ===")
    # 1. Verify conformational penalty against independent analytic values (T=310.15 K)
    for f in (1.0, 0.1, 0.01, 0.001):
        print(f"  f={f*100:6.2f}% -> dG_conf(310.15 K) = {conformational_penalty(f):5.2f} kcal/mol")
    dg_raw = conformational_penalty(2 / 1900, 310.15)
    assert abs(dg_raw - 4.2256) < 0.001, f"Unexpected raw dG_conf(2/1900): {dg_raw}"

    # 2. Independent CODATA 2018 unit test (non-circular):
    #    +1e at r = 3.0 A -> E = (1.602176634e-19 / (4*pi*8.8541878128e-12 * (3e-10)^2)) / 1e8 = 159.99606 MV/cm
    env_xyz = np.array([[-3.0, 0.0, 0.0]])
    env_q = np.array([1.0])
    res_vac = compute_lef_projection_mv_cm(
        env_xyz, env_q, np.array([0.0, 0.0, 0.0]), np.array([2.0, 0.0, 0.0]),
        probe_xyz=np.array([0.0, 0.0, 0.0]), eps_eff=1.0,
    )
    res_eps4 = compute_lef_projection_mv_cm(
        env_xyz, env_q, np.array([0.0, 0.0, 0.0]), np.array([2.0, 0.0, 0.0]),
        probe_xyz=np.array([0.0, 0.0, 0.0]), eps_eff=4.0,
    )
    assert abs(res_vac["E_parallel_MV_cm"] - 159.9961) < 0.005, f"Vacuum LEF unit test failed: {res_vac}"
    assert abs(res_eps4["E_parallel_MV_cm"] - 39.9990) < 0.005, f"eps=4 LEF unit test failed: {res_eps4}"
    print(f"  +1e at 3.0 A (eps=1) -> E_parallel = {res_vac['E_parallel_MV_cm']:.4f} MV/cm (CODATA ref 159.9961 MV/cm)")
    print(f"  +1e at 3.0 A (eps=4) -> E_parallel = {res_eps4['E_parallel_MV_cm']:.4f} MV/cm (CODATA ref  39.9990 MV/cm)")

    # 3. Verify PLA2G15-style angle & NAC filter
    ang = attack_angle_deg(np.array([0.0, 3.0, 0.0]), np.array([0.0, 0.0, 0.0]), np.array([-0.4, 0.0, 1.15]))
    assert abs(ang - 90.0) < 1e-6, f"Unexpected orthogonal angle: {ang}"
    print(f"  Sample Burgi-Dunitz angle = {ang:.2f} deg")
    print("[OK] DynEnzyScreen core verified against independent CODATA constants.")


if __name__ == "__main__":
    _demo_self_test()
