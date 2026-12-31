# DynEnzyScreen

**How Encounter Sampling Changes Electric-Field Comparisons in Enzyme Simulations**

*Jiabin Yin\*, Bin Zhu, Xiangyang Chen\**  
Frontiers Science Center for Transformative Molecules (FSCTM), Shanghai Key Laboratory for Molecular Engineering of Chiral Drugs, State Key Laboratory of Synergistic Chem-Bio Synthesis, School of Chemistry and Chemical Engineering, Zhangjiang Institute for Advanced Study, Shanghai Jiao Tong University, Shanghai, 200240, China.

---

## Overview

`DynEnzyScreen` is a reproducible computational geometry-and-electrostatics diagnostic protocol evaluated across **32 unique main-cohort MD trajectories (58,119 verified frames)** spanning four enzyme systems (**nitrogenase 3U7Q**, **human PLA2G15**, **human AOX1**, and **monomeric *Is*PETase**), supplemented by 16 archival 200 ns nitrogenase completion records and 3 expanded qualifying no-exit trajectories.

Key diagnostics included in this repository:
- **Radial sub-shell stratification & cumulative $J(R)$ curves** exposing opposite approach shells behind matched 4.50 Å occupancies;
- **Encounter-unit vs frame-level electric-field reweighting** governed by the sample covariance identity $\bar{E}_{\mathrm{frame}} - \bar{E}_{\mathrm{bout}} = \mathrm{Cov}(h_b, e_b)/\bar{h}$ and paired leave-one-trajectory-out (LOO) audits;
- **Frame-matched 2.40 Å pocket excluded-volume rotational references** ($SO(3)$ grids);
- **Additive whole-residue, backbone/side-chain, cofactor, probe-placement, and matched-mask explicit 5 Å / 8 Å water-shell LEF decompositions**;
- **Stage-resolved pre-MD relaxation tracking** (`inpcrd` → `min1` → `min2` → `heat` → `eq1a` → `eq1` → `eq2` → `prod_frame0`).

## Repository Contents

All **34 locally verified artifacts** listed in Supporting Information **Table S6** (`manuscript/SI_Tables_and_Provenance.md`) are included with exact SHA-256 checksums:
- `dynenzy_core.py`, `dynenzy_amber.py`: Core geometry, additive LEF projection, and read-only AMBER `cpptraj` export utilities.
- `configs/`: Benchmark TOML manifests (`benchmark_v1_1.toml`, `benchmark_petase_v1.toml`).
- `results/phase2_audits/`: Archived per-frame `.npz` bundles (`3u7q_group_b_per_frame.npz`, `3u7q_extra_noexit_per_frame.npz`, `pla2g15_2d_dist_ang.npz`), CSVs (`outer_shell.csv`, `radial_bins.csv`), and audit JSON receipts.
- `scripts/`: Standalone recomputation and figure scripts (`run_round3_audits.py`, `orientation_audit.py`, `export_group_b_per_frame_npz.py`, `plot_fig1_nature_deai.py`, `build_nature_figures_suite.py`).
- `reproduce_all_audits.py`: Entry point for strictly read-only verification and HPC command printout.

## Quick-Start Offline Verification

Install Python dependencies (`Python >= 3.10`):
```bash
pip install -r requirements.txt
```

Verify per-frame NPZ checksums and recompute all resampling, radial-shell, 9-pair LOO, 63-subbin LOO, and orientation statistics offline (no raw `.nc` trajectories required):
```bash
python scripts/export_group_b_per_frame_npz.py --verify-local
python scripts/run_round3_audits.py --data-dir results/phase2_audits
python scripts/orientation_audit.py
```

Print the exact upstream HPC `cpptraj` / AMBER trajectory audit commands:
```bash
python reproduce_all_audits.py --print-hpc-commands
```

## License

MIT License (see `LICENSE`).
