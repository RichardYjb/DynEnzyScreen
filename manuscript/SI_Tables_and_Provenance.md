# DynEnzyScreen supporting data and provenance

> The primary dataset comprises 58,119 frames from 32 unique trajectories across four enzyme systems. Seven additional 200 ns trajectories from the historical nitrogenase campaign enter sensitivity analyses only (Table S4C, Part 9). Fields are reported in MV/cm at ε_eff = 4. The IsPETase build logs specify `leaprc.protein.ff14SB`. The archived protein topologies have `CMAP_COUNT = 0`, which does not uniquely identify the force field.

## Note S1. Software Implementation, Trajectory Discovery Rules, Dielectric Storage Conventions & Offline Rebuild Scope

- **Read-only trajectory discovery, residue-identity guards & upstream NPZ/water-shell exports (`dynenzy_amber.py`, `scripts/export_group_b_per_frame_npz.py`, `water_shell_lef_ablation.py`)**: Source AMBER trajectories are discovered according to TOML manifest rules (`completed_segments_strict` enforcing per-segment `complete.json` boundaries for AOX1 at `stride = 1`; `completed_segments` at `stride = 10` for PLA2G15; `explicit_files` at `stride = 1` for 3U7Q and IsPETase). After `cpptraj autoimage` and Cα alignment, solute exports (`stripped.prmtop`, Frame-0 `init.inpcrd`, `stripped_aligned.nc`) pass automated atom-count, residue-order, `%FLAG CHARGE` (`18.2223` scaling), and finite-coordinate checks. Because `cpptraj closest` reorders unbonded cofactors during explicit-water extraction (e.g., shifting nitrogenase `FE2` from residue 1027 to 1020), `water_shell_lef_ablation.py` (`python3 water_shell_lef_ablation.py --work-dir <work-dir> --check-full-water`) automatically builds `solute_wat40.prmtop`/`solute_wat40.nc` via `cpptraj closest 40 <center> noimage oxygen`, resolves `FE2` and `CO2` by unique residue name, and evaluates the `:WAT,HOH`-excluded dry environment (`E_env_only` in `Table S3`) alongside `+5 Å` and `+8 Å` water shells. Running `python scripts/export_group_b_per_frame_npz.py` (with no arguments or `--verify-local`; imports `SciPy` `scipy.io.netcdf_file`) verifies the exact SHA-256 digests and checksums of both archived bundles (`3u7q_group_b_per_frame.npz` [60 arrays; `V70A_data_md1`: 72 proximal, 12 hits, hit mean `+2.365907`, all-frame mean `−3.189241 MV/cm`] and `3u7q_extra_noexit_per_frame.npz` [15 arrays across `mutate_Ala/md4/attempt_011/md1.nc`, `double_mutate/md4/attempt_035/md1.nc`, and `double_mutate/md6/attempt_024/md1.nc`]), whereas `--build-solute-exports --export-npz` and `--build-extra-solute-exports --export-extra-npz` re-extract them from raw AMBER `.prmtop`/`.nc` coordinates (agreeing within floating-point `float32` NetCDF trajectory tolerance `max|ΔE| ≤ 2 × 10⁻⁴ MV/cm`, distinct from exact SHA-256 file-digest verification of the archived `.npz` files).
- **JSON dielectric conventions & autocorrelation estimator (`dynenzy_core.py`, `run_phase2_audits.py`)**: The two `benchmark_details.json` receipts store raw projected fields at `ε_eff = 1`, whereas fields suffixed `eps4` in family-specific and water-shell audit JSONs are already scaled to `ε_eff = 4` (used strictly for uniform display, including explicit-water shells). For an `N`-frame distance or field series, normalized FFT autocorrelation pairs `(1, 2)` through `(2M − 1, 2M)` with `M = floor(min(floor(N/2), 500)/2) − 1` (lag `498` for `N = 2,000`; lag `360` for `N = 724`) are summed up to the last positive pair sum `S`, giving `τ_int = max(1, 1 + 2S)` and `N_eff = N / τ_int`.
- **Public workflow.** From the repository root, run `python -m pip install -r requirements.txt` in a clean Python 3.12 environment, then `python reproduce_all_audits.py --rebuild`. The workflow uses archived arrays, analysis records and PyMOL views to regenerate numerical outputs, SI data tables, figures and the TOC graphic. Private author inputs are needed for Word documents. Re-extracting coordinates requires the original AMBER files.
- **File provenance.** Table S6 covers 34 available files and six upstream digests. Its entry for `reproduce_all_audits.py` cites the historical version preserved under `provenance/905e425/`. The current driver stages that copy for file verification. See `ENVIRONMENT.md` for rendering dependencies.
- **Scope of the archived benchmark.** The historical `ablation_summary.json` remains available to reproduce the archive. Its author-defined categories mix experimental context with simulated poses and do not provide independent activity labels. Tables S2A and S2B report the geometric and experimental information separately.

---

## Table S1. Archived trajectory summaries and IsPETase structure preparation

### Table S1A. Archived benchmark for 17 trajectories (32,119 frames)

For nitrogenase, this table retains the historical single-O angle criterion (70°–135°) and selected-solute field mask excluding FeMo-co. Figure 5 and Table S2A use both angles (60°–120°). Table S4A lists both angular definitions and reports the protein-only fields separately. A67 and Q192 in the archive refer to variants V70A and H195Q. Topology positions 67 and 192 correspond to sequence positions 70 and 195. DM denotes V70A/H195Q. This set of 17 trajectories differs from that in Figure 1c.

| Family | System ID | T_MD | Env. | Len. | Str. | Frames | n_NAC | n_clean | Primary Axis | Fr-0 | NAC% | ΔG_conf (310.15 K) | Med (IQR) | NAC-Med | Coll. |
|---|---|---|---|---|---:|---:|---:|---:|---|:---:|---:|---:|---:|---:|---:|
| PLA2G15 | `PLA2G15_DPG_md1` | 310.0 K | Protein-only | ~196.5 ns | 10 | 1965 | 404 | 1965 | `attack_OG_to_C` | NO | 20.56% | 0.97 | -7.84 (5.38) | -9.49 | 0 |
| PLA2G15 | `PLA2G15_R22_md1` | 310.0 K | Protein-only | ~195.9 ns | 10 | 1959 | 131 | 1959 | `attack_OG_to_C` | YES | 6.69% | 1.67 | -5.72 (9.92) | -10.44 | 0 |
| PLA2G15 | `PLA2G15_B23_md1` | 310.0 K | Protein-only | ~196.5 ns | 10 | 1965 | 103 | 1965 | `attack_OG_to_C` | YES | 5.24% | 1.82 | -9.14 (2.95) | -11.16 | 0 |
| PLA2G15 | `PLA2G15_B23_md2` | 310.0 K | Protein-only | 200.0 ns | 10 | 2000 | 0 | 2000 | `attack_OG_to_C` | NO | 0.00% | n.o. | -7.25 (8.72) | — | 0 |
| AOX1 | `AOX1_ERL_md1` | 300.0 K | Solute (+FES/FAD) | 200.0 ns | 1 | 2000 | 0 | 2000 | `hydride_H2_to_SO` | NO | 0.00% | n.o. | -7.56 (5.59) | — | 0 |
| AOX1 | `AOX1_E2M_md1` | 300.0 K | Solute (+FES/FAD) | 200.0 ns | 1 | 2000 | 0 | 2000 | `c2_OR_to_C2` | NO | 0.00% | n.o. | 11.00 (33.37) | — | 0 |
| AOX1 | `AOX1_ETH_md1` | 300.0 K | Solute (+FES/FAD) | 200.0 ns | 1 | 2000 | 0 | 2000 | `hydride_H2_to_SO` | NO | 0.00% | n.o. | 1.81 (5.01) | — | 0 |
| AOX1 | `AOX1_ERL_tail_md1` | 300.0 K | Solute (+FES/FAD) | 200.0 ns | 1 | 2000 | 442 | 1999 | `alkyne_SO_to_CET` | NO | 22.10% | 0.93 | 0.97 (5.57) | 3.63 | 1 |
| AOX1 | `AOX1_E2M_tail_md1` | 300.0 K | Solute (+FES/FAD) | 190.0 ns | 1 | 1900 | 2 | 1771 | `alkyne_SO_to_CET` | NO | 0.11% | 4.23 | 5.63 (6.18) | 1.97 | 129 |
| AOX1 | `AOX1_ETH_tail_md1` | 300.0 K | Solute (+FES/FAD) | 180.0 ns | 1 | 1800 | 25 | 1785 | `alkyne_SO_to_CET` | NO | 1.39% | 2.64 | 0.51 (5.47) | 3.60 | 15 |
| 3U7Q | `3U7Q_E2_WT_md1` | 300.0 K | Solute (excl. FeMo-co) | 200.0 ns | 1 | 2000 | 206 | 2000 | `fe2_to_co2C_atC` | NO | 10.30% | 1.40 | -4.28 (5.27) | -3.28 | 0 |
| 3U7Q | `3U7Q_E2_WT_md2` | 300.0 K | Solute (excl. FeMo-co) | 200.0 ns | 1 | 2000 | 21 | 2000 | `fe2_to_co2C_atC` | NO | 1.05% | 2.81 | -3.35 (3.02) | -0.73 | 0 |
| 3U7Q | `3U7Q_E2_WT_md3` | 300.0 K | Solute (excl. FeMo-co) | 200.0 ns | 1 | 2000 | 10 | 2000 | `fe2_to_co2C_atC` | NO | 0.50% | 3.27 | -3.22 (3.66) | 0.19 | 0 |
| 3U7Q | `3U7Q_E2_A67_md1` | 300.0 K | Solute (excl. FeMo-co) | 180.6 ns | 1 | 1806 | 416 | 1806 | `fe2_to_co2C_atC` | NO | 23.03% | 0.90 | 0.82 (4.94) | 4.22 | 0 |
| 3U7Q | `3U7Q_E2_Q192_md1` | 300.0 K | Solute (excl. FeMo-co) | 72.4 ns | 1 | 724 | 2 | 724 | `fe2_to_co2C_atC` | YES | 0.28% | 3.63 | -6.13 (11.56) | -1.60 | 0 |
| 3U7Q | `3U7Q_E2_DM_md1` | 300.0 K | Solute (excl. FeMo-co) | 200.0 ns | 1 | 2000 | 51 | 2000 | `fe2_to_co2C_atC` | NO | 2.55% | 2.26 | -3.23 (8.74) | -2.35 | 0 |
| 3U7Q | `3U7Q_E2_DM_md2` | 300.0 K | Solute (excl. FeMo-co) | 200.0 ns | 1 | 2000 | 174 | 2000 | `fe2_to_co2C_atC` | NO | 8.70% | 1.50 | -3.92 (5.37) | -4.40 | 0 |

### Table S1B. Applicability-Boundary Stress Test — Unconstrained `IsPETase` Monomer (`HEMT`, 4 × 50 ns, 310.15 K, stride 1, protein-only)

| Variant | PDB | Pre-MD Init. NAC | Prod. Fr-0 | Strict NAC (≤ 3.5 Å, 90°–120°) | C09 ≤ 5.0 Å | Cleft ≤ 6.0 Å | Met161···O10 (Å) | Angle ≤ 5.0 Å Med (p90 / Max) | Angle ≤ 3.5 Å Med (Max, n) | Attack LEF | C=O LEF |
|---|---|:---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **WT** | `6EQE` | YES (91.0°) | NO | 0/1000 (0.0%, n≥90°=0) | 0.0% | 7.6% | n.o. | 33.6° (C03*) | n.o. | n.o. | -9.51 (C03*) |
| **ThermoPETase** | `6IJ6` | NO (89.5°) | NO | 0/1000 (0.0%, n≥90°=0) | 2.9% | 6.3% | 4.68 | 51.9° (64.5° / 71.4°) | 61.5° (71.4°, n=8) | -2.71 | -17.67 |
| **DuraPETase** | `6KY5` | YES (91.7°) | NO | 0/1000 (0.0%, n≥90°=0) | 4.6% | 4.8% | 4.10 | 60.2° (73.8° / 81.2°) | 66.6° (81.2°, n=26) | -6.00 | -22.22 |
| **FAST_PETase** | `7SH6` | YES (90.6°) | NO | 0/1000 (0.0%, n≥90°=0) | 4.9% | 20.5% | 3.82 | 60.1° (73.6° / 78.6°) | 65.0° (78.6°, n=34) | -6.47 | -20.41 |

### Table S1C. Stage-Resolved Pre-MD and Production `Ser160:OG···HEMT:C09` Distance and Attack Angle (`5XH3` Transplant → Minimization → Equilibration → Production Frame 0)

| Variant | Transplanted `inpcrd` | Post-`min1` | Post-`min2` (Unrestr.) | Post-`heat` | Post-`eq1a` | Post-`eq1` | Post-`eq2` (Equil End) | Prod Frame 0 (`autoimage`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **WT** | 2.59 Å / 91.0° | 2.72 Å / 88.0° | 2.99 Å / 73.3° | 3.09 Å / 71.1° | 2.88 Å / 84.2° | 3.09 Å / 72.1° | 7.75 Å / 95.4° | 7.93 Å / 89.9° |
| **ThermoPETase** | 2.46 Å / 89.5° | 2.67 Å / 85.3° | 3.04 Å / 72.4° | 3.06 Å / 68.5° | 3.20 Å / 79.5° | 2.94 Å / 71.5° | 3.48 Å / 40.5° | 7.48 Å / 83.7° |
| **DuraPETase** | 3.11 Å / 91.7° | 3.08 Å / 87.0° | 3.05 Å / 71.7° | 2.94 Å / 71.6° | 2.99 Å / 84.1° | 3.12 Å / 77.1° | 3.25 Å / 64.2° | 3.25 Å / 60.0° |
| **FAST_PETase** | 2.61 Å / 90.6° | 2.77 Å / 85.1° | 3.11 Å / 68.9° | 3.00 Å / 76.2° | 3.16 Å / 66.8° | 2.89 Å / 66.7° | 3.70 Å / 41.8° | 3.13 Å / 67.0° |

> Stage audit shows that after `min1`, the angles were below `90°` in all four structures (`85.1°–88.0°`; three crossed `90°` during `min1`, whereas `ThermoPETase` started at `89.45°`) and relaxed further during unrestrained minimization (`min2`, `68.9°–73.3°` at `d = 2.99–3.11 Å`), while the first recorded distance `> 5.0 Å` occurred at `eq2` for `WT` (`7.75 Å`; `7.93 Å / 89.9°` at `cpptraj autoimage` `prod_frame0` vs `75.64 Å` across the unimaged periodic box boundary) and at `prod_frame0` for `ThermoPETase` (`7.48 Å`).

With distance ≤3.50 Å and the upper angle bound fixed at 120°, the lower angle threshold affects how many of the four structures qualify initially, after Min1 and after Min2, in that order. Counts by threshold are 85° (4, 4, 0), 90° (3, 0, 0), 95° (0, 0, 0). All four structures lie below 85° after Min2.

---

## Table S2. Geometric thresholds, experimental context and PLA2G15 orientation

### Table S2A. Per-trajectory sensitivity to the minimum fraction of aligned frames

| Run | Hits / N | Hit % | ≥5% | ≥10% | ≥15% | ≥20% | ≥21% |
|---|---:|---:|:---:|:---:|:---:|:---:|:---:|
| DPG run 1 | 404/1,965 | 20.56% | Yes | Yes | Yes | Yes | No |
| R22 run 1 | 131/1,959 | 6.69% | Yes | No | No | No | No |
| B23 run 1 | 103/1,965 | 5.24% | Yes | No | No | No | No |
| B23 run 2 | 0/2,000 | 0.00% | No | No | No | No | No |
| ERL head-in | 0/2,000 | 0.00% | No | No | No | No | No |
| E2M head-in | 0/2,000 | 0.00% | No | No | No | No | No |
| ETH head-in | 0/2,000 | 0.00% | No | No | No | No | No |
| ERL tail-in | 442/2,000 | 22.10% | Yes | Yes | Yes | Yes | Yes |
| E2M tail-in | 2/1,900 | 0.11% | No | No | No | No | No |
| ETH tail-in | 25/1,800 | 1.39% | No | No | No | No | No |
| WT run 1 | 114/2,000 | 5.70% | Yes | No | No | No | No |
| WT run 2 | 12/2,000 | 0.60% | No | No | No | No | No |
| WT run 3 | 8/2,000 | 0.40% | No | No | No | No | No |
| V70A run 1 | 342/1,806 | 18.94% | Yes | Yes | Yes | No | No |
| H195Q run 1 | 3/724 | 0.41% | No | No | No | No | No |
| DM run 1 | 40/2,000 | 2.00% | No | No | No | No | No |
| DM run 2 | 152/2,000 | 7.60% | Yes | No | No | No | No |
| V70A unmon. run 2 | 0/2,000 | 0.00% | No | No | No | No | No |
| V70A unmon. run 3 | 0/2,000 | 0.00% | No | No | No | No | No |
| H195Q unmon. run 2 | 0/2,000 | 0.00% | No | No | No | No | No |
| H195Q unmon. run 3 | 29/2,000 | 1.45% | No | No | No | No | No |

The first 17 rows correspond to Figure 5. The last four are unmonitored nitrogenase trajectories in Group A (Table S4A). We used both Fe2–C–O angles (60°–120°) and a 4.50 Å distance cutoff in all nitrogenase rows. PLA2G15 and AOX1 use the reaction-specific criteria in Section 2.4. Yes indicates that the unrounded occupancy reached the indicated threshold. These cutoffs illustrate sensitivity to the rule and do not define catalytic activity.

#### Fixed-Angle `60°–120°` Single-O vs Dual-O Control on `3U7Q A67_md1` (`N = 1806`)

| `A67_md1` Fixed-Window Control | Orientation Criterion (`d ≤ 4.50 Å`) | Hits / Total | Occupancy |
|---|---|---:|---:|
| Single-O (`O`) | `60° ≤ θ(O) ≤ 120°` | 368 / 1,806 | 20.38% |
| Single-O (`O1`) | `60° ≤ θ(O1) ≤ 120°` | 374 / 1,806 | 20.71% |
| Dual-O (`O` & `O1`) | Both `O` and `O1` inside `60°–120°` | 342 / 1,806 | **18.94%** |

> Within the fixed `60°–120°` window, `26` frames satisfy only `O` and `32` frames satisfy only `O1`; requiring dual-O drops occupancy below the `20%` cutoff. Separately, under the original `70°–135°` window (which also alters the angle range), `O` gives `416/1,806 (23.03%)` vs swapped `O1` `453/1,806 (25.08%)`.

### Table S2B. Experimental context by compound or variant and the corresponding simulated conditions

| Enzyme | Ligand or variant | Simulated pose or cohort | Experimental context |
|---|---|---|---|
| PLA2G15 | DPG | Primary sn-1 ester, one run | DOPG substrate [15,16] |
| PLA2G15 | R22 | Secondary sn-2 ester, one run | R,R-2,2'-BMP differs from B23 in stereochemistry and acyl position [16] |
| PLA2G15 | B23 | Primary sn-3' ester, two runs | S,S-2,3'-BMP is hydrolyzed by PLA2G15 [16] |
| AOX1 | ERL | Head-in and tail-in, one run each | Erlotinib inactivation efficiency 0.43 min⁻¹ μM⁻¹ [18] |
| AOX1 | E2M | Head-in and tail-in, one run each | 2-Methylerlotinib inactivation efficiency 0.21 min⁻¹ μM⁻¹ [18] |
| AOX1 | ETH | Head-in and tail-in, one run each | No detectable inactivation by 4H-erlotinib under the assay conditions [18] |
| Nitrogenase | WT | Three Group A runs shared with Group B | About 10% of electron flux to formate [19] |
| Nitrogenase | V70A | One archived and two additional unmonitored Group A runs | About 30% of electron flux to formate [19] |
| Nitrogenase | H195Q | One archived and two additional unmonitored Group A runs | Little to no electron flux to formate [19] |
| Nitrogenase | V70A/H195Q | Two Group A runs shared with Group B | About 20% of electron flux to formate [19] |

Repeated runs and alternative starting poses share the same experimental observation. For AOX1, the reported inactivation efficiencies are k_inact/K_I. For nitrogenase, the percentages describe electron allocation to formate. Neither quantity is an MD occupancy. Reference numbers follow the main text.

### Table S2C. Human PLA2G15 (310.0 K) Joint NAC% Angle-Window Sensitivity (`d ≤ 3.5 Å`), Same-Distance Conditional Angle Rates & Post-Hoc Narrow Shells

| System ID | Ester Site | d ≤ 3.5 Å (n/N) | NAC% [85°,120°] | NAC% [90°,120°] | NAC% [95°,120°] | Cond. [90°,120°] \| d≤3.5 Å | Post-Hoc 2.90–3.10 Å | Q1 / Q2 / Q3 / Q4 NAC% | C=O LEF All / NAC |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| `PLA2G15_DPG_md1` | Primary sn-1 (C25=O10) | 91.96% (1807/1965) | 37.61% | **20.56%** | 8.50% | 404/1807 (22.36%) | 173/758 (22.82%) | 24.2% / 13.7% / 37.1% / 7.3% | -16.93 / -17.45 |
| `PLA2G15_R22_md1` | Secondary sn-2 (C7=O9) | 61.15% (1198/1959) | 15.42% | **6.69%** | 2.04% | 131/1198 (10.93%) | 70/511 (13.70%) | 18.0% / 2.0% / 4.3% / 2.5% | -12.91 / -15.34 |
| `PLA2G15_B23_md1` | Primary sn-3' (C25=O10) | 99.29% (1951/1965) | 17.00% | **5.24%** | 1.32% | 103/1951 (5.28%) | 39/952 (4.10%) | 8.6% / 2.9% / 4.3% / 5.3% | -15.25 / -16.82 |
| `PLA2G15_B23_md2` | Primary sn-3' (C25=O10) | 64.60% (1292/2000) | 0.05% | **0.00%** | 0.00% | 0/1292 (0.00%) | 0/209 (0.00%) | 0.0% / 0.0% / 0.0% / 0.0% | -12.27 / n.o. |

> *Post-hoc narrow-shell sensitivity (`2.80–3.20 Å` / `2.95–3.05 Å`, sharing frames with `2.90–3.10 Å`)*: `DPG` `23.79%` / `25.26%`, `R22` `13.04%` / `13.65%`, `B23 md1` `5.36%` / `4.57%`, `B23 md2` `0.00%` / `0.00%`. Four `0.05 Å` sub-slices across `(2.90, 3.10] Å` (`DPG` vs `R22` vs `B23 md1` vs `B23 md2`): `(2.90, 2.95]` `50/241 (20.7%)` vs `21/136 (15.4%)` vs `10/229 (4.4%)` vs `0/21 (0%)`; `(2.95, 3.00]` `57/216 (26.4%)` vs `19/144 (13.2%)` vs `11/250 (4.4%)` vs `0/33 (0%)`; `(3.00, 3.05]` `42/176 (23.9%)` vs `18/127 (14.2%)` vs `12/253 (4.7%)` vs `0/56 (0%)`; `(3.05, 3.10]` `24/125 (19.2%)` vs `12/104 (11.5%)` vs `6/220 (2.7%)` vs `0/99 (0%)`. Equal-run `B23` proximity (`(99.29% + 64.60%)/2 = 81.94%`) is lower than `DPG` (`91.96%`), so proximity reversal applies specifically to `B23 md1`, whereas low conditional pass rates hold in both `B23` trajectories.

### Table S2C (Sub-table). All-Clean Carbonyl (`C→O`) Oxyanion-Hole Sub-Backbone (`N–H` Amide vs Remaining `CαHα + C=O` Backbone) and Side-Chain Decomposition (`MV/cm`, `ε_eff = 4`; Signed Ratios Use Each Residue's Whole or Backbone Mean as Denominator)

| System (`n_clean`) | Residue (Precursor) | Whole | Total BB | Amide `N–H` | Other BB (`CαHα+C=O`) | Side Chain | `N–H` / Whole | `N–H` / BB | `d(N···O) ≤ 3.5 Å` | `q_NH` (*e*) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `PLA2G15_DPG_md1` (1965) | `ASH13` (`Asp46`) | -6.631 | -4.989 | -2.486 | -2.503 | -1.642 | 37.5% | 49.8% | 90.7% | -0.1438 |
| `PLA2G15_DPG_md1` (1965) | `MET166` (`Met199`) | -4.721 | -3.249 | -1.144 | -2.105 | -1.471 | 24.2% | 35.2% | 57.0% | -0.1438 |
| `PLA2G15_R22_md1` (1959) | `ASH13` (`Asp46`) | -4.400 | -2.817 | -1.455 | -1.362 | -1.583 | 33.1% | 51.7% | 66.3% | -0.1438 |
| `PLA2G15_R22_md1` (1959) | `MET166` (`Met199`) | -3.153 | -2.119 | -0.696 | -1.423 | -1.034 | 22.1% | 32.9% | 23.4% | -0.1438 |
| `PLA2G15_B23_md1` (1965) | `ASH13` (`Asp46`) | -6.280 | -4.945 | -3.089 | -1.856 | -1.335 | 49.2% | 62.5% | 99.0% | -0.1438 |
| `PLA2G15_B23_md1` (1965) | `MET166` (`Met199`) | -5.211 | -3.610 | -1.518 | -2.091 | -1.601 | 29.1% | 42.1% | 63.9% | -0.1438 |
| `PLA2G15_B23_md2` (2000) | `ASH13` (`Asp46`) | -3.616 | -3.331 | -2.772 | -0.559 | -0.285 | 76.7% | 83.2% | 74.0% | -0.1438 |
| `PLA2G15_B23_md2` (2000) | `MET166` (`Met199`) | -4.583 | -3.183 | -1.212 | -1.971 | -1.400 | 26.5% | 38.1% | 57.9% | -0.1438 |

Across all 1,965 clean DPG frames, backbone atoms accounted for 75.2% and 68.8% of the respective ASH13 and MET166 mean contributions. Each percentage uses the corresponding whole-residue mean as denominator.

---

## Table S3. State-Conditional Explicit 5 Å & 8 Å Water-Shell LEF Ablation & Direct Untruncated NAC Full-Water Audit (v3, ε_eff = 4, 0 Collisions)

> 3U7Q uses unified strict dual-oxygen `[60°, 120°]` NAC frames matching Figure 2. Full-water audits directly evaluate untruncated periodic solvent boxes on **100% of all 131 stride-10 audited NAC frames** (drawn from 778 stride-10 audited frames / 1,302 full-trajectory NAC frames; `0/131` truncated, `max |ΔE| = 0.0000 MV/cm`) alongside 10-frame All-clean checks. In `3U7Q V70A`, `Sol-All`, `Prot-All`, and `Sol-Bnd` flip median sign at +8 Å, whereas `Sol-Dis` is already negative dry (`−0.42 → −1.92 MV/cm`).

| System | Subset (n) | WAT ≤5/≤8 Å | Dry Env | +5 Å WAT | +8 Å WAT | ρ5 / ρ8 | Med Sign (+5/+8) | Frame Agree (+5/+8) | Direct Full-WAT Audit |
|---|---|---:|---:|---:|---:|---:|:---:|:---:|---|
| `PLA2G15_DPG_md1` | Prot-Only All-clean (197) | 0.01 / 0.7 | -17.23 | -17.30 | -17.00 | 1.00 / 0.99 | Y/Y | 100.0%/100.0% | 0/10 trunc (0.0000) |
| `PLA2G15_DPG_md1` | Solute All-clean (197) | 0.01 / 0.7 | -17.23 | -17.30 | -17.00 | 1.00 / 0.99 | Y/Y | 100.0%/100.0% | 0/10 trunc (0.0000) |
| `PLA2G15_DPG_md1` | Solute Bound-non-NAC (160) | 0.00 / 0.6 | -17.08 | -17.08 | -16.88 | 1.00 / 0.99 | Y/Y | 100.0%/100.0% | — |
| `PLA2G15_DPG_md1` | Solute Dissociated (0) | — | — | — | — | — | — | — | — |
| `PLA2G15_DPG_md1` | Solute NAC-clean (37) | 0.03 / 0.7 | -17.86 | -17.97 | -18.16 | 0.99 / 0.98 | Y/Y | 100.0%/100.0% | 0/37 NAC trunc (0.0000) |
| `PLA2G15_DPG_md1` | Prot-Only NAC-clean (37) | 0.03 / 0.7 | -17.86 | -17.97 | -18.16 | 0.99 / 0.98 | Y/Y | 100.0%/100.0% | 0/37 NAC trunc (0.0000) |
| `AOX1_ERL_tail_md1` | Prot-Only All-clean (200) | 2.23 / 10.0 | 4.28 | 7.78 | 9.07 | 0.40 / 0.36 | Y/Y | 98.5%/99.0% | 0/10 trunc (0.0000) |
| `AOX1_ERL_tail_md1` | Solute All-clean (200) | 2.23 / 10.0 | 5.67 | 9.13 | 10.35 | 0.42 / 0.38 | Y/Y | 100.0%/100.0% | 0/10 trunc (0.0000) |
| `AOX1_ERL_tail_md1` | Solute Bound-non-NAC (62) | 1.85 / 7.6 | 4.20 | 8.73 | 9.86 | 0.72 / 0.65 | Y/Y | 100.0%/100.0% | — |
| `AOX1_ERL_tail_md1` | Solute Dissociated (91) | 2.49 / 12.7 | 6.85 | 9.30 | 11.01 | 0.35 / 0.29 | Y/Y | 100.0%/100.0% | — |
| `AOX1_ERL_tail_md1` | Solute NAC-clean (47) | 2.19 / 8.0 | 5.24 | 9.11 | 9.92 | 0.24 / 0.16 | Y/Y | 100.0%/100.0% | 0/47 NAC trunc (0.0000) |
| `AOX1_ERL_tail_md1` | Prot-Only NAC-clean (47) | 2.19 / 8.0 | 3.98 | 7.84 | 8.77 | 0.33 / 0.26 | Y/Y | 100.0%/100.0% | 0/47 NAC trunc (0.0000) |
| `3U7Q_E2_WT_md1` | Prot-Only All-clean (200) | 3.94 / 14.1 | -4.56 | -5.09 | -5.60 | 0.62 / 0.54 | Y/Y | 88.0%/85.0% | 0/10 trunc (0.0000) |
| `3U7Q_E2_WT_md1` | Solute All-clean (200) | 3.94 / 14.1 | -3.98 | -4.51 | -5.09 | 0.62 / 0.54 | Y/Y | 85.5%/81.0% | 0/10 trunc (0.0000) |
| `3U7Q_E2_WT_md1` | Solute Bound-non-NAC (100) | 3.24 / 12.5 | -2.93 | -3.85 | -4.63 | 0.52 / 0.48 | Y/Y | 77.0%/75.0% | — |
| `3U7Q_E2_WT_md1` | Solute Dissociated (85) | 4.95 / 16.4 | -6.35 | -7.68 | -6.61 | 0.57 / 0.50 | Y/Y | 94.1%/88.2% | — |
| `3U7Q_E2_WT_md1` | Solute NAC-clean (15) | 2.93 / 11.9 | -3.21 | -1.02 | -3.67 | 0.58 / 0.62 | Y/Y | 93.3%/80.0% | 0/15 NAC trunc (0.0000) |
| `3U7Q_E2_WT_md1` | Prot-Only NAC-clean (15) | 2.93 / 11.9 | -3.46 | -1.70 | -4.17 | 0.65 / 0.65 | Y/Y | 86.7%/80.0% | 0/15 NAC trunc (0.0000) |
| `3U7Q_E2_A67_md1` | Prot-Only All-clean (181) | 3.37 / 14.1 | 0.25 | 0.83 | -0.82 | 0.79 / 0.74 | Y/N | 86.2%/72.9% | 2/10 spot10 trunc (prod fr 1600,1800 dissoc d>52Å; Δ=1.62) |
| `3U7Q_E2_A67_md1` | Solute All-clean (181) | 3.37 / 14.1 | 0.62 | 1.15 | -0.51 | 0.79 / 0.73 | Y/N | 84.5%/75.7% | 2/10 spot10 trunc (prod fr 1600,1800 dissoc d>52Å; Δ=1.62) |
| `3U7Q_E2_A67_md1` | Solute Bound-non-NAC (112) | 1.55 / 11.4 | 1.05 | 0.91 | -1.05 | 0.85 / 0.80 | Y/N | 88.4%/75.0% | — |
| `3U7Q_E2_A67_md1` | Solute Dissociated (37) | 11.11 / 26.6 | -0.42 | -1.94 | -1.92 | 0.42 / 0.40 | Y/Y | 64.9%/64.9% | — |
| `3U7Q_E2_A67_md1` | Solute NAC-clean (32) | 0.78 / 9.2 | 5.11 | 3.95 | 1.48 | 0.81 / 0.81 | Y/Y | 93.8%/90.6% | 0/32 NAC trunc (0.0000) |
| `3U7Q_E2_A67_md1` | Prot-Only NAC-clean (32) | 0.78 / 9.2 | 4.72 | 3.64 | 1.31 | 0.82 / 0.82 | Y/Y | 96.9%/78.1% | 0/32 NAC trunc (0.0000) |

### Table S3 (Sub-table A). Matched-Mask (`Protein-Only` vs `Selected-Solute`) Subset Medians and Means on `3U7Q_E2_A67_md1` (`wat40` Cap; Sample Medians Are Non-Additive)

| Mask | Subset (`n`) | Dry Med | `+5 Å` Med | `+8 Å` Med | Dry Mean | `+8 Å` Mean |
|---|---|---:|---:|---:|---:|---:|
| Protein-Only | All-clean (`181`) | +0.25 | +0.83 | -0.82 | +0.93 | -1.25 |
| Protein-Only | NAC-clean (100% full-box verified) (`32`) | +4.72 | +3.64 | +1.31 | +4.12 | +1.40 |
| Protein-Only | Non-NAC-clean (`149`) | -0.30 | -0.24 | -1.71 | +0.24 | -1.81 |
| Protein-Only | Bound non-NAC (d ≤ 5 Å) (`112`) | +0.72 | +0.61 | -1.31 | +0.99 | -1.46 |
| Protein-Only | Dissociated (d > 5 Å) (`37`) | -0.73 | -2.28 | -2.19 | -2.01 | -2.89 |
| Selected-Solute | All-clean (`181`) | +0.62 | +1.15 | -0.51 | +1.23 | -0.94 |
| Selected-Solute | NAC-clean (100% full-box verified) (`32`) | +5.11 | +3.95 | +1.48 | +4.43 | +1.71 |
| Selected-Solute | Non-NAC-clean (`149`) | +0.02 | +0.26 | -1.44 | +0.55 | -1.51 |
| Selected-Solute | Bound non-NAC (d ≤ 5 Å) (`112`) | +1.05 | +0.91 | -1.05 | +1.30 | -1.15 |
| Selected-Solute | Dissociated (d > 5 Å) (`37`) | -0.42 | -1.94 | -1.92 | -1.73 | -2.61 |

### Table S3 (Sub-table B). Direct 10-Frame Periodic Full-Box `≤ 8.0 Å` Water-Oxygen Count Verification on `3U7Q_E2_A67_md1`

| Stride-10 Index | Raw Prod Frame (0-based) | `d(Fe2···C)` (Å) | State | `wat40` Waters `≤ 8.0 Å` | Full-Box Waters `≤ 8.0 Å` | Truncated Waters `≤ 8.0 Å` |
|---:|---:|---:|---|---:|---:|---:|
| 0 | 0 | 4.700 | `bound_le5A` | 3 | 3 | **0** |
| 20 | 200 | 4.144 | `bound_le5A` | 10 | 10 | **0** |
| 40 | 400 | 4.106 | `bound_le5A` | 10 | 10 | **0** |
| 60 | 600 | 4.220 | `bound_le5A` | 11 | 11 | **0** |
| 80 | 800 | 3.972 | `bound_le5A` | 13 | 13 | **0** |
| 100 | 1000 | 7.180 | `dissociated_gt5A` | 12 | 12 | **0** |
| 120 | 1200 | 5.305 | `dissociated_gt5A` | 19 | 19 | **0** |
| 140 | 1400 | 4.786 | `bound_le5A` | 14 | 14 | **0** |
| 160 | 1600 | 68.820 | `dissociated_gt5A` | 35 | 65 | **30** |
| 180 | 1800 | 52.025 | `dissociated_gt5A` | 37 | 67 | **30** |

---

## Table S4A. Nitrogenase 3U7Q (300.0 K) — Group A Unfiltered Ensemble (`n = 11` Trajectories, 20,530 Frames; Shares 5 Runs* with Group B)

The four additional unmonitored runs are distinct from the historical campaign in Table S4C, Part 9. The two V70A runs (A67_unfilt_md2 and A67_unfilt_md3) contributed 4,000 frames with no hits. The H195Q counterparts contributed 4,000 frames with 29 hits. A trajectory with no aligned frame contributes to the occupancy denominator but has no hit-conditioned field mean.

| System | N | Dist ≤ 4.5 Å | Orig O | Dual-O [60°,120°] (ΔG 300 K) | Dual-O [45°,135°] | min≥70° | H1 / H2 | Dual-O Med (Sol / Prot) | Prot Mean: pos192 + Rest = Total | Exit >9 Å / d_med | Full-Traj N_eff (d / E) |
|---|---:|---:|---:|---:|---:|---:|---|---:|---|---|---:|
| `3U7Q_E2_WT_md1`* | 2000 | 42.80% | 10.30% | **5.70%** (1.71) | 15.00% | 2.65% | 2.3% / 9.1% | -3.68 / **-4.29** | HIE192 -1.06 + (-3.26) = **-4.32** | core unfilt. | 8.8 / 54.7 |
| `3U7Q_E2_WT_md2`* | 2000 | 91.15% | 1.05% | **0.60%** (3.05) | 1.75% | 0.40% | 0.8% / 0.4% | +2.84 / **+2.00** | HIE192 +1.94 + (-0.17) = **+1.78** | core unfilt. | 37.2 / 23.0 |
| `3U7Q_E2_WT_md3`* | 2000 | 2.25% | 0.50% | **0.40%** (3.29) | 0.70% | 0.25% | 0.7% / 0.1% | -1.35 / **-2.05** | HIE192 -0.12 + (-2.09) = **-2.21** | core unfilt. | 9.3 / 69.2 |
| `3U7Q_E2_A67_md1` | 1806 | 62.74% | 23.03% | **18.94%** (0.99) | 35.27% | 10.19% | 32.1% / 5.8% | +4.46 / **+4.12** | HIE192 +5.73 + (-1.62) = **+4.12** | core unfilt. | 8.9 / 8.7 |
| `3U7Q_E2_Q192_md1` | 724 | 1.66% | 0.28% | **0.41%** (3.27) | 0.55% | 0.28% | 0.8% / 0.0% | -5.34 / **-5.91** | GLN192 -1.34 + (-2.00) = **-3.33** | core unfilt. | 3.5 / 6.0 |
| `3U7Q_E2_DM_md1`* | 2000 | 4.00% | 2.55% | **2.00%** (2.33) | 3.40% | 1.20% | 0.0% / 4.0% | -2.52 / **-2.79** | GLN192 -2.82 + (-0.45) = **-3.27** | core unfilt. | 9.0 / 8.3 |
| `3U7Q_E2_DM_md2`* | 2000 | 29.95% | 8.70% | **7.60%** (1.54) | 11.90% | 5.75% | 6.6% / 8.6% | -4.47 / **-5.30** | GLN192 -2.33 + (-3.09) = **-5.42** | core unfilt. | 9.4 / 24.1 |
| `3U7Q_E2_A67_unfilt_md2` | 2000 | 0.00% | 0.00% | **0.00%** (n.o.) | 0.00% | 0.00% | 0.0% / 0.0% | n.o. | n.o. (bulk exit) | 0.3 ns / 58.6 Å | 35.7 / 151.7 |
| `3U7Q_E2_A67_unfilt_md3` | 2000 | 0.00% | 0.00% | **0.00%** (n.o.) | 0.00% | 0.00% | 0.0% / 0.0% | n.o. | n.o. (bulk exit) | 0.0 ns / 59.2 Å | 50.5 / 94.3 |
| `3U7Q_E2_Q192_unfilt_md2` | 2000 | 0.00% | 0.00% | **0.00%** (n.o.) | 0.00% | 0.00% | 0.0% / 0.0% | n.o. | n.o. (bulk exit) | 0.8 ns / 59.4 Å | 9.1 / 88.7 |
| `3U7Q_E2_Q192_unfilt_md3` | 2000 | 13.30% | 2.20% | **1.45%** (2.52) | 3.25% | 0.80% | 2.9% / 0.0% | -2.52 / **-2.99** | GLN192 -1.64 + (-1.04) = **-2.68** | 31.6 ns / 50.4 Å | 9.8 / 31.4 |

## Table S4B. Nitrogenase 3U7Q (300.0 K) — Group B Cavity-Retained Multi-Replicate Selection (`n = 12`, `3 × 200 ns/variant`, 24,000 Frames; Shares 5 Runs* with Group A)

> Group B includes three WT runs and three retained runs for each mutant. The WT runs and DM runs 1 and 2 are shared with Group A. We used a 4.50 Å distance cutoff and both 60°–120° angle criteria. An interruption of at least five consecutive frames beyond the cutoff separates two contacts at the 0.1 ns sampling interval. The 4.15–4.50 Å column reports the angular pass rate among outer-shell frames.

| System | N | Dist ≤ 4.5 Å | Dual-O [60°,120°] (ΔG 300 K) | Dual-O [45°,135°] | min≥70° | P(60\|d≤4.5) | Bouts (≤4.5 Å) | 4.15–4.50 Å (%) | H1 / H2 | Dual-O Med (Sol / Prot) | Prot Mean: pos192 + Rest = Total | Full-Traj N_eff |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|---:|
| `3U7Q_E2_WT_md1`* | 2000 | 42.80% | **5.70%** (1.71) | 15.00% | 2.65% | 13.3% | 41 | 14.6% | 2.3% / 9.1% | -3.68 / **-4.29** | HIE192 -1.06 + (-3.26) = **-4.32** | 8.8 / 54.7 |
| `3U7Q_E2_WT_md2`* | 2000 | 91.15% | **0.60%** (3.05) | 1.75% | 0.40% | 0.7% | 9 | 1.9% | 0.8% / 0.4% | +2.84 / **+2.00** | HIE192 +1.94 + (-0.17) = **+1.78** | 37.2 / 23.0 |
| `3U7Q_E2_WT_md3`* | 2000 | 2.25% | **0.40%** (3.29) | 0.70% | 0.25% | 17.8% | 7 | 19.4% | 0.7% / 0.1% | -1.35 / **-2.05** | HIE192 -0.12 + (-2.09) = **-2.21** | 9.3 / 69.2 |
| `V70A_data_md1` | 2000 | 3.60% | **0.60%** (3.05) | 1.20% | 0.40% | 16.7% | 13 | 13.2% | 1.1% / 0.1% | +1.51 / **+0.98** | HIE192 +0.82 + (+1.54) = **+2.37** | 14.0 / 20.4 |
| `V70A_data_md2` | 2000 | 67.95% | **4.60%** (1.84) | 15.70% | 2.05% | 6.8% | 22 | 5.4% | 5.0% / 4.2% | -5.70 / **-6.06** | HIE192 +0.27 + (-6.10) = **-5.83** | 20.0 / 7.9 |
| `V70A_data_md3` | 2000 | 88.45% | **7.95%** (1.51) | 17.35% | 4.00% | 9.0% | 3 | 7.7% | 7.2% / 8.7% | +3.62 / **+3.16** | HIE192 +3.64 + (-0.86) = **+2.78** | 65.4 / 14.5 |
| `DM_data_md1`* | 2000 | 4.00% | **2.00%** (2.33) | 3.40% | 1.20% | 50.0% | 32 | 48.1% | 0.0% / 4.0% | -2.52 / **-2.79** | GLN192 -2.82 + (-0.45) = **-3.27** | 9.0 / 8.3 |
| `DM_data_md2`* | 2000 | 29.95% | **7.60%** (1.54) | 11.90% | 5.75% | 25.4% | 65 | 47.8% | 6.6% / 8.6% | -4.47 / **-5.30** | GLN192 -2.33 + (-3.09) = **-5.42** | 9.4 / 24.1 |
| `DM_data_md3` | 2000 | 4.80% | **3.05%** (2.08) | 3.90% | 2.05% | 63.5% | 63 | 62.1% | 2.0% / 4.1% | +5.08 / **+5.18** | GLN192 -1.64 + (+6.01) = **+4.36** | 59.5 / 6.8 |
| `H195Q_data_md1` | 2000 | 2.55% | **0.45%** (3.22) | 1.55% | 0.20% | 17.6% | 5 | 19.4% | 0.9% / 0.0% | -2.57 / **-2.97** | GLN192 -4.49 + (+1.42) = **-3.07** | 6.8 / 8.4 |
| `H195Q_data_md2` | 2000 | 6.10% | **0.60%** (3.05) | 1.60% | 0.30% | 9.8% | 15 | 16.7% | 0.3% / 0.9% | +2.51 / **+2.31** | GLN192 +1.41 + (+1.14) = **+2.56** | 39.7 / 17.0 |
| `H195Q_data_md3` | 2000 | 2.50% | **0.50%** (3.16) | 1.25% | 0.20% | 20.0% | 2 | 18.9% | 1.0% / 0.0% | -4.86 / **-5.27** | GLN192 -6.25 + (+0.94) = **-5.31** | 17.8 / 17.2 |

> Note on `Full-Traj N_eff`: All 12 Group B rows report unified `N_eff (d / E_prot)` from `audit_3u7q_neff_v2.json` (recomputed directly from `3u7q_group_b_per_frame.npz` using consecutive lag pairs `(1, 2)` through `(497, 498)` matching §2.3 and Table S4A). The original historical receipt `audit_3u7q_retained_s1.json` is preserved unedited on disk (where an uncapped lag window shifted `d` on `V70A_data_md1` `13.2→14.0`, `H195Q_data_md1` `6.6→6.8`, `H195Q_data_md3` `15.4→17.8` and `E_prot` on `V70A_data_md2` `7.6→7.9`, `DM_data_md3` `6.2→6.8`).

## Table S4C. Group B Per-Trajectory Inner (`≤ 4.15 Å`) vs Outer (`4.15–4.50 Å`) Orientation Breakdown, Continuous Angular Deviation, 0.05 Å Sub-Bins & Variant-Level Protein LEF Means

### Part 1: Per-Trajectory Inner vs Outer Dual-O `[60°, 120°]` Counts & Continuous Side-On Deviation (`Δθ_side = max(|θ_O − 90°|, |θ_O1 − 90°|)`)

> Note: `Δθ_side ≤ 30°` is equivalent to the angular component (`[60°, 120°]`) of the dual-oxygen criterion, whereas joint occupancy (`dual_sym_60_120`) additionally requires `d ≤ 4.50 Å`. Equal-trajectory-weighted outer-shell pass rates (`52.65%` in `DM` vs `11.94%` in `WT`) corroborate pooled outer-shell rates (`50.68%` vs `8.14%`), and per-trajectory outer-shell shares of Dual-O hits separate `V70A` (`26.4%–48.9%`, pooled `35.0%`) from `DM` (`87.5%–92.5%`, pooled `88.5%`) without overlap. Leave-one-out 2-vs-2 trajectory checks (`9` overlapping pairs, diagnostic rather than independent tests): outer-shell `4.15–4.50 Å` conditional orientation stays `DM > WT` in **`9/9`** pairs (and `170/355 = 47.89%` vs `74/909 = 8.14%` even on the 5 shared trajectories `DM md1–2` vs `WT md1–3` alone), and all three `DM` trajectories have smaller full-outer-shell median deviations from `90°` side-on (`23.9°–32.4°`) than any `WT` trajectory (`49.7°–74.0°`); inner `≤ 4.15 Å` conditional orientation stays `DM > WT` in **`7/9`** pairs; joint occupancy is `DM > WT` at `4.50 Å` in **`7/9`** pairs, `DM < WT` at `4.15 Å` in **`6/9`** pairs, and reproduces the full-ensemble positive-to-negative reversal (`4.22% vs 2.23%` → `0.48% vs 1.00%`) in **`4/9`** pairs (`WT_md1` supplies `55/60` inner `WT` hits).

| Run / Variant | Inner `≤ 4.15 Å` (hits/prox) | Inner Rate | Outer `4.15–4.50 Å` (hits/prox) | Outer Rate | Outer Med `Δθ_side` | Total `≤ 4.50 Å` (hits/prox) | Total Rate | Outer Share of Hits |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `V70A_data_md1` | 7/34 | 20.59% | 5/38 | 13.16% | 51.4° | 12/72 | 16.67% | 41.7% |
| `V70A_data_md2` | 47/533 | 8.82% | 45/826 | 5.45% | 58.1° | 92/1359 | 6.77% | 48.9% |
| `V70A_data_md3` | 117/1222 | 9.57% | 42/547 | 7.68% | 65.8° | 159/1769 | 8.99% | 26.4% |
| **V70A Pooled** | **171/1789** | **9.56%** | **92/1411** | **6.52%** | **60.9°** | **263/3200** | **8.22%** | **35.0%** |
| `DM_data_md1` | 3/3 | 100.00% | 37/77 | 48.05% | 32.4° | 40/80 | 50.00% | 92.5% |
| `DM_data_md2` | 19/321 | 5.92% | 133/278 | 47.84% | 31.0° | 152/599 | 25.38% | 87.5% |
| `DM_data_md3` | 7/9 | 77.78% | 54/87 | 62.07% | 23.9° | 61/96 | 63.54% | 88.5% |
| **DM Pooled** | **29/333** | **8.71%** | **224/442** | **50.68%** | **28.9°** | **253/775** | **32.65%** | **88.5%** |
| `WT_md1` | 55/451 | 12.20% | 59/405 | 14.57% | 49.7° | 114/856 | 13.32% | 51.8% |
| `WT_md2` | 3/1350 | 0.22% | 9/473 | 1.90% | 74.0° | 12/1823 | 0.66% | 75.0% |
| `WT_md3` | 2/14 | 14.29% | 6/31 | 19.35% | 55.6° | 8/45 | 17.78% | 75.0% |
| **WT Pooled** | **60/1815** | **3.31%** | **74/909** | **8.14%** | **65.5°** | **134/2724** | **4.92%** | **55.2%** |
| `H195Q_data_md1` | 3/20 | 15.00% | 6/31 | 19.35% | 36.9° | 9/51 | 17.65% | 66.7% |
| `H195Q_data_md2` | 2/62 | 3.23% | 10/60 | 16.67% | 51.6° | 12/122 | 9.84% | 83.3% |
| `H195Q_data_md3` | 3/13 | 23.08% | 7/37 | 18.92% | 43.2° | 10/50 | 20.00% | 70.0% |
| **H195Q Pooled** | **8/95** | **8.42%** | **23/128** | **17.97%** | **45.7°** | **31/223** | **13.90%** | **74.2%** |

### Part 2: Residue-192 and Total Protein Fields in Group B Dual-O NAC Frames (`ε_eff = 4`, MV/cm)

| Variant | Dual-O NAC Counts (md1/md2/md3) | pos192 (Traj Eq-Wt) | pos192 (Frame-Wt) | Total Protein (Traj Eq-Wt) | Total Protein (Frame-Wt) | LOO Total Range (Eq-Wt / Frame-Wt) |
|---|---|---:|---:|---:|---:|---|
| **V70A** | 12/92/159 | +1.58 | +2.33 | **-0.23** | **-0.25** | `-1.73..+2.57` / `-4.89..+2.75` |
| **DM** | 40/152/61 | -2.26 | -2.24 | **-1.44** | **-2.72** | `-4.35..+0.55` / `-4.97..+1.34` |
| **WT** | 114/12/8 | +0.25 | -0.74 | **-1.59** | **-3.65** | `-3.27..-0.22` / `-4.19..+0.18` |
| **H195Q** | 9/12/10 | -3.11 | -2.77 | **-1.94** | **-1.61** | `-4.19..-0.26` / `-4.25..+0.14` |

> Leave-one-out sensitivity of Group B mean total protein fields: omitting `V70A_data_md2` shifts `V70A` from `−0.23 → +2.57` (eq-wt) and `−0.25 → +2.75 MV/cm` (frame-wt), and omitting `DM_data_md2` shifts `DM` from `−1.44 → +0.55` (eq-wt) and `−2.72 → +1.34 MV/cm` (frame-wt); `WT` (omitting `WT_md1`: `−0.22 / +0.18`) and `H195Q` (omitting `H195Q_data_md3`: `−0.26 / +0.14`) change sign only under frame weighting.

### Part 3: Post-Hoc Outer-Shell `0.05 Å` Radial Sub-Bin Sensitivity (`(4.15, 4.50] Å`, Pooled `DM` vs `WT`)

| Sub-Bin (`d_gt–d_le`, Å) | `DM` Hits / Frames | `DM` Pass Rate | `DM` Med `Δθ_side` | `WT` Hits / Frames | `WT` Pass Rate | `WT` Med `Δθ_side` |
|---|---:|---:|---:|---:|---:|---:|
| `4.15–4.20` | 21/41 | **51.22%** | 28.1° | 8/187 | 4.28% | 71.5° |
| `4.20–4.25` | 20/43 | **46.51%** | 30.5° | 10/165 | 6.06% | 67.1° |
| `4.25–4.30` | 25/55 | **45.45%** | 32.8° | 12/138 | 8.70% | 66.3° |
| `4.30–4.35` | 31/66 | **46.97%** | 33.6° | 15/137 | 10.95% | 63.2° |
| `4.35–4.40` | 41/76 | **53.95%** | 26.5° | 9/101 | 8.91% | 63.9° |
| `4.40–4.45` | 33/71 | **46.48%** | 31.3° | 12/100 | 12.00% | 60.3° |
| `4.45–4.50` | 53/90 | **58.89%** | 27.5° | 8/81 | 9.88% | 59.4° |
| **Pooled Outer Shell (frame-wt)** | **224/442** | **50.68%** | **28.9°** | **74/909** | **8.14%** | **65.5°** |
| **Equal-Bin Mean (7 bins, 1/7 wt)** | — | **49.92%** | — | — | **8.68%** | — |

> Post-hoc sensitivity check (left-open, right-closed `0.05 Å` intervals): pooled `DM > WT` holds in all `7/7` sub-bins (`45.45%–58.89%` vs `4.28%–12.00%`) and in all `63/63` (`7 × 9`) overlapping within-bin 2-vs-2 leave-one-out combinations (minimum margin `+20.54` percentage points in `4.25–4.30 Å` omitting `DM_data_md3` and `WT_md2`: `19/48` vs `12/63`), mitigating within-shell distance-distribution concerns. Because all seven intervals and 63 combinations reuse the same six trajectories (individual run-by-bin cells contain as few as 2–3 frames and do not preserve 3-vs-3 per-trajectory separation in every narrow bin; e.g., in `4.15–4.20 Å`, `DM_data_md2` median `Δθ_side` is `40.5°` [`13/28`] vs `WT_md3` `28.2°` [`2/3`]), they do not constitute independent tests.

### Part 4: Post-Hoc Inner–Outer Split-Boundary Sensitivity (`V70A` vs `DM`, Fixed `d ≤ 4.50 Å` & Dual-O `[60°, 120°]`)

| Split Boundary `d_split` (Å) | `V70A` Outer-Share (`md1 / md2 / md3`) | `V70A` Range | `DM` Outer-Share (`md1 / md2 / md3`) | `DM` Range | `min(DM) − max(V70A)` (pp) |
|---:|---:|---:|---:|---:|---:|
| `3.80` | 83.3% / 88.0% / 67.9% | `67.9%–88.0%` | 100.0% / 98.7% / 98.4% | `98.4%–100.0%` | **`+10.32`** |
| `3.85` | 66.7% / 87.0% / 61.6% | `61.6%–87.0%` | 100.0% / 97.4% / 98.4% | `97.4%–100.0%` | **`+10.41`** |
| `3.90` | 66.7% / 82.6% / 57.2% | `57.2%–82.6%` | 100.0% / 97.4% / 98.4% | `97.4%–100.0%` | **`+14.76`** |
| `3.95` | 66.7% / 80.4% / 50.9% | `50.9%–80.4%` | 100.0% / 96.7% / 96.7% | `96.7%–100.0%` | **`+16.28`** |
| `4.00` | 50.0% / 79.3% / 42.1% | `42.1%–79.3%` | 100.0% / 95.4% / 96.7% | `95.4%–100.0%` | **`+16.05`** |
| `4.05` | 50.0% / 69.6% / 37.7% | `37.7%–69.6%` | 100.0% / 94.1% / 95.1% | `94.1%–100.0%` | **`+24.51`** |
| `4.10` | 50.0% / 58.7% / 30.2% | `30.2%–58.7%` | 95.0% / 89.5% / 91.8% | `89.5%–95.0%` | **`+30.78`** |
| `4.15` | 41.7% / 48.9% / 26.4% | `26.4%–48.9%` | 92.5% / 87.5% / 88.5% | `87.5%–92.5%` | **`+38.59`** |
| `4.20` | 41.7% / 43.5% / 18.9% | `18.9%–43.5%` | 82.5% / 78.9% / 82.0% | `78.9%–82.5%` | **`+35.47`** |
| `4.25` | 41.7% / 35.9% / 17.0% | `17.0%–41.7%` | 77.5% / 69.1% / 77.0% | `69.1%–77.5%` | **`+27.41`** |
| `4.30` | 33.3% / 30.4% / 13.8% | `13.8%–33.3%` | 65.0% / 59.9% / 67.2% | `59.9%–67.2%` | **`+26.54`** |
| `4.35` | 33.3% / 21.7% / 10.7% | `10.7%–33.3%` | 52.5% / 49.3% / 50.8% | `49.3%–52.5%` | **`+16.01`** |
| `4.40` | 8.3% / 14.1% / 6.9% | `6.9%–14.1%` | 30.0% / 30.9% / 44.3% | `30.0%–44.3%` | **`+15.87`** |
| `4.45` | 0.0% / 2.2% / 3.1% | `0.0%–3.1%` | 15.0% / 22.4% / 21.3% | `15.0%–22.4%` | **`+11.86`** |

> Note: Each row varies only the internal split `d_split` (computing the percentage of `d ≤ 4.50 Å` dual-O `[60°, 120°]` hits with `d > d_split`). Without any internal split, per-trajectory hit-distance medians are `3.96–4.14 Å` for `V70A` (`12, 92, 159` hits; raw `min–max` `3.41–4.49 Å`) versus `4.35–4.36 Å` for `DM` (`40, 152, 61` hits; raw `min–max` `3.55–4.50 Å`), confirming that raw hit distances overlap whereas per-trajectory outer-shell hit shares remain separated across all `14/14` tested split boundaries (reusing the same six selected trajectories; not 14 independent tests).

### Part 5: Post-Hoc Upper-Cutoff Sensitivity (`d_max = 4.15–4.50 Å`, Fixed Inner Boundary `4.15 Å` & Dual-O `[60°, 120°]`, `6,000` Frames/Variant)

| Upper Cutoff `d_max` (Å) | `V70A` Hits (`Joint %`) | `DM` Hits (`Joint %`) | `WT` Hits (`Joint %`) | `V70A` Outer Share (`md1 / md2 / md3`) | `DM` Outer Share (`md1 / md2 / md3`) | `min(DM) − max(V70A)` (pp) |
|---:|---:|---:|---:|---:|---:|---:|
| `4.15` | 171 (`2.85%`) | 29 (`0.48%`) | 60 (`1.00%`) | — (empty outer) | — (empty outer) | — |
| `4.20` | 188 (`3.13%`) | 50 (`0.83%`) | 68 (`1.13%`) | 0.0% / 9.6% / 9.3% | 57.1% / 40.6% / 36.4% | **`+26.75`** |
| `4.25` | 198 (`3.30%`) | 70 (`1.17%`) | 78 (`1.30%`) | 0.0% / 20.3% / 11.4% | 66.7% / 59.6% / 50.0% | **`+29.66`** |
| `4.30` | 209 (`3.48%`) | 95 (`1.58%`) | 90 (`1.50%`) | 12.5% / 26.6% / 14.6% | 78.6% / 68.9% / 65.0% | **`+38.44`** |
| `4.35` | 222 (`3.70%`) | 126 (`2.10%`) | 105 (`1.75%`) | 12.5% / 34.7% / 17.6% | 84.2% / 75.3% / 76.7% | **`+40.60`** |
| `4.40` | 238 (`3.97%`) | 167 (`2.78%`) | 114 (`1.90%`) | 36.4% / 40.5% / 20.9% | 89.3% / 81.9% / 79.4% | **`+38.91`** |
| `4.45` | 256 (`4.27%`) | 200 (`3.33%`) | 126 (`2.10%`) | 41.7% / 47.8% / 24.0% | 91.2% / 83.9% / 85.4% | **`+36.12`** |
| `4.50` | 263 (`4.38%`) | 253 (`4.22%`) | 134 (`2.23%`) | 41.7% / 48.9% / 26.4% | 92.5% / 87.5% / 88.5% | **`+38.59`** |

> Note: Post-hoc check reusing the same Group B trajectories (`6,000` frames per variant). Lowering `d_max` from `4.50` to `4.45 Å` removes `7` outermost `V70A` hits and `53` outermost `DM` hits (`4.38% → 4.27%` vs `4.22% → 3.33%`), showing that the near-equality of aggregate joint occupancies depends on the `4.50 Å` upper cutoff (extending post hoc to `4.55 Å` yields `273` [`4.55%`] vs `301` [`5.02%`], reversing in `1/9` leave-one-out pairs), whereas per-trajectory outer-shell hit shares (`(4.15, d_max]` divided by `≤ d_max` hits, algebraically equal to `1 − J(4.15)/J(d_max)`) remain non-overlapping across all `7` nonempty outer intervals (`4.20–4.50 Å`).

### Parts 6–11. Selected trajectories, weighting and sensitivity to the sampling scheme

#### Part 6. Outer-shell orientation

For the rotational reference, we fixed the CO₂ carbon and used a 2.40 Å heavy-atom exclusion distance. The outer shell spans 4.15 < d ≤ 4.50 Å. Part 10 reports the effect of the angular grid.

#### Part 7. Encounter weights and shell means

At a gap of 0.5 ns, the final encounter in V70A run 3 contributed 120 aligned frames. Pooling runs gives this encounter 45.6% of the frame weight and 5.9% of the encounter weight. With equal run weights, the corresponding fractions are 25.2% and 11.1%.

After omitting this encounter, switching from frame to encounter weighting changes the V70A minus DM field contrast from +0.053 to −1.558 MV/cm with equal run weights and from −1.023 to −2.919 MV/cm with pooling. In a separate check, removing all single-hit encounters leaves 9 V70A and 46 DM encounters. The contrasts then change from +2.476 to +0.607 MV/cm with equal run weights and from +3.912 to +1.080 MV/cm with pooling.

At the 4.15 Å split, giving every aligned frame the inverse of its run's hit count before conditioning on shell gives inner fractions of 0.6100 in V70A and 0.1049 in DM. The inner and outer mean fields are +1.467 and −2.878 MV/cm in V70A and −1.282 and −1.462 MV/cm in DM. The composition term (+1.143) and the within-shell term (+0.073) sum to +1.216 MV/cm. These values describe this particular split. Distance alone does not specify substrate orientation or protein geometry.

Averaging each run's shell mean with equal weight gives a different comparison. The inner and outer means are +1.000 and −2.258 MV/cm in V70A and −1.549 and −1.452 MV/cm in DM. This changes the outer-shell contrast from −1.416 to −0.805 MV/cm.

#### Part 8. Effect of weighting on the protein field and sensitivity to trajectory omission

After pooling trajectories, the frame mean minus the encounter mean is Cov(h, e)/mean(h), where h is the number of aligned frames and e is the mean field in a qualifying encounter. The covariance uses the number of qualifying encounters as the divisor. The differences are +3.046 MV/cm for V70A (17 encounters, mean h = 15.47) and −1.896 MV/cm for DM (117 encounters, mean h = 2.16). The pooled V70A minus DM contrast changes from +2.473 to −2.468 MV/cm. Weighting encounters by their numbers of proximal frames or by their complete spans gives +1.563 and +1.349 MV/cm, respectively.

At 4.50 Å and a 0.5 ns gap, omitting one run of each variant yields nine overlapping comparisons. Equal encounter weights within runs lower the trajectory-balanced contrast in all nine (change −2.76 to −1.80 MV/cm). Five contrasts end below zero and one changes sign. With pooling, eight decrease, six end below zero and three change sign. The comparisons reuse the same six trajectories.

The cutoff scan covers 17 upper distances from 4.20 to 5.00 Å in 0.05 Å steps and gaps of 0.1, 0.2, 0.5 and 1.0 ns. With all six trajectories, encounter weighting lowers the trajectory-balanced contrast in 68 of 68 settings and reverses its sign in 44. The pooled contrast changes sign in 59 settings. For the overlapping omission sets, the trajectory-balanced contrast decreases in 600 of 612 comparisons. Omitting V70A run 1 and DM run 3 at 5.00 Å and 1.0 ns is one exception (+2.36 to +3.04 MV/cm).

Removing encounters that touch either end of the trajectory at a 0.5 ns gap removes four V70A encounters (198 of 263 hits) and none for DM. The trajectory-balanced contrast then falls from −1.02 to −2.43 MV/cm and the pooled contrast from −1.28 to −3.01 MV/cm. With a 1.0 ns gap this exclusion leaves V70A run 3 without an eligible encounter.

#### Part 9. Completed mutant trajectories by sampling scheme

The historical campaign contains 16 complete 200 ns trajectories. Nine are the retained Group B mutant runs, including the two DM runs also present in Group A. The other seven are supplementary. The unmonitored column contains four distinct 200 ns trajectories from Group A. The shorter Group A runs are excluded from this comparison.

| Variant | Historical hits / frames | Historical outer / hits | Unmonitored hits / frames | Combined hits / frames |
|---|---:|---:|---:|---:|
| V70A | 342/8,000 (4.28%) | 143/342 (41.81%) | 0/4,000 (0.00%) | 342/12,000 (2.85%) |
| DM | 369/12,000 (3.08%) | 311/369 (84.28%) | — | 369/12,000 (3.08%) |
| H195Q | 174/12,000 (1.45%) | 134/174 (77.01%) | 29/4,000 (0.73%) | 203/16,000 (1.27%) |

A dash indicates that the supplementary unmonitored set contains no such variant. The combined column is a descriptive sensitivity check. The two sampling schemes differ in monitoring and retention. Adding two zero-hit V70A runs lowers its overall occupancy below that of DM while leaving the outer-shell share among aligned frames unchanged. For H195Q, the additional unmonitored runs contribute 29 hits.

Archived traces and 16-character coordinate hash prefixes link each selected mutant run to one of the first three eligible runs per variant when sorted by source modification time. File timestamps cannot establish when selection occurred. The DM run md3/attempt_002 exceeded 9 Å and accounts for six hits, two in the outer shell. The other five DM runs yield 363/10,000 aligned frames, with 309/363 (85.12%) in the outer shell.

#### Part 10. Rotational reference

Changing the rotation grid from 576 to 2,304 orientations changes the outer-shell pass fraction by at most 0.32 percentage points at a 2.40 Å exclusion distance. With 2,000 Haar-distributed rotations the maximum difference is 1.39 percentage points. All tested frames remain eligible at 2.20, 2.40 and 2.60 Å.

#### Part 11. Trajectories retained in the cavity

The three additional qualifying runs (one V70A and two DM) alone give a trajectory-balanced field contrast of −1.87 MV/cm by frame and −0.77 MV/cm by encounter. The pooled contrasts are +1.55 and +1.13 MV/cm. The outer fraction in these runs is higher in DM by frame (77.27% vs 64.56%) but lower by encounter (81.19% vs 87.48%). The long V70A contact spanning frames 242–1,359 contributes 42 of 79 hits.

In the expanded four-V70A, five-DM sample the trajectory-balanced contrast falls from +0.32 to −1.05 MV/cm and the pooled contrast from +2.35 to −1.22 MV/cm. Among 40 overlapping three-per-variant subsets, encounter weighting within each run lowers the contrast in 40, gives a negative final contrast in 29 and changes the sign in nine. With pooling, 16 subsets switch from positive to negative and one from negative to positive. These are sensitivity checks on shared data. The trajectory-balanced contrast decreases in 59 of 60 defined cutoff–gap combinations. Eight other combinations are undefined because DM md4 has no aligned frames at 4.20 or 4.25 Å.

---

## Table S5. Human AOX1 (300.0 K) Cofactor-Exclusion Sensitivity, Axis-Specific Guard-Clean Frame Counts & Temperature Scale (Solute +FES/FAD vs Strictly Protein-Only, ε_eff = 4)

| System | Variant / Control Role | Primary Axis (Probe) | n_clean / N | ΔG_conf (300.0 / 310.15 K) | All-Clean Med (+Cof vs Prot) | Win Mid Med [Mean] (+Cof vs Prot) | Win CET Med [Mean] (+Cof vs Prot) | FES1339 / FES1340 Mean (d≤5Å) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `AOX1_ERL_md1` | ERL (head-in) | `H2→SO (SO, B)` | 2000/2000 | n.o. | -7.56 vs -8.28 | n.o. | — | -0.31 / +0.21 |
| `AOX1_E2M_md1` | E2M (head-in, C2-Me blocked) | `OR→C2 (OR, A)` | 2000/2000 | n.o. | +11.00 vs +8.36 | n.o. | — | +1.61 / +0.41 |
| `AOX1_ETH_md1` | ETH (head-in, 4H-erlotinib ethyl control) | `H2→SO (SO, B)` | 2000/2000 | n.o. | +1.81 vs +2.31 | n.o. | — | -0.59 / +0.01 |
| `AOX1_ERL_tail_md1` | ERL_tail (alkyne-in) | `SO→CET (mid)` | 1999/2000 | 0.90 / 0.93 | +0.97 vs -0.44 | +3.63 [+3.58] vs +2.29 [+2.21] | +5.15 [+5.13] vs +3.77 [+3.75] | +1.36 / +0.39 |
| `AOX1_E2M_tail_md1` | E2M_tail (alkyne-in, C2-Me) | `SO→CET (mid)` | 1771/1900 | 4.09 / 4.23 | +5.63 vs +4.43 | +1.97 [+1.97] vs +0.67 [+0.67] | +6.91 [+6.91] vs +5.65 [+5.65] | +1.25 / +0.37 |
| `AOX1_ETH_tail_md1` | ETH_tail (ethyl-in control, no alkyne) | `SO→CET (mid)` | 1785/1800 | 2.55 / 2.64 | +0.51 vs -0.76 | +3.60 [+3.74] vs +2.13 [+1.91] | +6.22 [+6.03] vs +4.58 [+4.35] | +1.41 / +0.48 |

> Note: `Win Mid` and `Win CET` report `Median [Mean]` over identical tail-in guard-clean window frames; `FES1339` and `FES1340` report arithmetic mean contributions over close frames (`d ≤ 5 Å`; on the exact `442, 2, 25` window frames, `FES1339` contributes `+1.40, +1.29, +1.70 MV/cm` at the midpoint). With cofactors included (`+Cof`), `ERL_tail − ETH_tail` medians shift from `+0.0377 MV/cm` at the midpoint (`+3.63 vs +3.60`) to `−1.0770 MV/cm` at `CET` (`+5.15 vs +6.22`), whereas the `ERL_tail − ETH_tail` differences in arithmetic means are negative at both probes (`−0.1578 MV/cm` at the midpoint and `−0.8996 MV/cm` at `CET`, while the individual ligand means are all positive: `+3.58 vs +3.74` and `+5.13 vs +6.03 MV/cm`).

Across the 442 aligned ERL frames with cofactors included, the interquartile widths are 2.20 MV/cm at the midpoint and 1.83 MV/cm at CET.

Across the 25 aligned ETH frames with cofactors included, the interquartile widths are 4.51 MV/cm at the midpoint and 3.21 MV/cm at CET.

Each ligand has one tail-in trajectory. These widths describe variation among frames within a trajectory.

---

## Table S6. SHA-256 Reproducibility & Provenance Manifest (34 Locally Verified Files + 6 Archived-Digest-Only Items)

- **Internal 17-System Config — Original Evaluation Receipt Digest (`benchmark_v1_1.toml`, archived digest only)**: `sha256=2f292bc8ad04ce8e5adbc47f3b580bafbe3604b472c5679b716d247f82fd1d07`
- **Internal 17-System Config — Local Label-Revised (`configs/benchmark_v1_1.toml`, verified on disk)**: `sha256=fafe680ab2f6f30574828f45b1d858b9679ef9215872863031af4506df800d96` *(diff limited strictly to renaming the primary channel of `AOX1_ETH_tail_md1` from `alkyne_inactivation` to `ethyl_tail_proximity_control`; `AOX1_ETH_md1` head-in retains the legacy secondary key `alkyne_inactivation` as an unused historical metadata label, and `medium`/`resistant` tags on lines 68/114/160 are unused historical metadata)*
- **IsPETase Boundary Config (`configs/benchmark_petase_v1.toml`, verified on disk)**: `sha256=fc5482865b38ac162584e11620b201e3fa049aa989457767fc1e20c5c805b56f`
- **Unified `IsPETase` Ligand (`HMT.mol2`, cluster archived digest only)**: `sha256=70c01b735e9d143c3eb2446900600f3cdb6158d88ad5fd1fb817716ad839b53a`
- **Verified Local Rebuild Environment (clean out-of-tree copy tested)**: `Python 3.12.7`, `NumPy 2.0.2`, `SciPy 1.14.1`, `Matplotlib 3.9.3`, `Pillow 11.0.0`, `python-docx 1.2.0`

| Relative Path / Artifact | Category & Availability | Size | SHA-256 Digest |
|---|---|---:|---|
| `configs/benchmark_v1_1.toml` | Config (local, downloadable) | 23,223 B | `fafe680ab2f6f30574828f45b1d858b9679ef9215872863031af4506df800d96` |
| `configs/benchmark_petase_v1.toml` | Config (local, downloadable) | 5,344 B | `fc5482865b38ac162584e11620b201e3fa049aa989457767fc1e20c5c805b56f` |
| `results/benchmark_v1_1/benchmark_details.json` | Receipt output (local, downloadable) | 4,446,451 B | `6e99138140c4ce342973afb4d051d61b5983f0183014be6a34dc130aada1b515` |
| `results/benchmark_v1_1/benchmark_summary.csv` | Receipt output (local, downloadable) | 4,747 B | `28b9592ccaaf92cb7297917aae3142a8a9747d18bfe6b316da9a36b0f7dd0181` |
| `results/benchmark_v1_1/benchmark_report.md` | Receipt output (local, downloadable) | 4,377 B | `830d5f00e1d7c7f5709d5d54bebd57930fcc911974b3401a9c471c33aada06ce` |
| `results/external_petase_v1/benchmark_details.json` | Receipt output (local, downloadable) | 187,591 B | `030e463a4c4ddff41ef2586b6bdb5dff72c2cfefd8aa6047bc39e13eb1ee7432` |
| `results/external_petase_v1/benchmark_summary.csv` | Receipt output (local, downloadable) | 1,399 B | `deb3ffbd8e3ad331840a76904c48b42b8010e047458bc9be7bed821b4a50fbba` |
| `results/external_petase_v1/benchmark_report.md` | Receipt output (local, downloadable) | 1,540 B | `34c32be31de956b8e0904fe5aba113993b560c69b6dfe8de7eb42a33cd06e7b2` |
| `results/benchmark_v1_1/water_ablation_summary.json` | Archived audit receipt (local, downloadable) | 18,255 B | `685044b3971184920a3b6a93768441fa975f0b3e612e7419257383aead6bf248` |
| `results/benchmark_v1_1/ablation_summary.json` | Derived output (local, rebuildable) | 10,046 B | `6501fd9ff3a9f074246e48243729b2a89a09a182fff2c7c7d4b748330cf4d1ce` |
| `results/external_petase_v1/external_petase_mechanistic_summary.json` | Archived audit receipt (local, downloadable) | 14,320 B | `2661dc7edbf128fd4919f0bec80182f8d7687f5d49685e240888ccbfbbc1dc00` |
| `results/phase2_audits/audit_3u7q_sensitivity.json` | Archived audit receipt (local, downloadable) | 52,743 B | `02388c90a2ca8ea47fd59bd5c1a38f7acfca4c871d576b8c25e9838acd7bbf68` |
| `results/phase2_audits/audit_3u7q_unfilt_7853.json` | Archived audit receipt (local, downloadable) | 10,591 B | `fd145fb180174dacb433d529ef56d3ab3bd71309b6142f1a569862b5411591ef` |
| `results/phase2_audits/audit_3u7q_retained_s1.json` | Archived audit receipt (local, downloadable) | 34,847 B | `c49ede24f9b314abcb173643ce2eb63cf9161d4ff54e3ad5b11907b5ee07633a` |
| `results/phase2_audits/audit_3u7q_neff_v2.json` | Versioned unified lag-(497,498) Neff receipt (local) | 9,107 B | `7ce739e569b1f2835886c48f6c7ed51c1d4b1c58e5c65553c364335617ea0ca9` |
| `results/phase2_audits/audit_aox1_cofactors.json` | Archived audit receipt (local, downloadable) | 21,007 B | `0ed48d8a4f0aabbe18694ec89acdc2d032ddd7549a58996609dba06f6544633c` |
| `results/phase2_audits/audit_pla2g15_2d.json` | Archived audit receipt (local, downloadable) | 7,679 B | `e0521fc693de5cbe763160c2eedead6a413859ca44d5930bfa0d24ef3ca9cdca` |
| `results/phase2_audits/pla2g15_2d_dist_ang.npz` | Per-frame array input (local, downloadable) | 55,061 B | `67e7fd67b13f42fd010aeea680ae679f22605aa193474ae044b2f9a6fcedd1e5` |
| `results/phase2_audits/3u7q_group_b_per_frame.npz` | Per-frame Group B dist/angles/E_prot (local, downloadable) | 770,348 B | `d8ce84cdcb0cd645276285c60ba1b6b11b97bd6a28c0c2cc9f32ebc21840cf5e` |
| `results/phase2_audits/3u7q_extra_noexit_per_frame.npz` | Per-frame extra 3 no-exit 200ns 3U7Q runs (local, downloadable) | 192,684 B | `6ac76ecf88d5588e9177d09b95e04b3a1c8aa53ba0f6507a19debb180cf1f55a` |
| `results/phase2_audits/outer_shell.csv` | Derived Group B outer-shell deviation summary (local, rebuildable) | 1,055 B | `fef330f12d8eb31fbef7364a2422fe561ad08f872fbd0e1f6a5fe1740b4c2a8f` |
| `results/phase2_audits/radial_bins.csv` | Derived Group B 7x0.05 A sub-bin summary (local, rebuildable) | 6,474 B | `1cb2967d826ca6fcf640be2c7ceb53a9c54d1839de2d88267bfd36545349affe` |
| `results/phase2_audits/audit_petase_details.json` | Archived audit receipt (local, downloadable) | 11,612 B | `a4c8a8957c4204df7e7f82191d69ba435ab10783cc7a317f3e86770cb3730057` |
| `results/phase2_audits/audit_round3_mechanistic.json` | Archived audit receipt (local, downloadable) | 21,637 B | `069a46d3571bac13357b76f183392038d0a61c32739698fa2a238092c5bfbe79` |
| `results/phase2_audits/audit_v23_blind_review.json` | v23 rotational null, BB/SC, stage & attempt audit receipt (local) | 404,773 B | `6e0f8a0b14a16f19d982a205bcc5b65bae4f1e65674a8dc81486c2a8fd5e81cd` |
| `dynenzy_core.py` | Source code (local, downloadable) | 6,061 B | `4374b0f15a8d5e38fe05b80b8024b0f748a4fefa8719bd82ce23e0ecbaa78bd1` |
| `dynenzy_amber.py` | Source code (local, downloadable) | 32,073 B | `d00a755b838a4178442d1e607cbfddd9d1c725c68be72dd54051c11928a5c8ca` |
| `water_shell_lef_ablation.py` | Source code (local, downloadable) | 22,352 B | `3679e1cbe029d283a9189dd0b6b44cd0eb5b53e87793bdebb791375cb2965c0b` |
| `run_phase2_audits.py` | Source code (local, downloadable) | 20,832 B | `81b404aa15dce48ef3fd760735bb3217bd2a6e7822ff7af1812f132d4f03a536` |
| `run_v23_blind_review_audits.py` | v23 read-only post-processing audit script (local) | 63,494 B | `44ac6af98a22e28a3dbdab07da8a11a28825aad5c2f622b1d57d49e61823c366` |
| `reproduce_all_audits.py` | Verification / rebuild script (local, downloadable) | 21,488 B | `7da179b68261da9a1bcf5cce003af0f76f9fbc4274bb2ba3c7df91ff42fdcad8` |
| `scripts/export_group_b_per_frame_npz.py` | Group B solute & NPZ export script (local, downloadable) | 13,056 B | `36d1ffd463a604d02edb4e400d660e419a8826944728a7bad125bf68f5ba8d6e` |
| `scripts/run_round3_audits.py` | Derived verification script (local, downloadable) | 18,098 B | `f4465e6907c951dd51ae4769a2f170c113d7355d3e1c22f4a03346be22309820` |
| `scripts/orientation_audit.py` | Continuous angle & 0.05 A sub-bin script (local, downloadable) | 12,701 B | `7ab396857eef8b9185b448a74f0dbebb957c4ec9ee4e6f86a34a010e89b89252` |
| `WT_solv.prmtop` | Cluster topology (archived digest only) | 40,593 atoms | `9cb958563557316b3d9ac8b5c64c622a919050179c771976d50cf140f8207573` |
| `ThermoPETase_solv.prmtop` | Cluster topology (archived digest only) | 40,200 atoms | `2a1b3df3b8de80a5c73befb0885670a6940de7ea8a141502661fab93a76b9677` |
| `DuraPETase_solv.prmtop` | Cluster topology (archived digest only) | 39,784 atoms | `8311a28e4b842427beab1f94e2faff5f58fc6c7725ca6552d0e086668433795b` |
| `FAST_PETase_solv.prmtop` | Cluster topology (archived digest only) | 40,213 atoms | `a0a4f51cebbe1393ecd29f6646fa9d25ae3116df277c8cc96660db2ff47094dd` |

### Table S7A. PLA2G15 contacts with at least one aligned frame at four gap thresholds.

| Lipid and run | Gap (ns) | Hits | Contacts | Largest | Share | Hits per contact in time order |
| --- | --- | --- | --- | --- | --- | --- |
| DPG 1 | 0.1 | 404 | 7 | 217 | 53.71% | 51, 58, 33, 217, 36, 8, 1 |
| DPG 1 | 0.2 | 404 | 2 | 403 | 99.75% | 403, 1 |
| DPG 1 | 0.5 | 404 | 2 | 403 | 99.75% | 403, 1 |
| DPG 1 | 1.0 | 404 | 1 | 404 | 100.00% | 404 |
| R22 1 | 0.1 | 131 | 12 | 84 | 64.12% | 84, 2, 1, 7, 3, 1, 2, 20, 3, 4, 1, 3 |
| R22 1 | 0.2 | 131 | 6 | 94 | 71.76% | 94, 4, 25, 4, 1, 3 |
| R22 1 | 0.5 | 131 | 6 | 94 | 71.76% | 94, 4, 25, 4, 1, 3 |
| R22 1 | 1.0 | 131 | 6 | 94 | 71.76% | 94, 4, 25, 4, 1, 3 |
| B23 1 | 0.1 | 103 | 12 | 45 | 43.69% | 11, 2, 17, 5, 3, 1, 1, 10, 5, 45, 1, 2 |
| B23 1 | 0.2 | 103 | 1 | 103 | 100.00% | 103 |
| B23 1 | 0.5 | 103 | 1 | 103 | 100.00% | 103 |
| B23 1 | 1.0 | 103 | 1 | 103 | 100.00% | 103 |
| B23 2 | 0.1 | 0 | 0 | — | — | — |
| B23 2 | 0.2 | 0 | 0 | — | — | — |
| B23 2 | 0.5 | 0 | 0 | — | — | — |
| B23 2 | 1.0 | 0 | 0 | — | — | — |

A contact ends when Ser165 Oγ and the ester carbonyl carbon are more than 3.50 Å apart for 1, 2, 5 or 10 consecutive observations at 0.1 ns spacing. Only frames within 3.50 Å and 90–120° count as hits. Share is the fraction of hits in the largest contact. A zero-hit run has no conditional share. The first and last contacts are included. Contacts need not be independent binding events.

### Table S7B. IsPETase structures meeting the attack criterion during minimization.

| Lower angle limit | Initial | After Min1 | After Min2 |
| --- | --- | --- | --- |
| 85° | 4/4 | 4/4 | 0/4 |
| 90° | 3/4 | 0/4 | 0/4 |
| 95° | 0/4 | 0/4 | 0/4 |

The upper limit was 120° and the distance cutoff was 3.50 Å throughout. Each entry counts structures among the four variants in Table S1C. The lower limit affects the initial count, but all angles were below 74° after Min2.

### Table S8A. Dependence of the protein field decomposition on the shell boundary for three runs per variant.

| Split (Å) | V hits in / out | DM hits in / out | V runs in / out | DM runs in / out | C (MV/cm) | W (MV/cm) | C / Δ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 3.80 | 64 / 199 | 3 / 250 | 3 / 3 | 2 / 3 | +0.589 | +0.626 | 48.5% |
| 3.85 | 77 / 186 | 5 / 248 | 3 / 3 | 2 / 3 | +0.810 | +0.405 | 66.7% |
| 3.90 | 88 / 175 | 5 / 248 | 3 / 3 | 2 / 3 | +0.861 | +0.355 | 70.8% |
| 3.95 | 100 / 163 | 7 / 246 | 3 / 3 | 2 / 3 | +0.761 | +0.454 | 62.6% |
| 4.00 | 117 / 146 | 9 / 244 | 3 / 3 | 2 / 3 | +1.099 | +0.117 | 90.4% |
| 4.05 | 133 / 130 | 12 / 241 | 3 / 3 | 2 / 3 | +1.162 | +0.053 | 95.6% |
| 4.10 | 155 / 108 | 23 / 230 | 3 / 3 | 3 / 3 | +1.033 | +0.183 | 85.0% |
| 4.15 | 171 / 92 | 29 / 224 | 3 / 3 | 3 / 3 | +1.143 | +0.073 | 94.0% |
| 4.20 | 188 / 75 | 50 / 203 | 3 / 3 | 3 / 3 | +1.082 | +0.134 | 89.0% |
| 4.25 | 198 / 65 | 70 / 183 | 3 / 3 | 3 / 3 | +0.760 | +0.455 | 62.5% |
| 4.30 | 209 / 54 | 95 / 158 | 3 / 3 | 3 / 3 | +0.621 | +0.595 | 51.1% |
| 4.35 | 222 / 41 | 126 / 127 | 3 / 3 | 3 / 3 | +0.389 | +0.826 | 32.0% |
| 4.40 | 238 / 25 | 167 / 86 | 3 / 3 | 3 / 3 | +0.183 | +1.032 | 15.1% |
| 4.45 | 256 / 7 | 200 / 53 | 3 / 2 | 3 / 3 | +0.105 | +1.110 | 8.6% |

V denotes V70A and DM denotes V70A/H195Q. All hits satisfy the dual-oxygen criterion within 4.50 Å. Hits share each trajectory’s weight equally before the split. Inner includes the boundary. Runs count contributing trajectories. The sum of the composition term C and the within-shell term W is +1.2155 MV/cm for every split. Opposing terms can produce a negative ratio or a ratio above 100%. Sparse shells have limited support.

### Table S8B. Dependence of the protein field decomposition on the shell boundary for four V70A and five DM runs.

| Split (Å) | V hits in / out | DM hits in / out | V runs in / out | DM runs in / out | C (MV/cm) | W (MV/cm) | C / Δ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 3.80 | 66 / 276 | 3 / 360 | 4 / 4 | 2 / 5 | +0.459 | −0.141 | 144.4% |
| 3.85 | 80 / 262 | 6 / 357 | 4 / 4 | 3 / 5 | +0.520 | −0.202 | 163.7% |
| 3.90 | 93 / 249 | 7 / 356 | 4 / 4 | 3 / 5 | +0.415 | −0.097 | 130.7% |
| 3.95 | 109 / 233 | 10 / 353 | 4 / 4 | 3 / 5 | +0.384 | −0.067 | 121.1% |
| 4.00 | 126 / 216 | 13 / 350 | 4 / 4 | 3 / 5 | +0.554 | −0.237 | 174.5% |
| 4.05 | 145 / 197 | 20 / 343 | 4 / 4 | 3 / 5 | +0.500 | −0.183 | 157.6% |
| 4.10 | 174 / 168 | 38 / 325 | 4 / 4 | 4 / 5 | +0.416 | −0.099 | 131.1% |
| 4.15 | 199 / 143 | 54 / 309 | 4 / 4 | 4 / 5 | +0.290 | +0.027 | 91.4% |
| 4.20 | 220 / 122 | 86 / 277 | 4 / 4 | 4 / 5 | +0.256 | +0.062 | 80.6% |
| 4.25 | 233 / 109 | 115 / 248 | 4 / 4 | 4 / 5 | +0.062 | +0.255 | 19.6% |
| 4.30 | 246 / 96 | 156 / 207 | 4 / 4 | 5 / 5 | −0.029 | +0.347 | −9.3% |
| 4.35 | 270 / 72 | 199 / 164 | 4 / 4 | 5 / 5 | −0.015 | +0.333 | −4.8% |
| 4.40 | 296 / 46 | 250 / 113 | 4 / 4 | 5 / 5 | +0.055 | +0.263 | 17.3% |
| 4.45 | 326 / 16 | 295 / 68 | 4 / 3 | 5 / 5 | −0.018 | +0.336 | −5.7% |

V denotes V70A and DM denotes V70A/H195Q. All hits satisfy the dual-oxygen criterion within 4.50 Å. Hits share each trajectory’s weight equally before the split. Inner includes the boundary. Runs count contributing trajectories. The sum of the composition term C and the within-shell term W is +0.3175 MV/cm for every split. Opposing terms can produce a negative ratio or a ratio above 100%. Sparse shells have limited support.

### Table S8C. Influence of the final contact in V70A run 3 on field contrasts at a 0.5 ns gap.

| Selected runs | Equal runs, frames | Equal runs, contacts | Pooled frames | Pooled contacts |
| --- | --- | --- | --- | --- |
| All hits | +1.216 | −1.039 | +2.473 | −2.468 |
| Last contact omitted | +0.053 | −1.558 | −1.023 | −2.919 |

Entries are V70A minus DM in MV/cm. This contact supplied 120 of 159 hits and one of three qualifying contacts in run 3. Its weight changed from 25.2% to 11.1% across three equally weighted runs, compared with 45.6% to 5.9% after pooling. The omission is an influence check.

### Table S9A. Fixed-budget selection against the aligned-frame field distribution of a held-out trajectory.

| Cohort | k | Variant | Random | Run | Shell | Contact | Gain | MC SE | Improved |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Selected | 6 | V70A | 6.606 | 5.849 | 5.795 | 5.993 | −0.198 | 0.023 | 1/3 |
| Selected | 6 | DM | 6.355 | 6.203 | 5.828 | 5.919 | −0.091 | 0.030 | 1/3 |
| Selected | 6 | Both | 6.481 | 6.026 | 5.812 | 5.956 | −0.145 | 0.019 | 2/6 |
| Selected | 12 | V70A | 6.502 | 5.764 | 5.716 | 5.999 | −0.283 | 0.013 | 1/3 |
| Selected | 12 | DM | 6.284 | 6.104 | 5.749 | 5.819 | −0.070 | 0.019 | 1/3 |
| Selected | 12 | Both | 6.393 | 5.934 | 5.733 | 5.909 | −0.176 | 0.011 | 2/6 |
| Expanded | 6 | V70A | 5.065 | 4.772 | 4.664 | 4.584 | +0.080 | 0.024 | 2/4 |
| Expanded | 6 | DM | 5.107 | 5.307 | 5.166 | 5.234 | −0.067 | 0.023 | 2/5 |
| Expanded | 6 | Both | 5.086 | 5.040 | 4.915 | 4.909 | +0.006 | 0.017 | 4/9 |
| Expanded | 12 | V70A | 4.931 | 4.627 | 4.552 | 4.407 | +0.145 | 0.015 | 2/4 |
| Expanded | 12 | DM | 4.974 | 5.193 | 5.072 | 5.143 | −0.071 | 0.015 | 2/5 |
| Expanded | 12 | Both | 4.953 | 4.910 | 4.812 | 4.775 | +0.037 | 0.011 | 4/9 |

The four error columns give mean 1-Wasserstein distances (MV/cm). Smaller values indicate closer agreement. Run balances trajectories. Shell also balances inner and outer hits within runs. Contact cycles through distinct contacts within the same run and shell quotas. Gain is Shell minus Contact. Positive values favor Contact. MC SE describes only the Monte Carlo error of this paired difference. Improved counts held-out runs with a lower mean error under Contact. Both gives the two variants equal weight.

### Table S9B. Mean number of distinct contacts represented in a sample of k structures.

| Cohort | k | Random | Run | Shell | Contact |
| --- | --- | --- | --- | --- | --- |
| Selected | 6 | 4.455 | 4.934 | 5.119 | 5.653 |
| Selected | 12 | 7.688 | 8.497 | 8.802 | 10.116 |
| Expanded | 6 | 4.810 | 5.384 | 5.547 | 5.788 |
| Expanded | 12 | 8.367 | 9.346 | 9.524 | 11.158 |

A contact contributing hits in both shells is counted once. Each draw takes the first k unique frames of a randomized selection order that does not use the fields. The two budgets share the same initial six frames. No QM/MM energy was evaluated.

### Table S9C. Errors by held-out trajectory for the four fixed-budget sampling rules.

| Cohort | Held out | k | Pool n | Test n | Random | Run | Shell | Contact | Gain |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Selected | V70A 1 | 6 | 251 | 12 | 3.514 | 4.048 | 4.334 | 5.443 | −1.109 |
| Selected | V70A 1 | 12 | 251 | 12 | 3.191 | 3.975 | 4.264 | 5.436 | −1.173 |
| Selected | V70A 2 | 6 | 171 | 92 | 8.571 | 8.416 | 7.840 | 6.285 | +1.555 |
| Selected | V70A 2 | 12 | 171 | 92 | 8.599 | 8.396 | 7.833 | 6.659 | +1.174 |
| Selected | V70A 3 | 6 | 104 | 159 | 7.733 | 5.084 | 5.212 | 6.252 | −1.040 |
| Selected | V70A 3 | 12 | 104 | 159 | 7.715 | 4.919 | 5.053 | 5.902 | −0.849 |
| Selected | DM 1 | 6 | 213 | 40 | 2.997 | 3.847 | 3.562 | 3.607 | −0.045 |
| Selected | DM 1 | 12 | 213 | 40 | 2.727 | 3.610 | 3.336 | 3.396 | −0.060 |
| Selected | DM 2 | 6 | 101 | 152 | 6.766 | 6.036 | 5.457 | 5.712 | −0.256 |
| Selected | DM 2 | 12 | 101 | 152 | 6.775 | 5.989 | 5.445 | 5.673 | −0.228 |
| Selected | DM 3 | 6 | 192 | 61 | 9.301 | 8.727 | 8.465 | 8.439 | +0.027 |
| Selected | DM 3 | 12 | 192 | 61 | 9.349 | 8.714 | 8.467 | 8.389 | +0.078 |
| Expanded | V70A 1 | 6 | 330 | 12 | 3.653 | 4.330 | 4.602 | 5.016 | −0.415 |
| Expanded | V70A 1 | 12 | 330 | 12 | 3.454 | 4.239 | 4.537 | 4.962 | −0.425 |
| Expanded | V70A 2 | 6 | 250 | 92 | 6.991 | 6.795 | 6.300 | 5.647 | +0.653 |
| Expanded | V70A 2 | 12 | 250 | 92 | 6.946 | 6.767 | 6.264 | 5.636 | +0.628 |
| Expanded | V70A 3 | 6 | 183 | 159 | 6.649 | 5.158 | 5.301 | 5.693 | −0.392 |
| Expanded | V70A 3 | 12 | 183 | 159 | 6.645 | 4.962 | 5.208 | 5.595 | −0.387 |
| Expanded | V70A 4 | 6 | 263 | 79 | 2.969 | 2.804 | 2.455 | 1.981 | +0.473 |
| Expanded | V70A 4 | 12 | 263 | 79 | 2.681 | 2.542 | 2.197 | 1.433 | +0.764 |
| Expanded | DM 1 | 6 | 323 | 40 | 2.553 | 3.549 | 3.394 | 3.516 | −0.122 |
| Expanded | DM 1 | 12 | 323 | 40 | 2.223 | 3.227 | 3.121 | 3.279 | −0.158 |
| Expanded | DM 2 | 6 | 211 | 152 | 4.116 | 5.408 | 5.151 | 5.338 | −0.187 |
| Expanded | DM 2 | 12 | 211 | 152 | 4.047 | 5.390 | 5.110 | 5.319 | −0.209 |
| Expanded | DM 3 | 6 | 302 | 61 | 8.960 | 6.950 | 6.751 | 6.672 | +0.080 |
| Expanded | DM 3 | 12 | 302 | 61 | 8.988 | 6.870 | 6.722 | 6.635 | +0.087 |
| Expanded | DM 4 | 6 | 354 | 9 | 6.807 | 5.831 | 5.909 | 5.830 | +0.079 |
| Expanded | DM 4 | 12 | 354 | 9 | 6.750 | 5.784 | 5.825 | 5.751 | +0.074 |
| Expanded | DM 6 | 6 | 262 | 101 | 3.101 | 4.799 | 4.626 | 4.813 | −0.187 |
| Expanded | DM 6 | 12 | 262 | 101 | 2.860 | 4.696 | 4.580 | 4.728 | −0.148 |

A pool contains only other trajectories of the same variant. Test n counts aligned frames in the held-out run. Estimates are means over 1,000 paired draws per held-out run. Runs 4 and 6 denote the additional trajectories in Table S4C, Part 9. Cohorts overlap. Errors and gains are in MV/cm.
