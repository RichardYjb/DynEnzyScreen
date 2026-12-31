# DynEnzyScreen Cross-Enzyme Comparative Benchmark (external_petase_benchmark_v1)

- Temperature: `310.15 K` | Default stride: `1` (overridden per system when configured)
- LEF reported as collision-free **Median (IQR)** and **NAC-frame Median** (MV/cm, $\varepsilon_{\text{eff}}=1$), with probe-collision guard `min_probe_env_dist_A = 1.5 Å`.

| Family | System | Variant | Stride | Frames | Frame-0 NAC | Dynamic NAC% | dG_conf (kcal/mol) | Axis 1 E_par Static0 / Med (IQR) / NAC-Med | Collisions | Top + / - Res | Axis 2 E_par Med (IQR) |
|---|---|---|---:|---:|:---:|---:|---:|---|---:|---|---|
| IsPETase | `IsPETase_WT` | WT (6EQE, 1x baseline) | 1 | 1000 | NO | 0.00% | n.o. (0 hits) | `attack_OG_to_C` (midpoint): 1.1181 / 6.0485 (30.4864) / - | 575 | TRP64 / ASP173 | `carbonyl_C_to_O`: -1.7613 (18.9252) |
| IsPETase | `IsPETase_ThermoPETase` | ThermoPETase (6IJ6, S121E/D186H/R280A) | 1 | 1000 | NO | 0.00% | n.o. (0 hits) | `attack_OG_to_C` (midpoint): -4.7593 / 5.2176 (32.2129) / - | 545 | TYR54 / HID204 | `carbonyl_C_to_O`: -2.0952 (17.8565) |
| IsPETase | `IsPETase_DuraPETase` | DuraPETase (6KY5, 10-point mutant) | 1 | 1000 | NO | 0.00% | n.o. (0 hits) | `attack_OG_to_C` (midpoint): -34.3038 / 3.834 (41.9627) / - | 493 | ARG135 / HID204 | `carbonyl_C_to_O`: -0.0945 (17.259) |
| IsPETase | `IsPETase_FAST_PETase` | FAST-PETase (7SH6, 5-point mutant) | 1 | 1000 | NO | 0.00% | n.o. (0 hits) | `attack_OG_to_C` (midpoint): -34.3889 / 15.6078 (29.232) / - | 275 | TRP126 / HID204 | `carbonyl_C_to_O`: -3.5071 (16.6844) |
