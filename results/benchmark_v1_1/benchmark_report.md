# DynEnzyScreen Cross-Enzyme Comparative Benchmark (cross_enzyme_benchmark_v1_1)

- Temperature: `310.15 K` | Default stride: `10` (overridden per system when configured)
- LEF reported as collision-free **Median (IQR)** and **NAC-frame Median** (MV/cm, $\varepsilon_{\text{eff}}=1$), with probe-collision guard `min_probe_env_dist_A = 1.5 Å`.

| Family | System | Variant | Stride | Frames | Frame-0 NAC | Dynamic NAC% | dG_conf (kcal/mol) | Axis 1 E_par Static0 / Med (IQR) / NAC-Med | Collisions | Top + / - Res | Axis 2 E_par Med (IQR) |
|---|---|---|---:|---:|:---:|---:|---:|---|---:|---|---|
| PLA2G15 | `PLA2G15_DPG_md1` | DPG (DOPG, fast) | 10 | 1965 | NO | 20.56% | 0.97 | `attack_OG_to_C` (midpoint): -24.7497 / -31.3753 (21.532) / -37.9716 | 0 | ASP211 / HID359 | `carbonyl_C_to_O`: -67.7002 (14.7818) |
| PLA2G15 | `PLA2G15_R22_md1` | R22 (R,R-2,2'-BMP, medium) | 10 | 1959 | YES | 6.69% | 1.67 | `attack_OG_to_C` (midpoint): -45.3048 / -22.8765 (39.6854) / -41.7755 | 0 | MET166 / LYS202 | `carbonyl_C_to_O`: -51.6364 (50.3058) |
| PLA2G15 | `PLA2G15_B23_md1` | B23 (S,S-2,3'-BMP, resistant, md1) | 10 | 1965 | YES | 5.24% | 1.82 | `attack_OG_to_C` (midpoint): -45.5996 / -36.549 (11.8182) / -44.6326 | 0 | ASN168 / HID359 | `carbonyl_C_to_O`: -60.9884 (12.3693) |
| PLA2G15 | `PLA2G15_B23_md2` | B23 (S,S-2,3'-BMP, resistant, md2) | 10 | 2000 | NO | 0.00% | n.o. (0 hits) | `attack_OG_to_C` (midpoint): -47.9348 / -29.0012 (34.8756) / - | 0 | MET166 / HID359 | `carbonyl_C_to_O`: -49.0704 (30.4075) |
| AOX1 | `AOX1_ERL_md1` | ERL (head-in) | 1 | 2000 | NO | 0.00% | n.o. (0 hits) | `hydride_H2_to_SO` (atom_b): 15.0142 / -30.2418 (22.3771) / - | 0 | GLU1270 / ARG921 | `alkyne_SO_to_CET`: 50.3342 (19.3633) |
| AOX1 | `AOX1_E2M_md1` | E2M (head-in, C2-Me blocked) | 1 | 2000 | NO | 0.00% | n.o. (0 hits) | `c2_OR_to_C2` (atom_a): -57.7321 / 44.0097 (133.4812) / - | 0 | GLY1088 / LYS893 | `alkyne_SO_to_CET`: 18.9398 (13.9386) |
| AOX1 | `AOX1_ETH_md1` | ETH (head-in, 4H-erlotinib ethyl control) | 1 | 2000 | NO | 0.00% | n.o. (0 hits) | `hydride_H2_to_SO` (atom_b): 8.9105 / 7.2571 (20.0283) / - | 0 | GLU1270 / ARG921 | `alkyne_SO_to_CET`: 14.5785 (17.7862) |
| AOX1 | `AOX1_ERL_tail_md1` | ERL_tail (alkyne-in) | 1 | 2000 | NO | 22.10% | 0.93 | `alkyne_SO_to_CET` (midpoint): 24.4227 / 3.8826 (22.282) / 14.5316 | 1 | ARG921 / GLU1270 | `alkyne_probe_CET`: 21.7329 (11.7768) |
| AOX1 | `AOX1_E2M_tail_md1` | E2M_tail (alkyne-in, C2-Me) | 1 | 1900 | NO | 0.11% | 4.23 | `alkyne_SO_to_CET` (midpoint): 39.1305 / 22.5276 (24.7181) / 7.8901 | 129 | ARG921 / GLU1270 | `alkyne_probe_CET`: 14.7771 (21.0883) |
| AOX1 | `AOX1_ETH_tail_md1` | ETH_tail (ethyl-in control, no alkyne) | 1 | 1800 | NO | 1.39% | 2.64 | `alkyne_SO_to_CET` (midpoint): 19.1146 / 2.054 (21.8895) / 14.381 | 15 | ARG921 / GLU1270 | `alkyne_probe_CET`: 27.9512 (14.2105) |
| 3U7Q_Nitrogenase | `3U7Q_E2_WT_md1` | WT (md1) | 1 | 2000 | NO | 10.30% | 1.40 | `fe2_to_co2C_atC` (atom_b): -0.0678 / -17.1234 (21.0614) / -13.1258 | 0 | ARG356 / ARG274 | `fe2_to_co2C_mid`: 8.91 (10.6247) |
| 3U7Q_Nitrogenase | `3U7Q_E2_WT_md2` | WT (md2) | 1 | 2000 | NO | 1.05% | 2.81 | `fe2_to_co2C_atC` (atom_b): 13.6472 / -13.404 (12.0652) / -2.9309 | 0 | ASP383 / ARG274 | `fe2_to_co2C_mid`: 1.2195 (9.0224) |
| 3U7Q_Nitrogenase | `3U7Q_E2_WT_md3` | WT (md3) | 1 | 2000 | NO | 0.50% | 3.27 | `fe2_to_co2C_atC` (atom_b): 17.1289 / -12.8971 (14.6446) / 0.7702 | 0 | ARG356 / ASP225 | `fe2_to_co2C_mid`: -17.954 (10.9773) |
| 3U7Q_Nitrogenase | `3U7Q_E2_A67_md1` | V70A (A67, md1) | 1 | 1806 | NO | 23.03% | 0.90 | `fe2_to_co2C_atC` (atom_b): -1.6656 / 3.2817 (19.7664) / 16.8773 | 0 | HIE192 / ARG274 | `fe2_to_co2C_mid`: -9.2109 (9.7825) |
| 3U7Q_Nitrogenase | `3U7Q_E2_Q192_md1` | H195Q (Q192, md1) | 1 | 724 | YES | 0.28% | 3.63 | `fe2_to_co2C_atC` (atom_b): -33.257 / -24.521 (46.2533) / -6.4172 | 0 | ARG356 / ARG274 | `fe2_to_co2C_mid`: -19.3688 (11.9816) |
| 3U7Q_Nitrogenase | `3U7Q_E2_DM_md1` | V70A/H195Q (DM, md1) | 1 | 2000 | NO | 2.55% | 2.26 | `fe2_to_co2C_atC` (atom_b): 2.1878 / -12.926 (34.9673) / -9.3969 | 0 | GLY63 / GLN192 | `fe2_to_co2C_mid`: -15.6951 (15.3944) |
| 3U7Q_Nitrogenase | `3U7Q_E2_DM_md2` | V70A/H195Q (DM, md2) | 1 | 2000 | NO | 8.70% | 1.50 | `fe2_to_co2C_atC` (atom_b): -16.399 / -15.6708 (21.474) / -17.5908 | 0 | ARG356 / ARG274 | `fe2_to_co2C_mid`: -5.6118 (15.194) |
