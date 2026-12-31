# DynEnzyScreen

**How Encounter Sampling Changes Electric-Field Comparisons in Enzyme Simulations**

Jiabin Yin\*, Bin Zhu, Xiangyang Chen\*

Frontiers Science Center for Transformative Molecules (FSCTM), Shanghai Key Laboratory for Molecular Engineering of Chiral Drugs, State Key Laboratory of Synergistic Chem-Bio Synthesis, School of Chemistry and Chemical Engineering, Zhangjiang Institute for Advanced Study, Shanghai Jiao Tong University, Shanghai, 200240, China.

DynEnzyScreen checks whether substrate approach geometry and the choice of averaging unit affect comparisons between enzyme variants or substrates. The study covers 32 unique molecular dynamics trajectories and 58,119 frames across nitrogenase, human PLA2G15, human AOX1 and IsPETase. It supports selection of structures for QM/MM calculations. It does not predict catalytic rates.

## Contact counts and snapshot budgets

At a 0.5 ns gap, a single PLA2G15 contact accounts for 403 of the 404 aligned DPG frames. The geometry archive allows the contact count to be checked separately from the field analysis in nitrogenase.

For a hypothetical budget of 12 QM/MM starting structures, cycling among contacts covers more encounters than balancing runs and shells alone. Mean error against a held-out trajectory increases from 5.733 to 5.909 MV/cm in the selected sample and decreases from 4.812 to 4.775 MV/cm in the overlapping expanded sample. Selection never uses the fields. These are [tests of snapshot selection](BUDGET.md) with MD descriptors. No QM/MM energies are calculated.

## Reproduce the public analysis

Use a clean Python 3.12 environment. From the repository root, run

```sh
python -m pip install -r requirements.txt
python reproduce_all_audits.py --rebuild
```

The analysis runs offline after installation. A new `reproduced/` directory contains numerical tables, the reconstructed SI data tables, Figures 1–6, Figures S1 and S2, the TOC graphic and `verification.json`. Re-running selects a new directory. To check the numerical results without retaining outputs, run `python reproduce_all_audits.py --verify-only`.

The driver verifies all **34 available Table S6 files** and recalculates results from archived arrays and analysis records. Six upstream items have archived checksums only. See [scope, inputs and rendering details](ENVIRONMENT.md) and the [quantitative tables](manuscript/SI_Tables_and_Provenance.md). Raw trajectories and private author documents are outside the public build.

To generate only the four-enzyme TOC, run `python plot_acs_toc_graphic.py --out toc_proof --pdf`. The colored bands illustrate equal weighting by frame and by encounter. See the [rendering notes](ENVIRONMENT.md#table-of-contents-graphic).

## What to check

For the six selected nitrogenase trajectories at a 4.50 Å distance threshold and 0.5 ns gap, the V70A minus V70A/H195Q field contrasts are

| Weighting across runs | By frame (MV/cm) | By encounter (MV/cm) | Lower after reweighting in paired omissions | Sign changes in paired omissions |
|---|---:|---:|---:|---:|
| Equal trajectory weights | +1.22 | −1.04 | 9/9 | 1/9 |
| Pooled | +2.47 | −2.47 | 8/9 | 3/9 |

The three additional qualifying runs, taken alone, shift from −1.87 to −0.77 MV/cm under equal run weighting. In the combined sample, 40 overlapping subsets of three runs per variant all show a decrease. The final contrast is negative in 29 subsets and changes sign in 9.

| Output | Content |
|---|---|
| `statistics/grid.csv` | 68 cutoff–gap combinations, additional and expanded samples, and 612 paired omissions |
| `statistics/subsets.csv` | All 40 balanced subsets and both weighting conventions |
| `statistics/boundary.csv`, `statistics/duration.csv` | Boundary exclusions, covariance and alternative duration weights |
| `statistics/radial_splits.csv`, `statistics/shell_decomposition.csv` | 14 split boundaries and the composition and within-shell contributions |
| `statistics/pla_geometry.csv` | PLA2G15 occupancy and distance-matched angle tests |
| `round3.json`, `orientation/`, `ablation_summary.json` | Resampling, angular distributions, radial bins and ablation results |
| diagnostics/pla_encounters.csv, diagnostics/pet_angle.csv | Contact partitions and angle controls (S7) |
| diagnostics/shell_scan.csv, diagnostics/final_contact.csv | Split positions and deletion of one encounter (S8) |
| diagnostics/budget_folds.csv, diagnostics/budget_summary.csv | Matched snapshot budgets and held-out field distributions (S9) |
| `figures/`, `SI_Tables_and_Provenance.md` | Reconstructed illustrations and supporting tables |

For just the seven time-series tables, the following command requires only NumPy and an unused output directory.

```sh
python scripts/array_checks.py . my_tables
```

The numerical checks run independently of pixel-level comparisons. Rendering libraries and fonts can change image bytes. Use `--exact` only in the [reference environment](ENVIRONMENT.md#reference-rendering). A GitHub Actions workflow exercises the public rebuild on Linux.

## Source map

- [Public entry point](reproduce_all_audits.py) and [statistics](scripts/array_checks.py)
- [Figure 1](scripts/rebuild_figure1.py), [Figures 2 and 5](scripts/rebuild_fig25.py), [Figures 3, 4, 6 and S1](scripts/build_nature_figures_suite.py), [Figure S2](scripts/plot_shell_scan.py), [TOC](plot_acs_toc_graphic.py)
- [Input checksums](provenance/inputs.json), [original Table S6 digests](provenance/table_s6.json), [reference image digests](provenance/render_references.json)
- [License](LICENSE)
