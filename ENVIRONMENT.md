# Rendering and independent checks

The supported installation uses Python 3.12 and the versions in `requirements.txt`. The tests check numerical results separately from rendering. `--verify-only` writes its calculations to an isolated temporary directory. `--rebuild` also generates the figures and copies results to a new output directory. Repeated runs leave existing outputs intact.

## Reference rendering

The reference PNG and TIFF files were rendered on Windows using Arial, Python 3.12.7, NumPy 2.0.2, SciPy 1.14.1, Matplotlib 3.9.3 (conda-forge, system FreeType 2.12.1), Pillow 11.0.0, ReportLab 4.4.10 and Poppler pdftoppm 26.11.0. The font files are not distributed here. Figure 1 uses the PDF renderer, with pypdfium2 as a fallback. Set `PDFTOPPM` to an executable path if necessary. Font availability, FreeType builds and PNG compression can change file hashes. The pip build of Matplotlib 3.9.3 on Windows used FreeType 2.6.1 in our independent test.

The numerical and rendering tests have different purposes.

- `python reproduce_all_audits.py --verify-only` checks the archived inputs and numerical results.
- `python reproduce_all_audits.py --rebuild` additionally checks the figure files, TOC dimensions and pixel agreement between the PNG and TIFF versions. It records exact matches to the reference files in `verification.json`.
- `python reproduce_all_audits.py --rebuild --exact` also requires all ten reference image digests. Use this setting only if replicating the reference rendering environment.

## Table of contents graphic

The four enzymes share one schematic of frame and encounter weighting. The three illustrative encounters from Figure 1a are arranged with the longest group in the center (2, 8 and 2 aligned frames). In the upper row each frame has equal weight. In the lower row each encounter has equal weight. The widths do not encode measured electric fields, elapsed time, or a comparison between the enzymes.

Run `python plot_acs_toc_graphic.py --out toc_proof --pdf` to render only the TOC and keep a vector proof. The PNG and TIFF are 975 × 525 pixels at 300 dpi. The reference uses ReportLab 4.4.10, pypdfium2 5.13.0, Arial and Pillow 11.0.0. On other systems the script can use Liberation Sans or DejaVu Sans. The workflow checks agreement between the two raster formats at every pixel, independently of the reference file hashes.

## Scope of the stored information

The three NPZ files allow independent time-series calculations on the selected and expanded nitrogenase samples and two-dimensional geometry calculations in PLA2G15. The latter archive stores distances and angles. It does not include per-frame electric fields. AOX1 probe and hydration summaries, residue decompositions, the IsPETase preparation stages and other coordinate-derived quantities are taken from archived analyses. The repository contains five pre-rendered PyMOL views. The TOC uses the same four active-site views as Figure 1. The driver reads those views and regenerates the panels. It does not rerender molecular structures from raw coordinates.

The archive has no complete AMBER production data. The six digest-only entries in Table S6 are not counted as verified files. The archived upstream commands, obtainable with `--print-hpc-commands`, describe additional work requiring external inputs. Cluster paths in the original records are provenance strings. The offline driver never needs those paths.

## Provenance

`provenance/table_s6.json` stores 34 file digests against the original logical paths. The previous program is preserved byte for byte at [provenance/905e425/reproduce_all_audits.py](provenance/905e425/reproduce_all_audits.py), matching [the original commit](https://github.com/RichardYjb/DynEnzyScreen/blob/905e4253739f6fe14e65dba8e34b55034b3bc660/reproduce_all_audits.py). The public entry point has since been extended. It stages this one historical file at its original path in a temporary working tree so that the published Table S6 remains testable. All other Table S6 files use the listed paths. Run the top-level driver, not the archived copy.

`provenance/inputs.json` separately checks the inputs needed for the current replay, including the updated plotting sources. `provenance/render_references.json` identifies the expected image files. Changes to inputs require a new, reviewed set of checksums. The hashes check file integrity. They cannot establish that a scientific assumption is correct.

## Statistical conventions

The contrast is the protein-only field in V70A minus the field in V70A/H195Q (DM), in MV/cm. The primary analysis requires a distance at most 4.50 Å and both angles in [60°, 120°]. A gap of five consecutive nonproximal frames separates contacts at the 0.1 ns saved-frame interval. Only encounters with at least one aligned frame enter the field comparisons. Each run receives equal weight unless a column is marked `pooled`.

In the CSV outputs, `change` is the encounter-weighted contrast minus the frame-weighted contrast. A negative change, a negative endpoint and a sign reversal are distinct tests. The grid uses 17 distances from 4.20 to 5.00 Å and four gap thresholds. For a comparison requiring every run to contribute, undefined estimates are labelled `nan` when any run has no qualifying frames. The driver also leaves the paired pooled columns undefined in those rows. The 40 subsets and the paired omissions overlap and are sensitivity analyses.

## Optional local author build

The public build ends with statistics, source tables, figures and the TOC. With the separate author inputs, `--author-inputs PATH --strict-no-placeholders` also builds and tests Word files in isolation. These sources are not distributed in this repository. Only supply trusted local sources, because this option runs the author's document builder. The original package's read-only verification runs inside the temporary workspace after document generation.


## Additional tables

The diagnostics directory contains the inputs to Figure S2 and the tabulated results of the [fixed-budget comparison](BUDGET.md). Numerical tests check the encounter partitions in PLA2G15, the angle criteria in IsPETase and the field decomposition and snapshot errors in nitrogenase. Accuracy and F1 from the historical ablation archive reflect retrospective labels. The current S2 tables report geometric thresholds and experimental context separately. No activity classifier is validated by the replay.
