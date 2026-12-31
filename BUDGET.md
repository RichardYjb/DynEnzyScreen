# Fixed-budget snapshot selection

## Scope and inputs

The test asks whether a small set of aligned frames recovers the protein field distribution in a different retained trajectory of the same variant. Each budget counts distinct candidate frames for possible QM/MM work. The test uses archived MD descriptors only. It does not evaluate energies, barriers or catalytic activity.

From the repository root in a Python environment with NumPy installed, run

~~~sh
python scripts/budget_selection.py . selection_results
~~~

The input files are results/phase2_audits/3u7q_group_b_per_frame.npz and results/phase2_audits/3u7q_extra_noexit_per_frame.npz. The script refuses to overwrite existing output CSVs.

## Selection and evaluation

We held out one entire trajectory of each variant in turn. Each fold used only the remaining trajectories of that variant. The selected set contained three runs per variant. The expanded set included these same runs and one additional V70A and two additional V70A/H195Q runs. The two sets therefore overlap. Only frames with Fe2–C distance at most 4.50 Å and both Fe2–C–O angles in the 60°–120° interval were eligible. Each run was segmented before angular filtering. Five consecutive saved frames outside 4.50 Å separated encounters.

The four strategies used the same eligible frames and the same random frame priorities within each draw. The selectors had no access to the fields. In each of 1,000 draws per fold, we selected 12 frames without replacement, using the first six for the smaller budget. Strategies were

1. **frames** — a uniform draw from pooled hits.
2. **runs** — cycle through available trajectories, sampling hits uniformly within each.
3. **shells** — additionally balance hits within each trajectory across the inner (≤4.15 Å) and outer (4.15–4.50 Å, excluding 4.15 Å) shells.
4. **bouts** — retain exactly the same per-run and per-shell quotas as **shells**, but cycle through distinct qualifying encounters in each run and shell before taking a second hit from any available encounter.

Each level allocates one slot per nonempty group per round in random order. It skips exhausted groups and reallocates remaining slots to groups with available frames. An encounter spanning both shells is eligible in each shell, but counts once in total encounter coverage. The generator is NumPy PCG64 with seed sequence [20261231, cohort, variant, fold]. Cohort indices are 0 for selected and 1 for expanded. Variant indices are 0 for V70A and 1 for DM. Fold indices start at zero in lexical order of the run keys.

The primary endpoint is empirical 1-Wasserstein distance in MV/cm. We integrate the absolute difference between empirical field quantile functions of the equally weighted selected frames and all equally weighted aligned frames in the held-out run. Lower values indicate closer distributions. The evaluation target is frame weighted, so the design does not test recovery of a distribution with equal weights across encounters. Held-out runs contain 9–159 hits. Finite-sample errors and run-to-run differences both affect the distances. These data do not support inference about independent new variants.

## Outputs

- budget_folds.csv contains one row for each cohort, held-out run and budget. Each w1 column is the mean across draws. mean_bouts counts distinct encounters represented per draw.
- budget_summary.csv averages fold means by variant, across all folds with equal weights or across the two variant means with equal weights. For unequal run counts, equal_variants gives the two variants the same weight.
- gain_vs_shells is W1(shells) minus W1(bouts). A positive value favors encounter rotation. lower_w1_than_shells counts the folds with positive mean gain. mcse_gain is the Monte Carlo standard error of paired gain, conditional on the input runs. For weighted summaries it combines the independent random draws across folds using the squared fold weights. It quantifies simulation noise only. The folds share training trajectories and are not independent experimental replicates.

## Interpretation

For 12 snapshots, balancing runs and shells reduced the mean held-out distance from 6.393 to 5.733 MV/cm in the selected set and from 4.953 to 4.812 MV/cm in the expanded set, giving the two variants equal weight. Adding encounter rotation increased the mean number of represented encounters from 8.80 to 10.12 and from 9.52 to 11.16, respectively. The distance rose to 5.909 MV/cm in the selected set and fell slightly to 4.775 MV/cm in the expanded set. At either budget, rotation reduced the distance in two of six selected and four of nine expanded folds. For example, in the original six runs at a budget of 12, rotation decreased the distance for held-out V70A run 2 by 1.174 MV/cm but increased it for V70A run 1 by 1.173 MV/cm. The observations support separating encounter coverage from the task of representing a frame-weighted field distribution.
