"""Retrospective, field-blind selection of a fixed number of archived aligned frames.

Usage: python budget_selection.py PUBLIC_ROOT OUTPUT_DIR
Requires only Python 3.12 and NumPy. The output directory need not exist.
Run-level holdouts quantify how well sampled descriptors match another trajectory.
No QM/MM energies, reaction rates or molecular dynamics are calculated here.
"""
import argparse
import csv
from pathlib import Path

import numpy as np


SEED = 20261231
DRAWS = 1000
BUDGETS = (6, 12)
MAX_BUDGET = max(BUDGETS)
METHODS = ("frames", "runs", "shells", "bouts")


def read_runs(root, filename):
    """Index hits in chronological order. One episode can cross both shells."""
    runs = {}
    path = root / "results" / "phase2_audits" / filename
    with np.load(path, allow_pickle=False) as arrays:
        keys = sorted(key.removesuffix("_frame") for key in arrays
                      if key.endswith("_frame") and key.startswith(("V70A_", "DM_")))
        for key in keys:
            if not np.array_equal(arrays[key + "_frame"], np.arange(2000)):
                raise ValueError(f"Expected a complete 2000-frame series for {key}")
            dist = arrays[key + "_dist_A"]
            angles = np.stack([arrays[key + "_theta_O_deg"], arrays[key + "_theta_O1_deg"]])
            field = arrays[key + "_E_prot_eps4"]
            if not all(np.isfinite(a).all() for a in (dist, angles, field)):
                raise ValueError(f"Non-finite input for {key}")
            near = np.flatnonzero(dist <= 4.50)
            # A difference of six indices leaves five consecutive nonproximal
            # saved frames between contacts, the 0.5 ns separation criterion.
            episode = np.cumsum(np.r_[True, np.diff(near) >= 6])
            aligned = ((angles >= 60) & (angles <= 120)).all(axis=0)[near]
            hit = near[aligned]
            if not len(hit):
                raise ValueError(f"No eligible frames for {key}")
            runs[key] = (dist[hit] > 4.15, episode[aligned], field[hit].astype(float))
    return runs


def draw_order(lengths, rng):
    """Order concatenated children by within-child rank with random tie breaks.

    Round one takes at most one candidate per nonempty child, round two the
    second candidates and so forth. An empty or exhausted child is skipped.
    Randomization at a partial round therefore does not favor larger children.
    """
    rank = np.concatenate([np.arange(n) for n in lengths])
    shape = (DRAWS, rank.size)
    tie_breaks = rng.random(shape)
    order = np.lexsort((tie_breaks, np.broadcast_to(rank, shape)), axis=1)
    return order[:, :MAX_BUDGET]


def merge(children, order):
    return np.take_along_axis(np.concatenate(children, axis=1), order, axis=1)


def selections(run_ids, outer, episode_ids, rng):
    """No electric field enters selection. Each draw uses unique frame IDs."""
    n = len(run_ids)
    if n < MAX_BUDGET:
        raise ValueError("Too few eligible training frames to fill the budget")
    priorities = rng.random((DRAWS, n))

    def shuffle(ids):
        order = priorities[:, ids].argsort(axis=1, kind="stable")[:, :MAX_BUDGET]
        return ids[order]

    pool = shuffle(np.arange(n))
    per_run, per_shell, per_bout = [], [], []
    for run in np.unique(run_ids):
        run_frames = np.flatnonzero(run_ids == run)
        per_run.append(shuffle(run_frames))
        shell_frames, shell_bouts = [], []
        for shell in (False, True):
            ids = run_frames[outer[run_frames] == shell]
            if not len(ids):
                continue
            shell_frames.append(shuffle(ids))
            children = [shuffle(ids[episode_ids[ids] == b]) for b in np.unique(episode_ids[ids])]
            bout_order = draw_order([a.shape[1] for a in children], rng)
            shell_bouts.append(merge(children, bout_order))
        # Reuse exactly the same ordering of shell slots in both strategies.
        shell_order = draw_order([a.shape[1] for a in shell_frames], rng)
        per_shell.append(merge(shell_frames, shell_order))
        per_bout.append(merge(shell_bouts, shell_order))
    run_order = draw_order([a.shape[1] for a in per_run], rng)
    samples = {
        "frames": pool,
        "runs": merge(per_run, run_order),
        "shells": merge(per_shell, run_order),
        "bouts": merge(per_bout, run_order),
    }
    for batch in samples.values():
        if batch.shape != (DRAWS, MAX_BUDGET) or (np.diff(np.sort(batch, axis=1), axis=1) == 0).any():
            raise RuntimeError("A draw has a duplicate or incomplete frame set")
        if batch is not pool and not np.array_equal(run_ids[batch], run_ids[samples["runs"]]):
            raise RuntimeError("Run quotas differ")
    if not np.array_equal(outer[samples["shells"]], outer[samples["bouts"]]):
        raise RuntimeError("Shell quotas differ")
    return samples


def empirical_w1(selected, target):
    """Integrate the absolute empirical quantile difference exactly in MV/cm."""
    k, n = selected.shape[1], len(target)
    # Integer quantile breakpoints avoid rounding at tied ranks.
    edges = np.union1d(np.arange(k + 1) * n, np.arange(n + 1) * k)
    train = np.sort(selected, axis=1)[:, edges[:-1] // n]
    test = np.sort(target)[edges[:-1] // k]
    return (np.abs(train - test) * np.diff(edges)).sum(axis=1) / (k * n)


def fold(runs, training, held_out, seed):
    if held_out in training:
        raise RuntimeError("Held-out trajectory in training pool")
    outer, episodes, fields, run_ids = [], [], [], []
    offset = 0
    for i, key in enumerate(training):
        shell, bout, field = runs[key]
        outer.append(shell)
        episodes.append(bout + offset)
        offset += int(bout.max())
        fields.append(field)
        run_ids.append(np.full(len(field), i))
    train = np.concatenate(fields)
    test = runs[held_out][2]
    ids = np.concatenate(episodes)
    samples = selections(np.concatenate(run_ids), np.concatenate(outer), ids,
                         np.random.Generator(np.random.PCG64(seed)))
    for k in BUDGETS:
        errors, counts = {}, {}
        for method in METHODS:
            batch = samples[method][:, :k]
            errors[method] = empirical_w1(train[batch], test)
            unique = 1 + (np.diff(np.sort(ids[batch], axis=1), axis=1) > 0).sum(axis=1)
            counts[method] = unique.mean()
        # Positive gain means lower W1 when adding within-shell bout rotation.
        gain = errors["shells"] - errors["bouts"]
        row = dict(held_out=held_out, budget=k, train_hits=len(train), test_hits=len(test))
        row.update({f"w1_{m}": errors[m].mean() for m in METHODS})
        row.update(gain_vs_shells=gain.mean(),
                   mcse_gain=gain.std(ddof=1) / np.sqrt(DRAWS))
        row.update({f"mean_bouts_{m}": counts[m] for m in METHODS})
        yield row


def aggregate(rows, scope):
    """Average Monte Carlo means within folds before aggregating holdouts."""
    weights = np.ones(len(rows))
    if scope == "equal_variants":
        variants = np.array([r["variant"] for r in rows])
        weights = np.array([1 / np.sum(variants == v) for v in variants])
    weights /= weights.sum()
    gains = np.array([r["gain_vs_shells"] for r in rows])
    output = dict(scope=scope, folds=len(rows), lower_w1_than_shells=int((gains > 0).sum()))
    for name in rows[0]:
        if name.startswith(("w1_", "mean_bouts_")) or name == "gain_vs_shells":
            output[name] = np.sum(weights * [r[name] for r in rows])
        if name == "mcse_gain":
            # Simulation error only. Fold inputs and targets are fixed, and
            # each fold uses an independent random-number stream.
            output[name] = np.sqrt(np.sum((weights * [r[name] for r in rows]) ** 2))
    return output


def write_csv(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.6f}" if isinstance(v, (float, np.floating)) else v
                             for k, v in row.items()})


def main(root, output):
    selected = read_runs(root, "3u7q_group_b_per_frame.npz")
    extra = read_runs(root, "3u7q_extra_noexit_per_frame.npz")
    if len(selected) != 6 or len(extra) != 3 or selected.keys() & extra.keys():
        raise ValueError("Unexpected trajectory cohorts")
    folds, summary = [], []
    for ci, (cohort, runs) in enumerate([("selected", selected), ("expanded", {**selected, **extra})]):
        current = []
        for vi, variant in enumerate(("V70A", "DM")):
            keys = sorted(q for q in runs if q.startswith(variant + "_"))
            for fi, held in enumerate(keys):
                training = [q for q in keys if q != held]
                for metrics in fold(runs, training, held, [SEED, ci, vi, fi]):
                    current.append(dict(cohort=cohort, variant=variant, **metrics))
        folds.extend(current)
        for k in BUDGETS:
            group = [r for r in current if r["budget"] == k]
            for scope in ("V70A", "DM", "equal_folds", "equal_variants"):
                subset = [r for r in group if scope.startswith("equal_") or r["variant"] == scope]
                summary.append(dict(cohort=cohort, budget=k, **aggregate(subset, scope)))
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "budget_folds.csv", folds)
    write_csv(output / "budget_summary.csv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_root", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    main(args.public_root, args.output_dir)
