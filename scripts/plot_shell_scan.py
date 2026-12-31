"""Render Figure S2 from the shell decomposition output of the public driver."""
from pathlib import Path
import sys
import csv
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FormatStrFormatter


def render(source, dst):
    with Path(source).open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.8, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(7.8, 2.94), sharey=True)
    fig.subplots_adjust(left=.097, bottom=.23, right=.982, top=.754, wspace=.132)
    for ax, name, label in zip(axes, ("selected", "expanded"),
                                 ("a   Selected runs (3 + 3)", "b   Expanded runs (4 + 5)")):
        part = [r for r in rows if r["cohort"] == name]
        x = [float(r["split_A"]) for r in part]
        if len(part) != 14:
            raise ValueError(name)
        ax.axvspan(4.10, 4.30, color="#e9eff4", lw=0)
        ax.axhline(0, color="#a8b0b7", lw=.7)
        for key, title, color, marker in (
            ("composition", "Population (C)", "#146398", "o"),
            ("within", "Within shell (W)", "#bd4a16", "s"),
            ("delta", "Total (C + W)", "#222222", None)):
            ax.plot(x, [float(r[key]) for r in part], label=title, color=color, marker=marker,
                    lw=1.45, linestyle=":" if marker is None else "-", ms=3.8)
        ax.set_title(label, loc="left", pad=6, fontweight="bold", fontsize=10)
        ax.set_xticks([3.80, 3.95, 4.10, 4.30, 4.45])
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_yticks([-.4, 0, .4, .8, 1.2])
        ax.set_ylim(-.46,1.4)
        ax.set_xlim(3.777,4.473)
        ax.set_xlabel("Fe2–C boundary (Å)")
    axes[0].set_ylabel("Field difference (MV/cm)")
    axes[0].legend(loc="center", bbox_to_anchor=(1.04,1.35), ncol=3, frameon=False)
    dst=Path(dst)
    dst.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(dst, dpi=360, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    render(*sys.argv[1:])
