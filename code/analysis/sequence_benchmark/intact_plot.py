"""Show where the extra occupied positions occur in the primary families."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

from census import OUT, check, read
from intact import BASE

INK, GRAY, BLUE, ORANGE, GREEN = "#122E43", "#466078", "#246599", "#B84614", "#11766A"


def plot():
    rows = [r for r in read(BASE/"family.csv") if r["panel"] == "primary" and r["view"] == "intact_union"
            and r["method"] == "SA"]
    fractions = {r["pfam"]: float(r["raw_gap_fraction"]) for r in read(OUT/"cohort.csv")}
    x = [fractions[r["pfam"]] for r in rows]
    y = [float(r["median_output"])/float(r["median_test"]) for r in rows]
    bands = [r for r in read(BASE/"support.csv") if r["panel"] == "primary"]
    check(len(rows) == 120 and len(bands) == 18, "primary scope")
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.5, 6.3))
    fig.subplots_adjust(left=.073, right=.965, top=.74, bottom=.225, wspace=.24)
    fig.text(.044, .913, "SA fills most positions that are usually gaps in natural domains",
             color=INK, fontsize=18, weight="bold")
    fig.text(.044, .851, f"Median output length exceeded median natural domain length in {sum(v > 1 for v in y)} of {len(y)} families.",
             color=GRAY, fontsize=11.6)
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#d8e2e8", linewidth=.75)
        ax.tick_params(length=0, labelsize=10, colors=GRAY, pad=6)
        ax.spines[:].set_visible(False)
    left.set_title("A   Occupied positions", fontsize=12.4, color=INK, weight="bold", loc="left", pad=14)
    for offset, label, key, color in [(-.25, "Training rows", "SA", BLUE), (0, "SA", "SA", ORANGE),
                                       (.25, "Consensus with noise", "consensus_noise", GREEN)]:
        column = "train_fraction" if offset < 0 else "output_fraction"
        values = [float(r[column]) for r in bands if r["method"] == key]
        bars = left.bar(np.arange(3)+offset, values, width=.225, label=label, color=color)
        left.bar_label(bars, labels=[f"{100*v:.1f}" for v in values], fontsize=9, color=INK, padding=4)
    left.set_ylim(0, 1.16)
    left.set_yticks(np.arange(0, 1.1, .25))
    left.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    left.set_xticks([0, 1, 2], ["≤10%", ">10% to 50%", ">50%"])
    left.set_xlabel("Share of training rows observed in a column", color=INK, labelpad=9, fontsize=10.4)
    left.legend(frameon=False, loc="upper center", bbox_to_anchor=(.5, -.2), ncol=3, handlelength=1.1,
                columnspacing=1.4, labelcolor=INK, fontsize=9.6)
    right.set_title("B   Ratio of median lengths, SA to natural domains",
                    fontsize=12.1, color=INK, weight="bold", loc="left", pad=14)
    right.set_xlim(-.02, .65)
    right.set_ylim(.90, 2.70)
    right.set_xticks(np.arange(0, .61, .10))
    right.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    right.set_yticks([1, 1.4, 1.8, 2.2, 2.6], ["1.0×", "1.4×", "1.8×", "2.2×", "2.6×"])
    right.axhline(1., color=GRAY, lw=1.1)
    right.scatter(x, y, s=36, color=ORANGE, edgecolors="white", linewidths=.6, alpha=.84)
    right.set_xlabel("Gap fraction in the original seed alignment", color=INK, labelpad=9, fontsize=10.4)
    fig.text(.565, .075, "Each point represents one family. A ratio of 1 means equal medians.",
             color=GRAY, fontsize=9.5)
    fig.savefig(BASE/"occupancy.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    plot()
