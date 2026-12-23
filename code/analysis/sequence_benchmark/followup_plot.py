"""Display the paired reconstruction audit and matched comparison in the primary families."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

from census import read, check
from followup_gaps import REPORT

INK = "#142e43"
MUTED = "#435f73"
TEAL = "#04786e"
RUST = "#b4491a"
FAINT = "#dce4eb"


def plot():
    counts = [r for r in read(REPORT/"projection.csv") if r["panel"] == "primary"]
    paired = [r for r in read(REPORT/"matched.csv") if r["panel"] == "primary" and
              r["control"] == "consensus_noise" and r["limit"] == "2" and int(r["eligible"])]
    check(len(counts) == 600 and len(paired) == 120, "plot coverage")
    total = sum(int(r["gaps"]) for r in counts)
    columns = ["full_raw", "retained_raw", "full_unit", "retained_unit"]
    values = [sum(int(r[k]) for r in counts)/total for k in columns]
    x = np.array([float(r["error"]) for r in paired])
    y = np.array([float(r["forward"]) for r in paired])
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 6.5), gridspec_kw={"width_ratios": [1, 1.06]})
    fig.subplots_adjust(left=.165, right=.966, top=.737, bottom=.238, wspace=.36)
    fig.text(.045, .913, "Reconstruction fills gaps even when the input is a training row",
             fontsize=18, color=INK, weight="bold")
    fig.text(.045, .85, "Two checks across 120 families. The first isolates reconstruction. The second matches outputs on similarity to training data.",
             fontsize=11, color=MUTED)
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.tick_params(length=0, labelsize=10.4, colors=MUTED, pad=6)
        ax.spines[:].set_visible(False)
    left.set_title("A   Original gaps filled", loc="left", fontsize=12.5, color=INK, weight="bold", pad=16)
    labels = ["Original scale\nAll components", "Original scale\nRetained components",
              "Unit length\nAll components", "Unit length\nRetained components"]
    left.barh(range(4), np.ones(4), height=.46, color="#f0f4f7")
    left.barh(range(4), values, height=.46, color=["#527694", "#527694", TEAL, RUST])
    left.set_yticks(range(4), labels)
    left.set_ylim(3.50, -.56)
    left.set_xlim(0, 1.04)
    left.set_xticks(np.arange(0, 1.1, .25))
    left.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    left.grid(axis="x", color=FAINT, lw=.85)
    for i, v in enumerate(values):
        left.text(v-.025 if v > .4 else .02, i, f"{100*v:.2f}%", ha="right" if v > .4 else "left",
                  va="center", fontsize=10.8, weight="bold", color="white" if v > .4 else INK)
    right.set_title("B   SA minus consensus with noise", loc="left", fontsize=12.5, color=INK, weight="bold", pad=16)
    right.grid(color=FAINT, lw=.85)
    right.axhline(0, lw=1.1, color=MUTED)
    right.scatter(x, y, s=32, c=TEAL, linewidth=.6, edgecolor="white", alpha=.85)
    right.set_xlim(0, 20)
    right.set_ylim(-.55, 5.76)
    right.set_xticks(range(0, 21, 4))
    right.set_xlabel("Extra diversity error for SA (points)", color=INK, fontsize=10.6, labelpad=9)
    right.set_ylabel("Gain in nearest test identity (points)", color=INK, fontsize=10.6, labelpad=9)
    fig.text(.045, .082, f"Across {total:,} gaps in 90,000 sampled training rows.", color=MUTED, fontsize=10.2)
    fig.text(.045, .042, "The last bar shows the archived reconstruction settings.", color=MUTED, fontsize=10.2)
    fig.text(.613, .082, f"Each point represents a family. All {len(x)} favored consensus", color=MUTED, fontsize=10.2)
    fig.text(.613, .042, f"on diversity. SA had higher nearest identity in {sum(y>0)}.", color=MUTED, fontsize=10.2)
    fig.savefig(REPORT/"reconstruction.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    plot()
