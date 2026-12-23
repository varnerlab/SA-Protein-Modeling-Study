"""Draw the primary comparison and within-family bootstrap intervals from the audit tables."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory

DEST = Path(__file__).resolve().parents[3] / "reviews/evidence-audit/consensus"
TEAL, PURPLE, INK, GREY = "#007568", "#6C43AD", "#182F42", "#506678"


def primary(name):
    with (DEST / (name + ".csv")).open() as fp:
        return {r["family"]: r for r in csv.DictReader(fp) if r["view"] == "within_2pp"}


def render():
    summary, boot = primary("summary"), primary("uncertainty")
    ordered = sorted(summary.values(), key=lambda r: (r["eligible"] == "0", float(r["advantage"])))
    fig = plt.figure(figsize=(11.6, 6.5), facecolor="white")
    ax = fig.add_axes([.255, .228, .582, .536])
    fig.text(.045, .923, "Consensus with noise came closer to stored diversity", fontsize=20,
             weight="bold", color=INK)
    fig.text(.045, .868, "All seven families with at least 75 matched pairs favored the control.",
             fontsize=13, color=GREY)
    ax.set_xlim(-19, 7)
    ax.set_ylim(-.6, 7.6)
    ax.axvline(0, color=INK, lw=1.2)
    ax.set_xticks([-15, -10, -5, 0, 5])
    ax.tick_params(length=0, labelsize=11, colors=GREY, pad=6)
    ax.grid(axis="x", color="#DAE3E8", lw=.7)
    ax.set_axisbelow(True)
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)

    # Align the outer columns with the intervals even when family names vary in length.
    trans = blended_transform_factory(fig.transFigure, ax.transData)
    for x, label, align, color in [(.045, "Family", "left", GREY), (.24, "Pairs", "right", GREY),
                                    (.275, "←  Favors control", "left", TEAL),
                                    (.82, "Favors SA  →", "right", PURPLE), (.951, "Difference", "right", GREY)]:
        fig.text(x, .79, label, color=color, weight="bold", ha=align, fontsize=11)
    for i, row in enumerate(ordered):
        y = 7-i
        f = row["family"]
        delta = float(row["advantage"])
        lo, hi = (float(boot[f][k]) for k in ("advantage_lo", "advantage_hi"))
        color = TEAL if delta < 0 else PURPLE
        marker = "o" if int(row["eligible"]) else "D"
        if not int(row["eligible"]):
            ax.axhline(y+.5, color="#ACBBC5", linestyle="--", lw=.9)
        ax.plot([lo, hi], [y, y], linewidth=2.6, color=color, solid_capstyle="round")
        ax.plot(delta, y, marker=marker, ms=8.5, mec="white", mew=.8, color=color)
        label = f.replace("Defensin_beta", "Defensin β") + ("*" if marker == "D" else "")
        for x, value, align, c in [(.045, label, "left", INK), (.24, row["n"], "right", GREY),
                                    (.951, f"{delta:+.2f}".replace("-", "−"), "right", color)]:
            ax.text(x, y, value, transform=trans, ha=align, va="center", color=c, fontsize=12,
                    weight="bold" if x == .951 else "normal", clip_on=False)
    ax.set_xlabel("Control error minus SA error  (percentage points)", fontsize=11, labelpad=8, color=INK)
    fig.text(.045, .081, "Error measures how far within-set pairwise identities depart from the stored family distribution.",
             color=GREY, fontsize=10.5)
    fig.text(.045, .042, "Bars show 95% bootstrap intervals within each family.  * WW had too few matches for the pilot decision.",
             color=GREY, fontsize=10.5)
    fig.savefig(DEST / "diversity.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    render()
