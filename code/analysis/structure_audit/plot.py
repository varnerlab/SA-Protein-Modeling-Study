"""Display all observations alongside the eight selections used in the overlay gallery."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from references import OUT, read
from score import GEN
from summarize import arr, group_by

INK, MUTED, HIGHLIGHT = "#172d44", "#4b6275", "#eb8d19"
GROUPS = [("ESMFold", GEN, "#006a73"), ("ESMFold", "Stored", "#596b85"),
          ("ESMFold", "SA retrieval", "#805a96"), ("ESMFold", "Bootstrap", "#9b7353"),
          ("AF2", GEN, "#006a73"), ("AF2", "Stored", "#596b85")]


def main():
    rows = read(OUT/"observations.csv")
    groups = group_by(rows, "family", "predictor", "method")
    selection = {r["family"]:r["index"] for r in rows if r["gallery"]=="1"}
    rng = np.random.default_rng(81)
    fig, axes = plt.subplots(8, 2, figsize=(13.2, 16), sharex="col")
    fig.subplots_adjust(left=.284, right=.97, top=.889, bottom=.087, hspace=.18, wspace=.08)
    fig.text(.036,.964,"Predicted agreement with the reference domain and model confidence",
             weight="bold", color=INK, fontsize=17)
    fig.text(.036,.936,"Dots are individual predictions. Vertical bars mark medians. Diamonds link each gallery example to its ESMFold prediction.",
             color=MUTED, fontsize=11.3)
    fig.text(.036,.903,"Family",color=INK,weight="bold",fontsize=11)
    fig.text(.144,.903,"Predictor / group",color=INK,weight="bold",fontsize=10.8)
    fig.text(.277,.903,"n",color=INK,weight="bold",ha="right",fontsize=10.8)
    for a, label in zip(axes[0], ["TM-score by observed reference length", "Mean Cα confidence (pLDDT)"]):
        a.set_title(label, fontsize=12,weight="bold",color=INK,pad=14)
    for i, family in enumerate(selection):
        for c, (field, ticks, threshold) in enumerate([("tm_ref",np.arange(0,1.01,.2),.5),
                                                        ("plddt_ca",np.arange(0,101,20),70)]):
            ax = axes[i, c]
            ax.set_xlim(-.02*ticks[-1], 1.02*ticks[-1])
            ax.set_xticks(ticks)
            ax.set_yticks([])
            ax.set_ylim(-.53, 5.53)
            ax.set_axisbelow(True)
            ax.set_facecolor("#f5f8fa" if i%2==0 else "white")
            ax.grid(axis="x",color="#dce4e8",lw=.65)
            ax.axvline(threshold,color="#8194a2",ls=(0,(3,3)),lw=.9)
            ax.axhline(1.5,color="#c4d0d9",lw=.7)
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0,colors=MUTED,pad=4,labelsize=10)
            if c == 0:
                label = family.replace("Defensin_beta","Defensin β")
                ax.text(-.712,.5,label,va="center",fontsize=11.3,weight="bold",transform=ax.transAxes,color=INK)
            for j, (pred, method, color) in enumerate(GROUPS):
                sample = groups[family,pred,method]
                y = 5-j
                if c == 0:
                    label = method.replace("SA generation", "SA").replace("SA retrieval","Retrieval")
                    ax.text(-.413,y,pred+"   "+label,transform=ax.get_yaxis_transform(),
                            va="center",fontsize=8.5,color=color)
                    ax.text(-.02,y,str(len(sample)),transform=ax.get_yaxis_transform(),
                            ha="right",va="center",fontsize=8.5,color=MUTED)
                x = arr(sample,field)
                vertical = y+rng.uniform(-.275,.275,len(x))
                ax.scatter(x,vertical,s=10,c=color,alpha=.47,lw=0)
                ax.vlines(np.median(x),y-.37,y+.37,color=INK,lw=1.6,zorder=3)
                if method == GEN:
                    chosen, = [float(r[field]) for r in sample if r["index"]==selection[family]]
                    ax.scatter(chosen,y,marker="D",s=29,color=HIGHLIGHT,ec=INK,lw=.55,zorder=4)
    fig.text(.036,.043,"Stored sequences were filtered by alignment columns. Bootstrap samples reuse stored sequences. AF2 denotes AlphaFold2.",
             color=MUTED,fontsize=10.5)
    fig.text(.036,.021,"Dashed lines mark 0.5 and 70 for orientation. Scores average the two RRM domains and the three zinc fingers within each prediction.",
             color=MUTED,fontsize=10.5)
    fig.savefig(OUT/"figure4.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
