"""Plot archive averages against the subset of inputs left intact by alignment filtering."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

from backend_check import OUT
from references import read

INK = "#172d44"
MUTED = "#526879"
TEAL = "#00746f"
AMBER = "#b64b0c"


def main():
    rows = {(r["family"],r["predictor"],r["subset"]): r for r in read(OUT/"subgroups.csv")}
    counts = read(OUT/"filtering.csv")
    fig, axes = plt.subplots(1,2,figsize=(12.2,6.7))
    fig.subplots_adjust(left=.281, right=.976, bottom=.206, top=.726, wspace=.12)
    fig.text(.035,.932,"SA’s structural comparison depends on which training rows are included",
             color=INK,fontsize=16.4,weight="bold")
    fig.text(.035,.877,"Mean reference-domain TM-score of 50 stochastic attention (SA) predictions minus the control mean",
             color=MUTED,fontsize=11.6)
    symbols = [Line2D([], [], linestyle="", marker=m, markersize=8, markerfacecolor=c, markeredgecolor="white")
               for m,c in [("o",MUTED), ("D",TEAL), ("^",AMBER)]]
    fig.legend(symbols, ["All stored rows","Intact rows only","Intact rows of the same length as SA"],
               loc="upper left",bbox_to_anchor=(.026,.852),ncol=3,frameon=False,fontsize=10.9,
               labelcolor=INK,columnspacing=2.2,handletextpad=.25)
    fig.text(.035,.748,"Family",weight="bold",fontsize=10.5,color=INK)
    fig.text(.252,.748,"Rows per set",ha="right",weight="bold",fontsize=10.5,color=INK)
    for j, (ax,p) in enumerate(zip(axes,["ESMFold","AF2"])):
        ax.set_title("ESMFold" if j==0 else "AlphaFold2",pad=10,fontsize=11.8,weight="bold",color=INK)
        ax.set(xlim=(-.032,.145),ylim=(7.5,-.5),yticks=[],xticks=[-.02,0,.03,.06,.09,.12])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: "0" if x==0 else f"{x:+.2f}".replace("-","−")))
        ax.tick_params(length=0,colors=MUTED,labelsize=10,pad=6)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x",color="#d6e0e5",linewidth=.6)
        ax.axvline(0,color="#8193a1",linewidth=1.1)
        for i,r in enumerate(counts):
            f = r["family"]
            if i%2==0:
                ax.axhspan(i-.5,i+.5,facecolor="#f2f6f8",zorder=-1)
            if j==0:
                y=.726-(i+.5)*.520/8
                fig.text(.035,y,f.replace("Defensin_beta","Defensin β"),va="center",color=INK,fontsize=10.9)
                label=" / ".join(r[k] for k in ("stored","intact","intact_equal_length"))
                fig.text(.252,y,label,va="center",ha="right",color=MUTED,fontsize=10.6)
            for k,offset,marker,color in [("all",-.21,"o",MUTED),("intact",0,"D",TEAL),
                                          ("intact_equal_length",.21,"^",AMBER)]:
                value = rows[f,p,k]["delta_tm_ref"]
                if value:
                    ax.scatter(float(value),i+offset,s=55,marker=marker,color=color,edgecolor="white",lw=.65,zorder=2)
    fig.text(.035,.095,"Positive differences favor SA. Counts follow the legend. Missing symbols indicate an empty comparison set.",
             fontsize=10.5,color=INK)
    fig.text(.035,.05,"Filtering left 214 of 376 controls intact. Restricting the comparison changes which proteins contribute to the mean.",
             fontsize=10.5,color=MUTED)
    fig.savefig(OUT/"subgroups.png",dpi=160,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
