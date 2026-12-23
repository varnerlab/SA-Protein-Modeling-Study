"""Show the two planned metrics for each family before and after matching."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import numpy as np

from census import OUT, read

INK="#152e46"
MUTED="#4c6377"
COLORS={"20-50":"#00796e","51-100":"#c0531e"}


def main():
    rows=[r for r in read(OUT/"paired.csv") if r["panel"]=="primary"]
    fig,axes=plt.subplots(1,2,figsize=(12.7,7.2),sharey=True)
    fig.subplots_adjust(left=.094,right=.97,top=.715,bottom=.234,wspace=.09)
    fig.text(.043,.93,"SA outputs are closer to held-out domains but less diverse as a set",
             fontsize=18.8,weight="bold",color=INK)
    fig.text(.043,.876,"Each point is one Pfam family. Both axes show stochastic attention (SA) minus consensus with noise, in percentage points (pp).",
             fontsize=11.1,color=MUTED)
    keys=[Line2D([],[],marker=m,ms=8,markerfacecolor=c,markeredgecolor="white",ls="",
                 label=band.replace("-","–")+" seed rows") for (band,c),m in zip(COLORS.items(),("o","^"))]
    fig.legend(handles=keys,frameon=False,loc="upper left",bbox_to_anchor=(.031,.859),ncol=2,
               labelcolor=INK,fontsize=11,handletextpad=.35,columnspacing=1.6)
    for j,(ax,v) in enumerate(zip(axes,("full","matched"))):
        subset=[r for r in rows if r["view"]==v]
        x=np.array([-float(r["error_advantage"]) for r in subset])
        y=np.array([float(r["output_to_test"]) for r in subset])
        ax.set_title(("All outputs" if not j else "Matched on similarity to training rows")+f"   ·   {len(subset)} families",
                     loc="left",weight="bold",color=INK,fontsize=11.6,pad=12)
        ax.set_xlim(0,22.5)
        ax.set_ylim(-2,11.75)
        ax.set_xticks(np.arange(0,21,4))
        ax.set_yticks(np.arange(-2,12,2))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_: ("0" if v==0 else f"{v:+.0f}").replace("-","−")))
        ax.set_axisbelow(True)
        ax.grid(color="#d9e2e8",lw=.7)
        ax.axhline(0,lw=1.25,color="#617786")
        ax.axhspan(-2,0,facecolor="#f0f4f7",zorder=-1)
        ax.tick_params(length=0,pad=5,labelsize=10.4,colors=MUTED)
        ax.spines[:].set_visible(False)
        for (band,color),marker in zip(COLORS.items(),("o","^")):
            use=np.array([r["depth_band"]==band for r in subset])
            ax.scatter(x[use],y[use],s=43 if marker=="o" else 54,marker=marker,
                       color=color,alpha=.80,edgecolor="white",linewidth=.65,zorder=3)
        ax.text(.035,.92,"Median differences",transform=ax.transAxes,color=MUTED,fontsize=10.2)
        ax.text(.035,.846,f"Diversity error  +{np.median(x):.2f}     Identity  +{np.median(y):.2f}",
                transform=ax.transAxes,color=INK,weight="bold",fontsize=10.5,
                bbox=dict(facecolor="white",edgecolor="none",pad=1.5))
    axes[0].set_ylabel("Difference in nearest held-out identity (pp)",color=INK,labelpad=10,fontsize=11)
    fig.text(.53,.153,"Difference in diversity error (percentage points)",ha="center",fontsize=11.5,color=INK)
    fig.text(.043,.086,"Farther right means consensus with noise better reproduces the distribution of pairwise identities among held-out domains.",
             color=INK,fontsize=10.8)
    fig.text(.043,.046,"Above zero means SA outputs are closer to their nearest held-out domain on average. Matching limits the training identity gap to 2 pp.",
             color=MUTED,fontsize=10.5)
    fig.savefig(OUT/"tradeoff.png",dpi=180,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
