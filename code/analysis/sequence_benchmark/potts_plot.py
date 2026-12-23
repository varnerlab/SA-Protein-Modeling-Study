"""Display family-level diversity and proximity alongside separately measured running times."""

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
from census import read, check
from plot import INK, MUTED
from potts import REPORT

BANDS=(("short","25–80","#39728e","o"),("medium",">80–160","#c15a29","^"),
       ("long",">160–350","#007463","s"))


def main():
    scores={r["pfam"]:r for r in read(REPORT/"family_scores.csv")
            if r["panel"]=="primary" and r["method"]=="potts" and r["view"]=="full"}
    paired=[r for r in read(REPORT/"paired.csv") if r["panel"]=="primary" and r["view"]=="full"]
    speed=sorted(read(REPORT/"speed.csv"),key=lambda r:(r["depth_band"],int(r["width"])))
    check(len(scores)==len(paired)==120 and len(speed)==6,"plot denominators")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(13.4,7.25),gridspec_kw={"width_ratios":[1.1,1]})
    fig.subplots_adjust(left=.084,right=.95,top=.716,bottom=.25,wspace=.36)
    fig.text(.04,.925,"Potts matched natural diversity better in 97 of 120 families",
             color=INK,weight="bold",fontsize=18.6)
    fig.text(.04,.866,"Stochastic attention (SA) and Potts on the same held-out partitions. Points at left represent families. Times at right cover 150 outputs.",
             color=MUTED,fontsize=11.1)
    for a in (ax,bx):
        a.spines[:].set_visible(False)
        a.set_axisbelow(True)
        a.tick_params(length=0,pad=6,colors=MUTED,labelsize=10.3)
    ax.set_title("Diversity error across 120 families",loc="left",color=INK,weight="bold",fontsize=12.5,pad=33)
    ax.set_xlim(-4,105)
    ax.set_ylim(-23,46)
    ax.set_yticks(range(-20,41,10))
    ax.grid(lw=.7,color="#dbe3e8")
    ax.axhline(0,c="#5d7183",lw=1.2)
    ax.axhspan(-23,0,zorder=-1,color="#f3f6f8")
    for band,name,col,marker in BANDS:
        data=[r for r in paired if r["length_band"]==band]
        x=[100*float(scores[r["pfam"]]["over90"]) for r in data]
        ax.scatter(x,[float(r["error"]) for r in data],s=43,alpha=.78,edgecolor="white",
                   lw=.65,color=col,marker=marker,label=name)
    ax.legend(title="Median domain length in residues",loc="upper left",bbox_to_anchor=(-.02,1.06),
              ncol=3,frameon=True,edgecolor="none",framealpha=1,fontsize=9.6,title_fontsize=9.9,labelcolor=INK,
              handletextpad=.2,columnspacing=1,borderpad=.4,alignment="left")
    ax.set_ylabel("Diversity error, SA minus Potts (points)",color=INK,fontsize=10.8,labelpad=9)
    ax.set_xlabel("Potts outputs above 90% training identity (%)",color=INK,fontsize=10.7,labelpad=9)
    ax.text(2,27,"Lower error for Potts",color=MUTED,fontsize=10)
    ax.text(57,-17,"Lower error for SA",color=MUTED,fontsize=10)
    bx.set_title("Serial timing on six selected folds",loc="left",color=INK,weight="bold",fontsize=12.5,pad=33)
    bx.set_xscale("log")
    bx.set_xlim(.045,11)
    ticks=[.05,.1,.2,.5,1,2,5,10]
    bx.set_xticks(ticks,[str(t) for t in ticks])
    bx.xaxis.set_minor_locator(NullLocator())
    bx.set_ylim(-.65,5.95)
    bx.grid(axis="x",color="#dbe3e8",lw=.7)
    bx.axhline(2.5,c="#dbe3e8",lw=.9)
    bx.set_xlabel("Seconds per fit and 150 outputs (log scale)",color=INK,fontsize=10.7,labelpad=9)
    styles=(("SA","#205377","o"),("potts","#af481d","D"))
    bx.legend(handles=[Line2D([],[],color=col,marker=mark,ls="",ms=7,label=key.replace("potts","Potts"))
                       for key,col,mark in styles],frameon=False,ncol=2,loc="upper left",bbox_to_anchor=(-.04,1.09),
              handletextpad=.15,columnspacing=1,labelcolor=INK,fontsize=10.3)
    bx.text(1.01,1.02,"Ratio",ha="left",color=MUTED,fontsize=9.7,transform=bx.transAxes)
    labels=[]
    for y,r in zip(range(5,-1,-1),speed):
        labels.append(r["n"]+" × "+r["width"])
        x=[float(r[key+"_total_s"]) for key,_,_ in styles]
        check(.045<min(x) and max(x)<11,"time outside plot")
        bx.plot(x,[y,y],c="#9dafbb",lw=2.1)
        for v,(_,col,mark) in zip(x,styles):
            bx.scatter(v,y,s=66,marker=mark,color=col,edgecolor="white",lw=.75,zorder=3)
        bx.text(1.012,y,f'{float(r["potts_over_SA"]):.1f}×',ha="left",va="center",
                color=INK,weight="bold",fontsize=10.4,transform=bx.get_yaxis_transform())
    bx.set_yticks(range(5,-1,-1),labels)
    fig.text(.04,.108,"Length groups contain 40 families each. Training identity uses the nearest retained row at 80% or greater overlap.",
             color=INK,fontsize=10.5)
    fig.text(.04,.062,"Timing rows give training rows × columns. Ratios divide median Potts time by median SA time over three repetitions on an Apple M3 Ultra.",
             color=MUTED,fontsize=10.3)
    fig.savefig(REPORT/"comparison.png",dpi=180,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
