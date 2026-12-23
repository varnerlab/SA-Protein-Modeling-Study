"""Show how query direction and training matching affect the comparison with the tree."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

from additional import REPORT
from census import read
from plot import INK, MUTED

BLUE="#165d8b"
ORANGE="#af4719"


def signed(x):
    return f"{x:+.2f}".replace("-","−")


def main():
    table={(r["view"],r["panel"],r["endpoint"]):r for r in read(REPORT/"contrasts.csv") if r["control"]=="tree"}
    fig,axes=plt.subplots(1,2,figsize=(13,6.65))
    fig.subplots_adjust(left=.13,right=.97,top=.697,bottom=.24,wspace=.355)
    fig.text(.039,.919,"Starting from held-out domains narrows the gap",fontsize=20,weight="bold",color=INK)
    fig.text(.039,.863,"Median difference in nearest identity, stochastic attention (SA) minus the dependence tree. Positive values favor SA.",
             color=MUTED,fontsize=11.6)
    keys=[Line2D([],[],marker=marker,ms=8,color=color,lw=2,label=label)
          for marker,color,label in (("o",BLUE,"Each output finds its nearest held-out domain"),
                                     ("D",ORANGE,"Each held-out domain finds its nearest output"))]
    fig.legend(handles=keys,ncol=2,frameon=False,loc="upper left",bbox_to_anchor=(.029,.843),
               handlelength=2.4,columnspacing=3.3,labelcolor=INK,fontsize=11.1)
    for ax,mode,title in zip(axes,("full","matched"),("All outputs","Matched on nearest training identity")):
        ax.set_title(title,loc="left",color=INK,fontsize=12.7,weight="bold",pad=11)
        ax.set_xlim(-2.45,11.5)
        ax.set_ylim(-.48,2.48)
        ax.set_xticks(range(-2,11,2))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f"{x:+.0f}".replace("-","−") if x else "0"))
        ax.set_axisbelow(True)
        ax.grid(axis="x",color="#d9e2e8",lw=.65)
        ax.axvline(0,c="#6b8291",lw=1.35)
        for y in (.5,1.5):
            ax.axhline(y,color="#d9e2e8",lw=.65)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=7,labelsize=10.4,colors=MUTED)
        labels=[]
        for y,group,label in ((2,"primary","Both bands"),(1,"20-50","20–50 rows"),(0,"51-100","51–100 rows")):
            for key,off,marker,color in (("test_nn",.17,"o",BLUE),("reverse",-.17,"D",ORANGE)):
                row=table[mode,group,key]
                mid,lo,hi=[float(row[k]) for k in ("median","lower","upper")]
                ax.plot([lo,hi],[y+off,y+off],lw=3,c=color,solid_capstyle="round")
                ax.plot(mid,y+off,marker=marker,ms=8,mec="white",mew=.85,color=color)
                ax.text(hi+.24,y+off,signed(mid),va="center",color=color,fontsize=10.4,weight="bold")
            labels.append(label+"\n"+row["n"]+" families")
        ax.set_yticks([2,1,0],labels)
    fig.text(.55,.145,"Difference in identity (percentage points)",fontsize=11.7,color=INK,ha="center")
    fig.text(.039,.079,"Bars show 95% family bootstrap intervals. The bands refer to the number of rows in the original curated seed alignment.",
             fontsize=10.7,color=INK)
    fig.text(.039,.036,"Matching kept pairs within two points of each other in nearest training identity. Only 91 of 120 families qualified.",
             fontsize=10.7,color=MUTED)
    fig.savefig(REPORT/"direction.png",dpi=180,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
