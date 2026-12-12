"""Static scientific figures. CSV values are left unchanged, including numerical noise."""
import csv
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
import numpy as np
from run import GRID, LIMITS, OUT
from hierarchy import arithmetic


def read(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


def levels():
    grid=read("grid.csv")
    palette=LinearSegmentedColormap.from_list("lower",["#f2f4f3","#96c8c0","#348c87","#125763","#172b46"])
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,
                         "axes.spines.top":False,"axes.spines.right":False})
    fig=plt.figure(figsize=(11.5,8.0),layout="constrained")
    gs=fig.add_gridspec(4,2,height_ratios=[1,1,1,1.9],width_ratios=[1,1])
    axes=[]
    for row,q in enumerate(LIMITS):
        ax=fig.add_subplot(gs[row,:]); axes.append(ax)
        vals=np.zeros((8,len(GRID)))
        for r in grid:
            if r["target"]=="gold" and int(r["Q"])==q:
                vals[int(r["k"])-1,GRID.index(int(r["N"]))]=float(r["ratio"])
        im=ax.imshow(vals,aspect="auto",cmap=palette,norm=Normalize(0,.56),interpolation="nearest")
        ax.set_yticks(range(8),[f"C{k}" for k in range(1,9)],fontsize=8)
        ax.set_ylabel(f"Q = {q}",fontweight="bold")
        ax.axvline(50.5,color="#888",lw=.8,ls="--")
        ticks=[0,5,10,15,20,25,30,35,40,45,50,53,56,59,61]
        ax.set_xticks(ticks,[str(GRID[t]) for t in ticks] if row==2 else [],fontsize=8)
        ax.tick_params(length=0)
        if row==0: ax.set_title("Goldbach   |   LP minimum / Hardy–Littlewood scale",loc="left",weight="bold")
    axes[-1].set_xlabel("Target N  (equal spacing per tested target)")
    fig.colorbar(im,ax=axes,location="right",shrink=.9,pad=.015,ticks=[0,.1,.2,.3,.4,.5])
    ax=fig.add_subplot(gs[3,0])
    sd=read("sdp.csv")
    for N,color in ((54,"#e19849"),(60,"#157c7b"),(72,"#53669e"),(98,"#666666")):
        rr=[r for r in sd if int(r["N"])==N and r["Q"]=="12" and r["target"]=="gold" and r["support"]=="pp"]
        ax.plot([int(r["k"]) for r in rr],[float(r["ratio"]) for r in rr],
                "o-",ms=3,lw=1.5,color=color,label=f"N = {N}")
    ax.set_xticks(range(1,9)); ax.set_xlabel("Cumulative stage k")
    ax.set_ylabel("SDP minimum / HL"); ax.set_title("Full SDP  ·  Q = 12",loc="left",weight="bold")
    ax.legend(frameon=False,fontsize=8,ncol=2); ax.grid(axis="y",alpha=.22)
    ax=fig.add_subplot(gs[3,1])
    big=read("large.csv")
    for target,marker,c in (("gold","o","#157c7b"),("twins","x","#8b5260")):
        rows=[r for r in big if r["target"]==target and r["status"]=="feasible"]
        ax.scatter([int(r["N"]) for r in rows],[float(r["ratio"]) for r in rows],
                   marker=marker,color=c,facecolors="none" if marker=="o" else c,
                   s=56 if marker=="o" else 23,label=target.capitalize(),zorder=3)
    actual=[r for r in big if r["target"]=="gold"]
    ax.scatter([int(r["N"]) for r in actual],[float(r["true_value"])/float(r["HL"]) for r in actual],
               marker="s",s=19,color="#7b8390",label="True Λ, Goldbach")
    ax.set_xscale("log");ax.set_ylim(-.08,1.3);ax.set_yticks([0,.5,1.0])
    ax.grid(axis="y",alpha=.22);ax.legend(frameon=False,fontsize=8)
    ax.set_xlabel("Target N  (log scale)");ax.set_ylabel("Objective / HL")
    ax.set_title("Rank-one witnesses  ·  C8, Q = 12",loc="left",weight="bold")
    fig.savefig(OUT/"levels.png",dpi=180)
    plt.close(fig)


def witness():
    data=json.loads((OUT/"certificate-98-C8.json").read_text())
    N=data["N"];X=N-1
    spf,base,_,_,_,true=arithmetic(X)
    w=np.zeros(N)
    for n,v in data["weight_numerators"].items():
        w[int(n)]=v/data["denominator"]
    left=np.arange(1,N//2+1); right=N-left
    keep=(base[left]>0)|(base[right]>0)
    left,right=left[keep],right[keep]
    x=np.arange(len(left))
    fig,(ax,bx)=plt.subplots(2,1,figsize=(10,5.5),layout="constrained",height_ratios=[1.35,1])
    ax.bar(x-.19,w[left],.38,color="#157c7b",label="w(n)")
    ax.bar(x+.19,w[right],.38,color="#ba7750",label="w(98 − n)")
    ax.scatter(x-.19,true[left],marker="_",s=55,color="#273956")
    ax.scatter(x+.19,true[right],marker="_",s=55,color="#273956")
    ax.set_xticks(x[::2],left[::2]); ax.set_xlabel("Smaller endpoint n  (prime-power orbits)")
    ax.set_ylabel("Weight"); ax.set_title("N = 98  ·  opposite endpoints never carry simultaneous mass",loc="left",weight="bold")
    h,lab=ax.get_legend_handles_labels()
    ax.legend(h+[Line2D([],[],marker="_",color="#273956",ls="none")],lab+["True Λ"],frameon=False,ncol=3,fontsize=8)
    rr=np.array([w[i]*((np.log(N-i))-sum(w[d] for d in range(1,N-i+1) if (N-i)%d==0))
                 for i in range(1,N)])
    ns=np.arange(1,N)
    bx.bar(ns,rr,width=.85,color=np.where(rr>=0,"#157c7b","#ba7750"))
    bx.axvline(X//2+.5,lw=.9,ls="--",color="#666"); bx.axhline(0,lw=.7,color="#444")
    bx.set_xlabel("Outer index n"); bx.set_ylabel("Divisor residual")
    bx.set_title("C6  ·  signed residuals sum to zero in each half",loc="left",weight="bold")
    fig.savefig(OUT/"witness-98.png",dpi=180); plt.close(fig)


def modulus_check():
    grid=read("grid.csv")
    old={int(r["N"]):float(r["witness_C2_max_fraction"])
         for r in read("growing-q-witness.csv") if r["target"]=="gold"}
    trained=[r for r in read("refit-q.csv") if r["target"]=="gold"]
    fig,(a,b)=plt.subplots(1,2,figsize=(10,3.8),layout="constrained")
    for q,c,mark in ((2,"#8a6e57","o"),(6,"#657a9d","+"),(12,"#157c7b","s")):
        rr=[r for r in grid if r["target"]=="gold" and r["N"]=="840" and int(r["Q"])==q
            and int(r["k"])>=4]
        a.plot([int(r["k"]) for r in rr],[float(r["ratio"]) for r in rr],color=c,
               marker=mark,lw=1.5,ls="--" if q==2 else "-",label=f"Q = {q}")
    a.set_title("First positive LP stage  ·  N = 840",loc="left",weight="bold")
    a.set_xticks(range(4,9));a.set_xlabel("Cumulative stage k");a.set_ylabel("LP minimum / HL")
    a.legend(frameon=False,fontsize=8)
    ns=[int(r["N"]) for r in trained]
    i=np.arange(len(ns))
    b.bar(i-.18,[old[n] for n in ns],.36,color="#b38361",label="Weight fitted at Q = 12")
    b.bar(i+.18,[float(r["new_C2_max_fraction"]) for r in trained],.36,color="#237e7b",label="Refitted weight")
    b.axhline(1,lw=1,ls="--",color="#304050")
    b.set_xticks(i,[f"{n:,}" for n in ns],fontsize=8,rotation=16)
    b.set_xlabel("Goldbach target N");b.set_ylabel("Largest C2 use / allowed budget")
    b.set_title("Stronger residue tests  ·  Q = 63 or 127",loc="left",weight="bold")
    b.legend(frameon=False,fontsize=8)
    for ax in (a,b):
        ax.spines["top"].set_visible(False);ax.spines["right"].set_visible(False)
    fig.savefig(OUT/"q-stress.png",dpi=180);plt.close(fig)


if __name__=="__main__":
    levels()
    witness()
    modulus_check()
