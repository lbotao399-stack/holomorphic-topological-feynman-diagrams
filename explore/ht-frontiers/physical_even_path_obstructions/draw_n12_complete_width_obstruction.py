from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

C = {"dark":"#15243b","muted":"#52657d","core":"#8a9aaf","blue":"#086d9a","orange":"#bf611e","purple":"#764fa2","line":"#d3dce9","pale":"#f3f7fc"}
E = sorted({(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)})+[(3,4)]
V = {0:(-1.85,.92),1:(-1.05,3.67),2:(-2.04,2.88),3:(-1.15,2.08),4:(1.92,.88),5:(.89,3.25),6:(2.07,2.6),7:(3.28,3.52),8:(-3.30,1.77),9:(-2.92,3.60)}
V.update({10:(.48,.17),11:(.83,-.47),12:(1.18,-1.08),13:(1.53,-1.67)})
A={0,1,2,3,8,9}
for n in (2,4):
    full = E+[(v,j) for j in range(10,10+n) for v in (0,4)]
    assert len(full) - (10+n) + 1 == 8+n and len(set(full))==len(full)

plt.rcParams.update({"font.family":"DejaVu Sans","mathtext.fontset":"dejavusans","figure.facecolor":"white","savefig.facecolor":"white","axes.facecolor":"white","text.color":C["dark"]})
f=plt.figure(figsize=(12.8,7.5))
f.text(.06,.94,"Elliptic obstruction after four complete width integrals",fontsize=25,weight="bold")
f.text(.06,.899,"A signed 12-loop holomorphic/topological graph  •  Schematic drawing, exact incidence",fontsize=12.1,color=C["muted"])
ax=f.add_axes([.06,.25,.57,.61]);ax.set_xlim(-3.75,3.72);ax.set_ylim(-2.08,4.13);ax.set_aspect("equal");ax.axis("off")
ax.axvspan(-3.75,0,color="#f2f7fc",zorder=-3);ax.axvspan(0,3.72,color="#f8fafc",zorder=-3)
ax.axvline(0,color="#c8d5e4",linestyle=(0,(4,5)),lw=1.05,zorder=-1)
ax.text(-3.59,3.96,"SIDE A",fontsize=9.1,weight="bold",color=C["muted"])
ax.text(.15,3.96,"SIDE B",fontsize=9.1,weight="bold",color=C["muted"])
def edge(i,j,color,lw=1.5,rad=0,ls="-",zorder=1):
    p=FancyArrowPatch(V[i],V[j],arrowstyle="-",connectionstyle=f"arc3,rad={rad}",color=color,lw=lw,linestyle=ls,zorder=zorder,shrinkA=9,shrinkB=9,capstyle="round")
    ax.add_patch(p)
rads={(0,4):-.05,(0,6):-.13,(1,7):-.14,(2,6):.03,(3,4):.05,(5,8):-.34,(4,9):.21,(1,9):.11}
for e in E:
    if e==(5,6):
        edge(*e,C["purple"],3.15,rad=.03,zorder=2)
    else:
        edge(*e,C["core"],rad=rads.get(e,0))
ax.text(1.56,3.03,r"$w$",color=C["purple"],size=16,weight="bold",bbox={"boxstyle":"round,pad=.08","ec":"none","fc":"#f8fafc"})
for j in range(10,14):
    edge(0,j,C["orange"],2,rad=.08-.055*(j-10),ls=(0,(4,3)),zorder=3)
    edge(j,4,C["blue"],2.6,rad=-.06+.023*(j-10),zorder=3)
for i,(x,y) in V.items():
    accent=C["blue"] if i>=10 else (C["dark"] if i in (0,4) else C["muted"])
    ax.scatter([x],[y],s=288 if i<10 else 325,facecolor="white",edgecolor=accent,linewidth=1.35,zorder=5)
    ax.text(x,y,str(i),ha="center",va="center",color=accent,weight="bold",fontsize=9.2,zorder=6)

left=.66
f.patches.append(FancyBboxPatch((.638,.275),.311,.575,boxstyle="round,pad=0.012,rounding_size=.018",transform=f.transFigure,facecolor=C["pale"],edgecolor=C["line"],linewidth=.9,zorder=-1))
f.text(left,.80,"Exact change of variables",fontsize=15.5,weight="bold")
f.text(left,.748,r"$0<t_i<\infty,\quad s=\sum_{i=1}^4(1+t_i)^{-1}$",fontsize=14)
f.text(left,.696,r"$\int_0^4 M_4(s)\,\mathcal{K}_s(w)\,ds$",fontsize=19)
f.text(left,.639,"The split integral is complete for 0 < s < 1:",fontsize=10.6,color=C["muted"])
f.text(left,.588,r"$M_4(s)=\frac{\pi^2}{1920}s^5$",fontsize=16)
f.text(left,.529,"Truncated split for 1 < s < 4:",fontsize=10.8,color=C["muted"])
f.text(left,.494,"no contribution to either secondary jump.",fontsize=11.1,weight="bold")
f.text(left,.416,"Difference of jumps",fontsize=12.3,weight="bold")
f.text(left,.375,"A nonzero compact elliptic period",fontsize=12.2,color=C["purple"],weight="bold")
f.text(left,.326,"The other exterior widths stay fixed.",fontsize=10.0,color=C["muted"])

h=[Line2D([0],[0],color=C["blue"],lw=3,label=r"Integrated internal widths $t_1,\ldots,t_4$"),
   Line2D([0],[0],color=C["orange"],lw=2.3,ls=(0,(4,3)),label="Held crossing leaves (unit width)"),
   Line2D([0],[0],color=C["purple"],lw=3,label="Moving cutoff edge")]
f.legend(handles=h,ncol=3,loc="lower left",bbox_to_anchor=(.056,.158),frameon=False,fontsize=10.4,columnspacing=1.65)
f.text(.06,.122,"Gray: the remaining core.  The ordinal vertex labels are the certified incidence labels.",fontsize=9.8,color=C["muted"])
f.text(.06,.084,r"$\mathcal{K}_s(w)$ = signed active kernel after the exact Schur reduction; $M_4$ = split measure.",fontsize=9.8,color=C["muted"])
f.text(.06,.045,"The theorem concerns the moving-cutoff function, not a fully integrated graph constant.",fontsize=10.0,weight="bold",color=C["muted"])
f.savefig("ht-four-full-widths-elliptic-obstruction.png",dpi=170)
f.savefig("ht-four-full-widths-elliptic-obstruction.svg",metadata={"Date":None})
