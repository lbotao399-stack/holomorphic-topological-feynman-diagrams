import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

E = sorted({(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),
            (4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}) + [(3,4)]
V = {0:(-1.85,.92),1:(-1.05,3.67),2:(-2.04,2.88),3:(-1.15,2.08),
     4:(1.92,.88),5:(.89,3.25),6:(2.07,2.6),7:(3.28,3.52),
     8:(-3.30,1.77),9:(-2.92,3.60),10:(.60,.10),11:(1.20,-1.13)}
A = {0,1,2,3,8,9}
P = {"ink":"#14233b","dim":"#52657d","core":"#8a9aaf","blue":"#086a97","rust":"#b75b21",
     "purple":"#7551a1","old":"#b03562","green":"#16785c","bdr":"#d3dce9","pale":"#f3f7fc"}
assert len(E)+4-len(V)+1 == 10
plt.rcParams.update({"font.family":"DejaVu Sans","mathtext.fontset":"dejavusans",
                     "figure.facecolor":"white","savefig.facecolor":"white","text.color":P["ink"]})
f=plt.figure(figsize=(12.8,7.5))
f.text(.06,.94,"Eight unrestricted widths of the signed ten-loop graph",fontsize=23,weight="bold")
f.text(.06,.897,"Fixed physical source  \u2022  Exact graph incidence  \u2022  Other old widths prescribed",
       fontsize=11.8,color=P["dim"])
ax=f.add_axes([.06,.248,.56,.60])
ax.set(xlim=(-3.76,3.74),ylim=(-1.74,4.18),aspect="equal")
ax.axis("off")
ax.axvspan(-3.76,0,color="#f2f7fc",zorder=-3)
ax.axvspan(0,3.74,color="#f8fafc",zorder=-3)
ax.axvline(0,color="#c8d5e4",linestyle=(0,(4,5)),lw=1.05,zorder=-1)
ax.text(-3.60,3.96,"SIDE A",fontsize=9.1,weight="bold",color=P["dim"])
ax.text(.15,3.96,"SIDE B",fontsize=9.1,weight="bold",color=P["dim"])
def edge(i,j,color,lw=1.5,rad=0,zorder=1):
    q=FancyArrowPatch(V[i],V[j],arrowstyle="-",connectionstyle=f"arc3,rad={rad}",
                      color=color,lw=lw,zorder=zorder,shrinkA=9,shrinkB=9,capstyle="round")
    ax.add_patch(q)
rads={(0,4):-.034,(0,6):-.13,(1,7):-.14,(2,6):.03,(3,4):.05,(5,8):-.34,(4,9):.21,(1,9):.11}
for pair in E:
    a,b=pair
    if pair==(5,6): edge(a,b,P["purple"],3.15,.03,3)
    elif pair==(0,4): edge(a,b,P["green"],3.5,-.034,3)
    elif pair in {(0,8),(1,2),(2,3)}: edge(a,b,P["old"],3.2,0,3)
    else: edge(a,b,P["core"],rad=rads.get(pair,0))
for j in (10,11):
    edge(0,j,P["rust"],2.7,.08 if j==10 else -.055,3)
    edge(j,4,P["blue"],3.0,-.06 if j==10 else -.015,3)
labels=[(.05,1.06,r"$c$",P["green"]),(1.56,3.01,r"$w$",P["purple"]),
        (-.72,.37,r"$g_1$",P["rust"]),(-.72,-.12,r"$g_2$",P["rust"]),
        (1.40,.42,r"$t_1$",P["blue"]),(1.76,-.25,r"$t_2$",P["blue"])]
labels += [(-2.82,1.35,r"$x$",P["old"]),(-1.79,3.42,r"$y$",P["old"]),(-1.47,2.56,r"$z$",P["old"])]
for x,y,l,c in labels:
    ax.text(x,y,l,color=c,fontsize=13.1,weight="bold",zorder=4,
            bbox={"boxstyle":"round,pad=.09","ec":"none","fc":"#f8fafc"})
for i,(x,y) in V.items():
    c=P["blue"] if i>=10 else P["ink"] if i in (0,4) else P["dim"]
    ax.scatter(x,y,s=278 if i<10 else 323,facecolor="white",edgecolor=c,linewidth=1.3,zorder=5)
    ax.text(x,y,str(i),ha="center",va="center",color=c,weight="bold",size=9.4,zorder=6)

x=.653
f.patches.append(FancyBboxPatch((.638,.264),.318,.595,boxstyle="round,pad=.012,rounding_size=.018",
                                transform=f.transFigure,facecolor=P["pale"],edgecolor=P["bdr"],
                                linewidth=.9,zorder=-1))
f.text(x,.802,"Eight independent positive axes",fontsize=14.7,weight="bold")
f.text(x,.745,r"$c,\ g_1,\ t_1,\ g_2,\ t_2,\ x,\ y,\ z \in (0,\infty)$",fontsize=16.3)
f.text(x,.701,r"One fixed source: $\xi_0=1000,\ g_0=1$.",fontsize=10.7,color=P["dim"])
f.text(x,.644,"1. Five widths: exact Beta reduction",fontsize=11.4,weight="bold")
f.text(x,.598,"2. Two old widths: exact log/dilog",fontsize=11.4,weight="bold")
f.text(x,.554,r"3. Integrate $z$ on its full positive axis",fontsize=11.4,weight="bold")
f.text(x,.484,"Moving-cutoff kernel",fontsize=13.3,weight="bold")
f.text(x,.432,r"$w$ remains a variable.",fontsize=12.9,color=P["purple"])
f.text(x,.388,"Compact elliptic variation survives.",fontsize=11.1,color=P["purple"],weight="bold")
f.text(x,.312,"No fully definite graph constant is asserted.",fontsize=10.0,color=P["dim"])
legend=[Line2D([0],[0],color=P["rust"],lw=2.8,label="Crossing-leaf widths"),
        Line2D([0],[0],color=P["blue"],lw=3,label="Added internal widths"),
        Line2D([0],[0],color=P["green"],lw=3.4,label="Old return width"),
        Line2D([0],[0],color=P["old"],lw=3,label="Old integrated widths"),
        Line2D([0],[0],color=P["purple"],lw=3,label="Moving cutoff"),
        Line2D([0],[0],color=P["core"],lw=2,label="Held widths")]
f.legend(handles=legend,ncol=3,loc="lower left",bbox_to_anchor=(.056,.116),frameon=False,fontsize=10.3,columnspacing=2.4)
f.text(.06,.081,"No finite band, equality slice, or moving source is used here.",fontsize=10.8,weight="bold",color=P["dim"])
f.savefig("ht-ten-loop-eight-unrestricted-widths.png",dpi=170)
f.savefig("ht-ten-loop-eight-unrestricted-widths.svg",metadata={"Date":None})
