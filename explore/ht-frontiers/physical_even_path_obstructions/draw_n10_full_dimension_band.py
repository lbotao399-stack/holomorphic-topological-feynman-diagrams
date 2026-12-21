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
     "purple":"#7551a1","green":"#16785c","bdr":"#d3dce9","pale":"#f3f7fc"}
assert len(E)+4-len(V)+1 == 10
plt.rcParams.update({"font.family":"DejaVu Sans","mathtext.fontset":"dejavusans",
                     "figure.facecolor":"white","savefig.facecolor":"white","text.color":P["ink"]})
f=plt.figure(figsize=(12.8,7.5))
f.text(.06,.94,"Elliptic obstruction after integrating the whole width band",fontsize=23,weight="bold")
f.text(.06,.897,"Signed ten-loop example  \u2022  Fixed physical source  \u2022  Exact incidence, schematic layout",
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
    else: edge(a,b,P["core"],rad=rads.get(pair,0))
for j in (10,11):
    edge(0,j,P["rust"],2.7,.08 if j==10 else -.055,3)
    edge(j,4,P["blue"],3.0,-.06 if j==10 else -.015,3)
labels=[(.05,1.06,r"$c$",P["green"]),(1.56,3.01,r"$w$",P["purple"]),
        (-.72,.37,r"$g_1$",P["rust"]),(-.72,-.12,r"$g_2$",P["rust"]),
        (1.40,.42,r"$t_1$",P["blue"]),(1.76,-.25,r"$t_2$",P["blue"])]
for x,y,l,c in labels:
    ax.text(x,y,l,color=c,fontsize=13.1,weight="bold",zorder=4,
            bbox={"boxstyle":"round,pad=.09","ec":"none","fc":"#f8fafc"})
for i,(x,y) in V.items():
    c=P["blue"] if i>=10 else P["ink"] if i in (0,4) else P["dim"]
    ax.scatter(x,y,s=278 if i<10 else 323,facecolor="white",edgecolor=c,linewidth=1.3,zorder=5)
    ax.text(x,y,str(i),ha="center",va="center",color=c,weight="bold",size=9.4,zorder=6)
x=.653
f.patches.append(FancyBboxPatch((.638,.272),.318,.584,boxstyle="round,pad=.012,rounding_size=.018",
                                transform=f.transFigure,facecolor=P["pale"],edgecolor=P["bdr"],
                                linewidth=.9,zorder=-1))
f.text(x,.799,"Width band, not a fixed slice",fontsize=14.7,weight="bold")
f.text(x,.740,r"$\Xi=c^{-1}-s(g/g_0-1)\in\mathcal{B}$",fontsize=21,color=P["green"])
f.text(x,.693,r"$s=\sum_i(g_i+t_i)^{-1},\quad g=s^{-1}\sum_i g_i/(g_i+t_i)$",fontsize=10.4,color=P["dim"])
f.text(x,.647,"All five width coordinates are integrated.",fontsize=10.3,color=P["dim"])
f.text(x,.604,"The physical source ξ₀ remains fixed.",fontsize=10.3,weight="bold")
f.text(x,.544,"Reduced moving-cutoff amplitude",fontsize=13.0,weight="bold")
f.text(x,.474,r"$\propto\int_{\mathcal{B}}\!\int_0^2 b\,\min(v,2-v)\,\mathcal{K}^{\xi_0-\Xi}_{b}(w)\,dv\,d\Xi$",fontsize=13.7)
f.text(x,.423,r"$v=gs,\quad b=(\Xi+v/g_0)^{-1}$",fontsize=12.7)
f.text(x,.371,r"$\xi_0=1000,\ g_0=1$; $\mathcal{B}$: 11 rational bands.",fontsize=10.5,color=P["dim"])
f.text(x,.314,"A nonzero elliptic obstruction remains.",fontsize=11.0,color=P["purple"],weight="bold")
legend=[Line2D([0],[0],color=P["rust"],lw=2.8,label="Crossing-leaf widths"),
        Line2D([0],[0],color=P["blue"],lw=3,label="Added internal widths"),
        Line2D([0],[0],color=P["green"],lw=3.4,label="Old return width"),
        Line2D([0],[0],color=P["purple"],lw=3,label="Remaining moving cutoff")]
f.legend(handles=legend,ncol=4,loc="lower left",bbox_to_anchor=(.056,.154),frameon=False,fontsize=10.3,columnspacing=1.5)
f.text(.06,.116,r"$\mathcal{K}^{\xi_0-\Xi}_{b}(w)$ is the full signed active kernel; the omitted factor is independent of $w$.",
       fontsize=9.9,color=P["dim"])
f.text(.06,.074,"The domain is full-dimensional but not the unrestricted positive orthant; the final cutoff remains moving.",
       fontsize=10,weight="bold",color=P["dim"])
f.savefig("ht-full-dimensional-fixed-source-band.png",dpi=170)
f.savefig("ht-full-dimensional-fixed-source-band.svg",metadata={"Date":None})
