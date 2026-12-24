from pathlib import Path
from fractions import Fraction as F
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import patheffects as pe
from matplotlib.ticker import FixedLocator, FixedFormatter
plt.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'cm','axes.spines.top':False,'axes.spines.right':False})
ink='#142c3b'; gray='#b8c5ce'; muted='#546675'; blue='#135e8a'; orange='#a24b19'; teal='#096e67'
fig=plt.figure(figsize=(14.0,8.75),facecolor='white')
fig.text(.05,.95,'Three sourced HT graphs: full retained-width integrals',fontsize=25,weight='bold',color=ink,va='top')
fig.text(.05,.895,'Exact positive-source phases at ten, twelve and fourteen loops',fontsize=13,color=muted,va='top')
a=fig.add_axes([.053,.277,.42,.56]);b=fig.add_axes([.54,.39,.409,.407])
a.set_title('A   Fourteen-loop graph and its integrated widths',loc='left',fontsize=12.5,weight='bold',color=ink,pad=12)
xy={0:(0,0),4:(5.4,0),1:(.55,3.25),2:(2,3.86),3:(3.48,3.45),5:(5.05,3.12),6:(4.52,1.65),7:(6.15,1.72),8:(.72,1.75),9:(2.71,1.37)}
for i in range(1,7):xy[9+i]=(2.7,-.68*i)
old=[(0,4),(0,6),(0,8),(1,2),(1,5),(1,7),(1,9),(2,3),(2,6),(3,5),(4,7),(4,9),(5,6),(5,8),(6,7),(8,9),(3,4)]
colored={(0,8):('$X$',.10,.89),(1,2):('$Y$',1.19,3.78),(2,3):('$Z$',2.78,3.89),(5,6):('$W$',5.02,2.42)}
def edge(i,j,c,lw,z):
 xs,ys=zip(xy[i],xy[j]);a.plot(xs,ys,color=c,lw=lw,zorder=z,solid_capstyle='round')
def label(s,x,y,c,fs=12):
 a.text(x,y,s,color=c,fontsize=fs,ha='center',va='center',path_effects=[pe.withStroke(linewidth=2.8,foreground='white')],zorder=8)
for i,j in old:
 if (i,j) not in colored and (i,j)!=(0,4):edge(i,j,gray,1.1,1)
for (i,j),(l,x,y) in colored.items():edge(i,j,blue,2.15,3);label(l,x,y,blue,13)
edge(0,4,orange,2.15,4);label('$c$',2.7,.22,orange,13)
for i in range(1,7):
 k=i+9;edge(0,k,orange,1.85,4);edge(k,4,orange,1.85,4)
 y=xy[k][1]*.74
 label(r'$g_%d$'%i,2.0,y,orange,10);label(r'$t_%d$'%i,3.4,y,orange,10)
for n,(x,y) in xy.items():
 a.scatter([x],[y],s=38,facecolors='white',edgecolors=ink,linewidth=1.1,zorder=9)
 dx,dy=((.23,-.02) if n>=10 else {0:(-.22,.0),4:(.22,.0)}.get(n,(0,.16)))
 a.text(x+dx,y+dy,str(n) if n<10 else '$k_%d$'%(n-9),color=ink,ha='center',va='center',fontsize=7.8,zorder=10)
a.set(xlim=(-.46,6.45),ylim=(-4.3,4.31),aspect='equal');a.axis('off')
a.text(.003,-.085,'4 old widths',color=blue,weight='bold',transform=a.transAxes,fontsize=9)
a.text(.29,-.085,'Return + 6 path pairs',color=orange,weight='bold',transform=a.transAxes,fontsize=9)
a.text(.80,-.085,'Held widths',color=muted,weight='bold',transform=a.transAxes,fontsize=9)
b.set_title(r'B   Count of positive source zeros',loc='left',fontsize=12.5,weight='bold',color=ink,pad=14)
b.set_xscale('log');b.set_xlim(.041,3800);b.set_ylim(-.54,2.73)
b.set_yticks([2,1,0]);b.set_yticklabels(['10 loops','12 loops','14 loops'],color=ink,fontsize=10.3)
b.xaxis.set_major_locator(FixedLocator([.05,.1,1,10,100,1000]));b.xaxis.set_major_formatter(FixedFormatter(['0.05','0.1','1','10','100','1,000']))
b.tick_params(axis='x',labelsize=9,colors=ink);b.tick_params(axis='y',length=0,pad=7)
b.set_xlabel('Positive gauge width $g_0$ (log scale)',color=ink,fontsize=10.4)
b.spines['left'].set_visible(False);b.spines['bottom'].set_color(gray)
r=(float(1/F('6.91817')),float(1/F('6.59954')));s=(float(1/F('.00231803')),float(1/F('.00231445')))
bounds=[((20/231,10/109),(872.05,873.82)),((5/41,10/77),(50000/99,25000/49)),(r,s)]
colors=['#dde8ee','#acd4cd','#397e75']
texts=[('0.0865–0.0918','872–874'),('0.1219–0.1299','505–511'),('0.1445–0.1516','431–433')]
for j,((p,q),(l1,l2)) in enumerate(zip(bounds,texts)):
 yy=2-j
 for i,(l,h) in enumerate([(.041,p[0]),(p[1],q[0]),(q[1],3800)]):
  b.fill_between([l,h],yy-.16,yy+.16,color=colors[i],linewidth=0,zorder=3)
  m=(l*h)**.5 if i!=1 else 2.8
  b.text(m,yy,str(i),color=ink if i<2 else 'white',weight='bold',ha='center',va='center',fontsize=10,zorder=5)
 for l,h in (p,q):
  b.fill_between([l,h],yy-.18,yy+.18,color=orange,zorder=6,linewidth=0)
  b.vlines((l*h)**.5,yy-.21,yy+.21,color=orange,lw=.8,zorder=7)
 b.text(max(.044,p[0]/1.40),yy+.29,l1,color=orange,fontsize=8.2)
 b.text(q[0]/1.46,yy+.29,l2,color=orange,fontsize=8.2)
 b.scatter([1],[yy],s=28,facecolors='white',edgecolors=teal,lw=1.3,zorder=8)
b.text(.008,-.23,'Orange: outward threshold brackets. Open dot: $g_0=1$.',transform=b.transAxes,fontsize=8.7,color=muted)
box=fig.add_axes([.05,.04,.90,.183],facecolor='#edf3f5')
box.set_xticks([]);box.set_yticks([])
for spine in box.spines.values():spine.set_visible(False)
box.text(.016,.78,r'C   Raw source root at the fixed gauge $g_0=1$',fontsize=12.5,color=ink,weight='bold',transform=box.transAxes)
for x,(title,expr) in zip((.017,.344,.670),[('TEN LOOPS',r'$16.2<\xi_*<16.9$'),('TWELVE LOOPS',r'$18.9353<\xi_*<20.1763$'),('FOURTEEN LOOPS',r'$21.9322<\xi_*<23.1454$')]):
 box.text(x,.54,title,fontsize=8.5,weight='bold',color=teal,transform=box.transAxes)
 box.text(x,.30,expr,fontsize=13,color=ink,transform=box.transAxes)
box.text(.017,.09,r'All retained widths run over $(0,\infty)$. The old held widths and $g_0$ are fixed at each source measurement.',fontsize=8.7,color=muted,transform=box.transAxes)
out=Path(__file__).resolve().parent/'ht_ten_twelve_fourteen_loop_source_phases.png'
fig.savefig(out,dpi=200);print(out)
