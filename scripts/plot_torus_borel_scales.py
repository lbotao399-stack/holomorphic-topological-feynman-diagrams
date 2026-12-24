from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, ScalarFormatter

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.titleweight':'bold',
  'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#27364a',
  'xtick.color':'#344255','ytick.color':'#344255','text.color':'#18283e'})
fig,(a,b)=plt.subplots(1,2,figsize=(11.4,5.7),dpi=180)
fig.patch.set_facecolor('#fbfcfe')
for ax in (a,b):
    ax.set_facecolor('#fbfcfe')
    ax.grid(alpha=.17,color='#7890aa',zorder=0)
fig.subplots_adjust(top=.78,bottom=.20,left=.075,right=.966,wspace=.30)
fig.text(.075,.92,'Two distinct exponential scales on a fixed torus',fontsize=21,fontweight='bold',color='#132842')
fig.text(.075,.86,r'Directed fixed-source amplitude,  $Q=\mathrm{diag}(1,4)$',fontsize=13,color='#45617e')
A=set(); B=set()
for x in range(-20,21):
    for y in range(-20,21):
        if not (x or y):continue
        u=(y/2-2*x)/5; v=(-x-y)/5
        if abs(u)<=1.02 and abs(v)<=1.07:A.update([(u,v),(u,-v)])
        u2=-x/2;v2=-y/4
        if abs(u2)<=1.02 and abs(v2)<=1.07:B.add((u2,v2))
A=np.array(sorted(A));B=np.array(sorted(B))
a.scatter(A[:,0],A[:,1],s=17,color='#21658e',alpha=.65,zorder=3)
a.scatter(B[:,0],B[:,1],s=33,facecolors='none',edgecolors='#af6528',linewidths=1.1,zorder=4)
r=1/np.sqrt(20)
a.add_patch(plt.Circle((0,0),r,fill=False,linewidth=1.2,linestyle='--',color='#1a395b',alpha=.8,zorder=4))
a.scatter([.1,-.1,.1,-.1],[.2,.2,-.2,-.2],s=59,marker='D',facecolors='#1d659b',edgecolors='white',linewidths=.7,zorder=5)
a.scatter([.5],[0],s=90,marker='*',color='#b13a39',edgecolors='#fff',linewidths=.6,zorder=6)
a.annotate('first positive obstruction',xy=(.5,0),xytext=(.30,.57),fontsize=9.1,
           bbox=dict(fc='#fbfcfe',ec='none',pad=2.1),arrowprops=dict(arrowstyle='-',lw=.85,color='#b13a39'),color='#9c302e')
a.axvline(0,color='#748399',lw=.65);a.axhline(0,color='#748399',lw=.65)
a.set(xlim=(-1.05,1.05),ylim=(-1.08,1.08),xlabel=r'$\mathrm{{Re}}(v/\pi)$',ylabel=r'$\mathrm{{Im}}(v/\pi)$')
a.set_aspect('equal')
a.xaxis.set_major_locator(MultipleLocator(.5));a.yaxis.set_major_locator(MultipleLocator(.5))
a.set_title('A  Borel singularities',loc='left',pad=14)
a.legend(handles=[Line2D([],[],marker='o',linestyle='',color='#21658e',label=r'$\Lambda_a\cup\overline{\Lambda}_a$'),
 Line2D([],[],marker='o',linestyle='',color='#af6528',markerfacecolor='none',label=r'$\Lambda_b\cup\overline{\Lambda}_b$')],
 loc='upper left',frameon=True,facecolor='#fbfcfe',edgecolor='#d8e3eb',fontsize=8)
s=np.linspace(6,65,250); rho=1/s; C=5*np.pi**2/(9*np.sqrt(2))
scaled=np.pi*s-1.5*np.log(rho)-np.log(C)
b.plot(s,scaled,lw=2.5,color='#21658e',label=r'physical $-$ real lateral average')
b.plot(s,np.pi*s**2/2,lw=2.15,color='#b13a39',ls='--',label=r'lateral-jump exponential scale')
b.set_yscale('log');b.set(xlim=(6,65),ylim=(12,8800),xlabel=r'inverse radius, $1/\rho$',ylabel=r'$-\log$(leading scale)')
b.set_title('B  Physical term vs. lateral ambiguity',loc='left',pad=14)
b.legend(loc='upper left',fontsize=9,frameon=True,facecolor='#fbfcfe',edgecolor='#d8e3eb')
fig.text(.075,.092,r'Nearest radius $R=\pi/\sqrt{20}$; first positive threshold $T=\pi/2$.  ',fontsize=9.5,color='#455970')
fig.text(.075,.049,r'Physical term: $\frac{5\pi^2}{9\sqrt{2}}\rho^{3/2}e^{-\pi/\rho}$.  Lateral scale: $e^{-\pi/(2\rho^2)}$ (prefactor omitted).',fontsize=9.5,color='#455970')
out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd()
out.mkdir(parents=True, exist_ok=True)
plt.savefig(out / 'torus-borel-and-physical-scales.png', dpi=180)
plt.rcParams['svg.fonttype']='none'
plt.savefig(out / 'torus-borel-and-physical-scales.svg')
