import sys,time,math,functools,json
from collections import defaultdict
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
S,zu,zv,zp,bu,bv,bp,tu,tv,tp,a,b,P,c,d,Q=ring('zu,zv,zp,bu,bv,bp,tu,tv,tp,a,b,P,c,d,Q',QQ)
def star(z,bz,t,A,B,R):
 l=(t,-2*bz);p=(tp,-2*bp);K=-2*bp*t+2*tp*bz
 LB=(-2*bp,0);Le=(0,-4);Be=4*tp
 E=[LB[i]*A**2*B**2*R-K*((l[i]-p[i])*A**2*(B+R)+l[i]*B**2*(A+R)) for i in range(2)]
 F=[K*(-A*(l[i]-p[i])*(z+A*zp)+B*l[i]*(zp*R-z-A*zp))+A*B*R*(Le[i]*K+Be*(l[i]+A*p[i]-R*l[i])) for i in range(2)]
 return l,E,F
lu,Eu,Fu=star(zu,bu,tu,a,b,P);lv,Ev,Fv=star(zv,bv,tv,c,d,Q)
det=lambda l,r:l[0]*r[1]-l[1]*r[0]
U=det(Fu,Eu)
V=-((zv+c*zp)*det(Ev,lv)+c*d*det(Fv,lv))
# U denominator a^5 b^5 P^5, V denominator c^6 d^3 Q^3.
raw=U*V*zu*zp*(zu+zv)*(tu-tv)
print('raw terms',len(raw),flush=True)
H,aa,cc,p0,G,H0,W0,R,AA,BB,PP,CC,DD,QQ0=ring('aa,cc,p0,g,h,w,R,A,B,P,C,D,Q',QQ)
# Dot variables for vectors u,v,p: p0=u·v, G=u·p, H0=v·p, W0=u·(v×p).
dot=[[aa,p0,G],[p0,cc,H0],[G,H0,H.one]]
cross=[(0,1),(0,2),(1,2)]
def sgn(a,b,c):
 if len({a,b,c})<3:return 0
 return (-1)**((a>b)+(b>c)+(a>c))
gram=[[H.zero for i in range(6)] for j in range(6)]
for i in range(3):
 for j in range(3):gram[i][j]=dot[i][j]
 for j,(k,l) in enumerate(cross):
  gram[i][j+3]=gram[j+3][i]=sgn(i,k,l)*W0
for i,(a1,b1) in enumerate(cross):
 for j,(c1,d1) in enumerate(cross):gram[i+3][j+3]=dot[a1][c1]*dot[b1][d1]-dot[a1][d1]*dot[b1][c1]
@functools.cache
def wick(ex):
 total=sum(ex)
 if total==0:return H.one
 if total%2:return H.zero
 i=next(k for k in range(6) if ex[k]);s=list(ex);s[i]-=1
 r=H.zero
 for j,c1 in enumerate(s):
  if c1 and gram[i][j]:
   s[j]-=1;r+=c1*gram[i][j]*wick(tuple(s));s[j]+=1
 return r/QQ(total+1)
K,k0,k1,k2,l0,l1,l2=ring('k0,k1,k2,l0,l1,l2',QQ)
# Even real orientation average under reflection. Encode imaginary coefficient by two polynomials.
@functools.cache
def av(m):
 left=[i for i in range(3) for j in range(m[i])]
 right=[i for i in range(3) for j in range(m[i+3])]
 assert len(left)==len(right)
 o={(m[6],m[7],m[8],0,0,0):H.one}
 for i,j in zip(left,right):
  nex=defaultdict(lambda:H.zero)
  for e,val in o.items():
   nex[e]+=val*dot[i][j]
   ee=list(e);ee[i]+=1;ee[j]+=1;nex[tuple(ee)]-=val
   if i!=j:
    l=cross.index(tuple(sorted((i,j))))
    ee=list(e);ee[l+3]+=1;nex[tuple(ee)]+=val*(1 if i<j else -1)
  # Must keep the power of imaginary by the total cross exponents. At each multiplication, cross terms contribute one i.
  o=nex
 out=sum((c1*(-1)**(sum(e[3:])//2)*wick(e) for e,c1 in o.items() if sum(e[3:])%2==0),H.zero)
 W2=aa*cc+2*p0*G*H0-aa*H0**2-cc*G**2-p0**2
 return sum((H.term_new(k[:5]+(0,)+k[6:],c1)*W2**(k[5]//2)
             for k,c1 in out.items() if k[5]%2==0),H.zero)
out=H.zero;start=time.time()
for m,v in raw.items():
 out+=v*av(m[:9])*H.term_new((0,)*7+m[9:],QQ(1))
print('contracted',len(out),'shape-degree',max(m[2] for m in out),time.time()-start,flush=True)

import numpy as np
from scipy.special import ellipk,ellipe
from numpy.polynomial.legendre import leggauss
import json
D=defaultdict(lambda:defaultdict(lambda:QQ(0)))
for e,c in out.items():
 a2,c2,q,s,t,_,_,a,b,P,c0,d,Q=e
 D[q][((2*a2+a,b,P,s),(2*c2+c0,d,Q,t))]+=c
UU=sorted(set(i for table in D.values() for i,j in table));VV=sorted(set(j for table in D.values() for i,j in table))
W=np.zeros((6,len(UU),len(VV)))
for k,table in D.items():
 for (i,j),c in table.items():W[k,UU.index(i),VV.index(j)]=float(c)
print('basis dimensions',len(UU),len(VV),flush=True)
g,w=leggauss(96);phi=(1+g)*np.pi
def ev(X):
 au,bu,av,bv=[(X[:,i]+z*X[:,i+1])/2 for i,z in ((0,1),(0,-1),(2,1),(2,-1))]
 su=(1+X[:,0]*X[:,1])/2;sv=(1+X[:,2]*X[:,3])/2
 ru=np.sqrt((X[:,0]**2-1)*(1-X[:,1]**2))/2;rv=np.sqrt((X[:,2]**2-1)*(1-X[:,3]**2))/2
 p=1+X[:,0];q=1+X[:,2]
 ub=np.array([au**a*bu**b*p**P*su**s for a,b,P,s in UU]);vb=np.array([av**a*bv**b*q**P*sv**s for a,b,P,s in VV])
 coef=np.stack([np.sum((mat@vb)*ub,axis=0) for mat in W],axis=1)
 dot=su[:,None]*sv[:,None]+(ru*rv)[:,None]*np.cos(phi)
 H=np.polynomial.polynomial.polyval(dot.T,coef.T,tensor=False).T
 den=au**4*bu**4*p**5*av**5*bv**2*q**3
 z0=(ru-rv)**2+(su-sv)**2
 kernel=1/np.sqrt(z0[:,None]+4*(ru*rv)[:,None]*np.sin(phi/2)**2)
 return (H*kernel)@w/(2**10*den), (H/den[:,None]).min(axis=1),(H/den[:,None]).max(axis=1),coef

for n in (8,12,16):
 G,S=leggauss(n)
 lim=[(2,2.5),(.75,1),(1.125,1.5),(-1,-.75)]
 coords=[(a+b+(b-a)*G)/2 for a,b in lim]
 ww=[S*(b-a)/2 for a,b in lim]
 IDs=np.indices((n,)*4).reshape(4,-1)
 vals=[]
 for i in range(0,len(IDs[0]),128):
  sub=IDs[:,i:i+128]
  X=np.column_stack([a[ix] for a,ix in zip(coords,sub)])
  ww0=np.prod([a[ix] for a,ix in zip(ww,sub)],axis=0)
  vals.extend(ev(X)[0]*ww0)
 print('independent direct elliptic-kernel tensor shape quadrature',n,math.fsum(vals),flush=True)
