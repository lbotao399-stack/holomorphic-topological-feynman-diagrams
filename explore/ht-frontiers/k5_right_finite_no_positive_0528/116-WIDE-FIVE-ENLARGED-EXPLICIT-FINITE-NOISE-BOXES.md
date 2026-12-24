# Enlarged anisotropic finite-noise wide-five right-onset inverse

Both the distinguished anisotropic physical q-box and the alternate signed-e box independently EXIT0 after exact whole-region signed L² proof. These expand the already-verified smaller uniform radius and still do not repeat point-rank. Retain same primary data levels and thresholded geometry classification. Coordinate center is the exact 65-digit rational pin midpoint; true onset discrepancy far smaller.

Let x be the scaled coordinates in prior explicit inverse notes (alternate r,γ,e over .0005; distinguished r,γ over .01 and q over .0001). For enlarged physical tube write x=W z with diagonal width W and full max-norm z box of radius 1. For chosen wider boxes:
    alternate W=(.0005,.0005,.0005), true quarter-box (verified);
    distinguished W=(.00001,.00001,.0005), true quarter-box (verified).
Let H_jk denote uniform *signed cap difference* Hessian upper bounds in x, and G_j signed first bounds. Transform to z derivative row bound G_z=sum w_j G_j and Hessian entry sum H_z=sum w_j w_k H_jk. Reuse old exact raw inverse upper rows, divided by physical scales times w_j separately, to bound preconditioner A_z. If K_z≥max row, then ||D_z[A_z(N−y0D)]−I||≤κ=2K_z H_z on the unit box. For true ||z*||≤t and ratio error δ let B=(1+κ)t/dmin+K_zδ, L=κ+G_z B. Use prior contraction if dmax B+L<1 and obtain ||ẑ−z*||≤K_z dmax δ/(1−L); project last q coordinate at zero in distinguished physical inverse. This is variable row scaling of the actual signed fit, not loosening screen or inventing nuisance freedom.

### Enlarged distinguished exact true shape and noise

In the direct physical q proof, extend the signed-e variable over ±.00022361 physically (normalized λ±.022361) to cover q/.0001≤.0005. Real r,γ vary by ±10⁻⁷ in full box. Preserve actual even trace, using f_λλ averaged along real λ for first q and f_λλλλ/12 bound for second q exactly as earlier. The local source Cauchy radius around any real λ center ≥1−.022361 in normalized signed λ, so all required first/mixed derivatives including f_λλλλ/12 still ≤(5/2)M. Beta tail factor 2 safe. θ/α lattices and signed quadratic square remain those in uniform note.

Author EXIT0 exact L² outward entries:
    first (.005487379532769,.000886607856529,.000155436229496),
    Hessian (rr,rγ,rq,γγ,γq,qq)
      (.000907521618276,.000172093097621,.000032073093784,
       .000062679931292,.000011863908580,.000008615766733).
Use rounded uppers in guard below. H_z≤2.724819e−12, G_z≤1.4145838e−7, K_z=2.5e10 from physical rows (2491.72,703.59,897.25) and width-scaled physical coordinates. True quarter-box means r,γ can each vary by 2.5e−8 physically, q∈[0,1.25e−8]. Take δ=4.5e−10: L<.137, box map <.965, projection ensures physical q, z fit error <.521. Safe raw max η≤6.749e−12 |G| via η≤δ dmin|G|/[2(1+δ)], or measured-total η≤δ |D̃raw|/2; no gain calibration required. Classifier H at threshold 376/25 drifts by less than 2.3e−6 throughout SAME physical enlarged box. Threshold-20 measured total SNR screen retains plenty of margin.

Standalone Python 3 (four worker exact dyadic; author EXIT0):
```python
from fractions import Fraction as F
from math import isqrt
D=1<<100
def cup(a,b): return -((-a)//b)
class I:
 def __init__(s,a,b=None):
  if isinstance(a,I):s.l,s.h=a.l,a.h;return
  aa,bb=F(a),F(a if b is None else b)
  s.l=aa.numerator*D//aa.denominator;s.h=cup(bb.numerator*D,bb.denominator)
 @staticmethod
 def raw(l,h):
  r=I(0);r.l,r.h=l,h;return r
 def __add__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);return I.raw(s.l+t.l,s.h+t.h)
 __radd__=__add__
 def __neg__(s):return I.raw(-s.h,-s.l)
 def __sub__(s,t):
  if isinstance(t,P):return NotImplemented
  return s+-I(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);a=[s.l*t.l,s.l*t.h,s.h*t.l,s.h*t.h];return I.raw(min(a)//D,cup(max(a),D))
 __rmul__=__mul__
 def rec(s):
  assert s.l*s.h>0
  return I.raw(D*D//s.h,cup(D*D,s.l))
 def __truediv__(s,t):return s*I(t).rec()
 def __rtruediv__(s,t):return t*s.rec()
 def root(s):
  assert s.l>0
  a=isqrt(s.l*D);b=isqrt(s.h*D)
  return I.raw(a,b+(b*b<s.h*D))
 def __repr__(s):return str((s.l/D,s.h/D))


class P:pass

import os
from multiprocessing import get_context
alt=False
UNI=F('1e-5')
rho=F('.0005') if alt else F('.01')
inds=sorted(((i,j,k) for i in range(3) for j in range(3) for k in range(5) if (i+j+k<=2 if alt else 2*i+2*j+k<=4)),key=lambda a:(sum(a),a))
ni=len(inds);ind={v:k for k,v in enumerate(inds)}
pairs=[]
for pp in inds:
 pairs.append([(i,j) for i,a in enumerate(inds) for j,b in enumerate(inds) if tuple(x+y for x,y in zip(a,b))==pp])
inter=[[(i,j) for i,j in p if i and j] for p in pairs]
tri=[[(i,j) for i,j in p if j] for p in pairs] # quotient q_i * denominator t_j
zero=I(0);one=I(1)
class V:
 __slots__=('z',)
 def __init__(s,x):
  if isinstance(x,V):s.z=x.z
  else:s.z=(I(x),)+(zero,)*(ni-1)
 @classmethod
 def make(cls,z):
  v=object.__new__(cls);v.z=tuple(z);return v
 def __add__(s,t):
  if isinstance(t,V):return V.make(x+y for x,y in zip(s.z,t.z))
  return V.make((s.z[0]+I(t),)+s.z[1:])
 __radd__=__add__
 def __neg__(s):return V.make(-x for x in s.z)
 def __sub__(s,t):
  return s+-t if isinstance(t,V) else s+-I(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if not isinstance(t,V):return V.make(x*I(t) for x in s.z)
  a,b=s.z,t.z
  return V.make(sum((a[i]*b[j] for i,j in p),zero) for p in pairs)
 __rmul__=__mul__
 def __pow__(s,n):
  q=V(1)
  for _ in range(n):q=q*s
  return q
 def root(s):
  a=s.z[0].root();rv=(2*a).rec();q=[a]
  for k in range(1,ni):q.append((s.z[k]-sum((q[i]*q[j] for i,j in inter[k]),zero))*rv)
  return V.make(q)
 def __truediv__(s,t):
  if not isinstance(t,V):return s*I(t).rec()
  b=t.z;iv=b[0].rec();q=[s.z[0]*iv]
  for k in range(1,ni):q.append((s.z[k]-sum((q[i]*b[j] for i,j in tri[k]),zero))*iv)
  return V.make(q)
 def __rtruediv__(s,t):return V(t)/s
def seed(key,coef,base=0):
 s=[zero]*ni;s[0]=I(base);s[ind[key]]=I(coef);return V.make(s)
w0=rho*UNI; we=rho*F('.022361')
rr0=I(F('.53157283004977716')-w0,F('.53157283004977719')+w0)
R=seed((1,0,0),rho,rr0);GX=seed((0,1,0),rho);E=seed((0,0,1),rho,I(-we,we))
rr=[R+E,R-E]
TT=[2*x/(1+x*x) for x in rr]
C=[(1+x*x)/(1-x*x) for x in rr]
SS=[2*x/(1-x*x) for x in rr]
R2=I(F(1,2)).root()
CG=R2+I(-w0,w0);SG=R2+I(-w0,w0)
cg=V(CG)-GX*SG-(GX*GX)*CG/2
sg=V(SG)+GX*CG-(GX*GX)*SG/2
c2=cg*cg-sg*sg;s2=2*cg*sg
H=C[0]*C[1]-SS[0]*SS[1]*c2
assert F('.5315728301')+F('.001')<F('.535')
assert 4*F('.535')/(1-F('.535')**2)**2<5
assert 2*(1+F('.535')**2)/(1-F('.535')**2)**2<6
assert F('.002')/(1-F('.002')**2)<F('.003')
assert F('1.78')<(1+F('.5315728300')**2)/(1-F('.5315728300')**2)
assert (1+F('.5315728301')**2)/(1-F('.5315728301')**2)+F('.005')<F('1.82')
assert 2*F('.5315728301')/(1-F('.5315728301')**2)+F('.006')<F('1.6')
assert F('1.78')-F('.005')>F('1.7')
assert F('1.78')**2-2*F('1.82')*F('.005')-F('1.6')**2*F('.003')>F('1.7')
assert 1/F('1.7')**2<F('.35')
# Guard center, source disk, and transformed chart alias constants.
rr0,rr1=F('.5315728300'),F('.5315728301')
assert F('1.78')<(1+rr0**2)/(1-rr0**2)<(1+rr1**2)/(1-rr1**2)<F('1.8')
assert 2*F('1.8')*F('.0005')+F('.0005')**2+(F('1.5')+F('.0006'))**2*F('.0003')<F('.0026')
assert (F('1.8')**2-1+F('.0026'))/(F('1.78')**2+1-F('.0026'))<F('.74')**2
assert F('3.25')**2+1<F('3.5')**2 and F('1.78')**2-1>F('1.47')**2
assert (F('1.78')**2-F('.0026'))**2-1>9
D0=F('1.47')*3
dD=F('.0006')*F('3.1')+F('1.5')*F('.003')
dN=F('.0005')*F('3.25')+F('1.8')*F('.0026')+F('.0005')
assert F('1.78')**2/(1+F('1.78')**2)>F('.86')**2
assert F('1.8')**2/(1+F('1.8')**2)<F('.89')**2
assert (dN+F('.89')*dD)/(D0-dD)<F('.003')
assert (1-F('.893'))/2>F('.23')**2 and (1+F('.857'))/2>F('.9')**2
assert F('.003')/(4*F('.23'))+F('.003')/(4*F('.9'))<F('.01')
# e^(1/12) < 1/(1-1/12), via positive geometric series majorization.
assert F('.74')*F('1.01')*F(12,11)<F('.85')
assert 3*100*10**5*500*F(20,3)**10<10**20
if alt:
 rr=[rr[0],((H-1)/(H+1)).root()]
 C,H=[C[0],H],C[1]
 SS=[(x*x-1).root() for x in C]
 TT=[2*x/(1+x*x) for x in rr]
 c2=(C[0]*C[1]-H)/(SS[0]*SS[1])
 cg,sg=((1+c2)/2).root(),((1-c2)/2).root()
 s2=2*cg*sg
def beta(C):
 z=C-(C*C-1).root(); mm=z*z
 out=V(1);u=F(1);A=F(1);m0=V(1);n=48
 for i in range(1,n+1):
  u*=F(2*i-3,2*i);A*=F(2*i+1,2*i+4);m0=m0*mm
  out=out+m0*(u*A)
 E=F('.36')**(n+1)/(1-F('.36'))
 return (out+V.make([I(-2*E,2*E) for _ in inds]))/z.root()/16
k=[beta(C[1-i])/beta(H)*C[i].root() for i in range(2)]
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cj(a):return a[0],-a[1]
ra,rb=rr
q=ra*rb; den=1-2*q*c2+q*q; b=(q*c2-q*q)/den,q*s2/den
ee=((V(1),V(0)),(cg,sg),(c2,s2))
Fnn=[]
for n in range(3):
 zr,zi=V(0),V(0)
 for j in range(n+1):
  p=n-2*j; a=ee[p] if p>=0 else cj(ee[-p])
  w=ra**j*rb**(n-j)
  zr=zr+w*a[0];zi=zi+w*a[1]
 a=cm(ee[n],b);wr=rb**n;wl=ra**n
 den0=(1-ra*ra)*(1-rb*rb)
 Fnn.append(((zr+(wr+wl)*a[0])/den0,(zi+(wr-wl)*a[1])/den0))
def cc(a):return (a+1/a)/2

pden=(1+ra*ra)**2*(1+rb*rb)**2
def fn(c0,s0,z,d):
 c,s=V(c0),V(s0);z,d=V(z),V(d)
 ep=1
 tri=[(c*cg+s*sg,s*cg-c*sg),(c*cg-s*sg,s*cg+c*sg)]
 DD=[1-T*z*co for T,(co,si) in zip(TT,tri)]
 Bs=[T*si/v for T,(co,si),v in zip(TT,tri,DD)]
 if ep==0:
  ls=[V(0)]+Bs;Ds=[V(1),V(1)]
  Ws=[V(1)]+[kk*v.root() for kk,v in zip(k,DD)]
  terms=[]
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3
   X=ls[i]-(ls[j]+ls[l])/2;Y=ls[j]-ls[l]
   terms.append(X*X/2-5*Y*Y/8)
 else:
  bs=[d*v for v in Bs];Ds=[1-u*u for u in bs]
  pp=[V(1)]+[(1+u).root()/v.root().root() for u,v in zip(bs,Ds)]
  Ws=[V(1)]+[kk*v.root()*w.root().root() for kk,v,w in zip(k,DD,Ds)]
  terms=[]
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3
   zz=pp[j]/pp[l]
   terms.append(cc(pp[i]**2/(pp[j]*pp[l]))*cc(zz**2)-cc(zz**3))
 P=pden*(DD[0]*DD[1])**2*Ds[0]*Ds[1]
 K=Fnn[0][0]*(1+2*z*z)/8-cm(Fnn[1],(c,s))[0]*z/2+cm(Fnn[2],(c*c-s*s,2*c*s))[0]/8
 return K*sum(w*q for w,q in zip(Ws,terms))/(P*P.root().root())

def table(n,h):
 cstep=I(0)
 for i in range(h):cstep=((1+cstep)/2).root()
 sstep=(1-cstep*cstep).root()
 c,s=I(1),I(0);out=[]
 for j in range(n):out.append((c,s));c,s=c*cstep-s*sstep,s*cstep+c*sstep
 return out
NT,NA=256,512
theta=table(NT,6)
if not alt:theta=theta[:NT//2+1]
alpha=table(NA,7)
exps=([(1,0,0),(0,1,0),(0,0,1),(2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2)] if alt else [(1,0,0),(0,1,0),(0,0,2),(2,0,0),(1,1,0),(1,0,2),(0,2,0),(0,1,2),(0,0,4)])
keys=[ind[a] for a in exps]
factor=[1,1,1,2,1,1,2,1,2]
M=F(10**(20 if alt else 16))
v=F(50,61)
E1=5*M*v**NT/(1-v**NT)
E2=18*M*M*v**NA/(1-v**NA)
error=I(-E1,E1)
def sq(x):
 if x.l*x.h<=0:return I.raw(0,cup(max(x.l*x.l,x.h*x.h),D))
 return x*x
def onealpha(j):
 z,d=alpha[j] if j<NA//4 else (zero,one)
 t=[zero for _ in keys]
 for k0,(c,s) in enumerate(theta):
  W=fn(c,s,z,d);mult=1 if alt or k0 in (0,NT//2) else 2
  for i,k in enumerate(keys):t[i]=t[i]+W.z[k]*mult
 m=d*d*d/(8*NT)
 out=[sq(x*m*f+error) for x,f in zip(t,factor)]
 return j,out
if __name__=="__main__":
 print("exact signed derivative L2 grid",alt,len(inds),float(E1),float(E2),flush=True)
 total=[zero for _ in keys]
 with get_context("fork").Pool(4) as pool:
  for j,out in pool.imap_unordered(onealpha,range(1,NA//4+1),chunksize=2):
   ct=2 if j==NA//4 else 4
   total=[a+ct*b for a,b in zip(total,out)]
   if j%16==0:print("finished alpha job",j,flush=True)
 TT2=[x/NA+I(0,E2) for x in total]
 S=[I.raw(x.h,x.h).root()*F(11,7) for x in TT2]
 print("center cap derivative bounds",(alt,S),flush=True)
 assert all(F(x.h,D)<F('.01') for x in S[:3]);assert all(F(x.h,D)<F('.0015') for x in S[3:])
 print("PASS exact uniform physical q box L2 envelope .01 every first/second derivative",flush=True)

```

Exact arithmetic guarded parameters:
```python

from fractions import Fraction as F
W=list(map(F,('1e-5','1e-5','5e-4')))
h=list(map(F,('.000907522','.000172094','.000032074','.000062680','.000011864','.000008616')))
S=h[0]*W[0]**2+2*h[1]*W[0]*W[1]+2*h[2]*W[0]*W[2]+h[3]*W[1]**2+2*h[4]*W[1]*W[2]+h[5]*W[2]**2
G=sum(a*b for a,b in zip(W,map(F,('.005487380','.000886608','.000155437'))))
K=F('2.5e10');k=2*K*S;d=F('4.5e-10');dm=F('.03');DM=F('.04')
assert max(F('2491.72')/(F('.01')*W[0]),F('703.59')/(F('.01')*W[1]),F('897.25')/(F('.0001')*W[2]))<K
B=(1+k)/(4*dm)+K*d;L=k+G*B
assert DM*B+L<1 and L<F('.137') and K*DM*d/(1-L)<F('.521')
assert G*F('16.04')<F('2.3e-6') and F('6.749e-12')<d*dm/(2*(1+d))
print(float(S),float(G),float(L),float(DM*B+L),float(K*DM*d/(1-L)),float(d*dm/(2*(1+d))))

```

### Enlarged alternate exact true shape and noise (author EXIT0)

Set W=(.0005,.0005,.0005) in previously normalized x, so physical full r,γ,e increments ≤2.5e−7; include independent intervals of each in direct signed quadrature, with analytic disk perturb radius margin 1−.0005. Actual uniform whole-box signed L² upper rows:
    first (.002286039873691,.000645632196163,.000835946050643),
    Hessian rr,rγ,re,γγ,γe,ee
      (.000025662816565,.000007252839942,.000009522414422,
       .000001626514464,.000002427086835,.000007404230569).
Thus H_z≤1.827575e−11, G_z≤1.88381e−6 with rounded uppers, K_z=2.4e9. Use true quarter-box in z (physical true |δr|,|δγ|,|e|≤6.25e−8), ratio max error δ=1.2e−9, which gives actual L<.087732, full box mapping <.949975, z max displacement <.632. Safe calibrated representative raw η≤1.139e−10|G| (direct common signal criterion η≤δ|D̃raw|/2), no assumed knowledge of true gain/phase. Over same full box type screen raw-relative variation <3.1e−5 in unit reduced units; either apex identity remains correct, and the more practical measured-total .0044 screen threshold is still guarded (see below).

Using individual physical raw point-inverse upper row divided by physical coordinate scale as K_i, get componentwise finite movement within the same admissible noise: at true z*, ||A_i(ỹ−y0)||≤B_i=(1+2K_i H_z)t/dmin+K_iδ, where t=1/4. Therefore row slope of T−constant ≤L_i=2K_iH_z+G_z B_i, and coordinate reconstruction displacement ≤K_i dmax δ+L_i ||ẑ−z*||∞. In actual physical units this bounds r error <1.458e−8, gamma error <1.505e−7 and absolute split error <2.958e−8 at this worst allowed noise. |e| error is bounded by signed e error exactly. These finite row bounds are loose compared to actual first-order row norms but have an explicit uniform fitting region. The preexisting exact all-level sign classifier, observed phase-cancel ratio formulas and high-precision center are unchanged.

Standalone Python 3 (four exact workers, author EXIT0):
```python
from fractions import Fraction as F
from math import isqrt
D=1<<100
def cup(a,b): return -((-a)//b)
class I:
 def __init__(s,a,b=None):
  if isinstance(a,I):s.l,s.h=a.l,a.h;return
  aa,bb=F(a),F(a if b is None else b)
  s.l=aa.numerator*D//aa.denominator;s.h=cup(bb.numerator*D,bb.denominator)
 @staticmethod
 def raw(l,h):
  r=I(0);r.l,r.h=l,h;return r
 def __add__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);return I.raw(s.l+t.l,s.h+t.h)
 __radd__=__add__
 def __neg__(s):return I.raw(-s.h,-s.l)
 def __sub__(s,t):
  if isinstance(t,P):return NotImplemented
  return s+-I(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);a=[s.l*t.l,s.l*t.h,s.h*t.l,s.h*t.h];return I.raw(min(a)//D,cup(max(a),D))
 __rmul__=__mul__
 def rec(s):
  assert s.l*s.h>0
  return I.raw(D*D//s.h,cup(D*D,s.l))
 def __truediv__(s,t):return s*I(t).rec()
 def __rtruediv__(s,t):return t*s.rec()
 def root(s):
  assert s.l>0
  a=isqrt(s.l*D);b=isqrt(s.h*D)
  return I.raw(a,b+(b*b<s.h*D))
 def __repr__(s):return str((s.l/D,s.h/D))


class P:pass

import os
from multiprocessing import get_context
alt=True
UNI=F('.0005')
rho=F('.0005') if alt else F('.01')
inds=sorted(((i,j,k) for i in range(3) for j in range(3) for k in range(5) if (i+j+k<=2 if alt else 2*i+2*j+k<=4)),key=lambda a:(sum(a),a))
ni=len(inds);ind={v:k for k,v in enumerate(inds)}
pairs=[]
for pp in inds:
 pairs.append([(i,j) for i,a in enumerate(inds) for j,b in enumerate(inds) if tuple(x+y for x,y in zip(a,b))==pp])
inter=[[(i,j) for i,j in p if i and j] for p in pairs]
tri=[[(i,j) for i,j in p if j] for p in pairs] # quotient q_i * denominator t_j
zero=I(0);one=I(1)
class V:
 __slots__=('z',)
 def __init__(s,x):
  if isinstance(x,V):s.z=x.z
  else:s.z=(I(x),)+(zero,)*(ni-1)
 @classmethod
 def make(cls,z):
  v=object.__new__(cls);v.z=tuple(z);return v
 def __add__(s,t):
  if isinstance(t,V):return V.make(x+y for x,y in zip(s.z,t.z))
  return V.make((s.z[0]+I(t),)+s.z[1:])
 __radd__=__add__
 def __neg__(s):return V.make(-x for x in s.z)
 def __sub__(s,t):
  return s+-t if isinstance(t,V) else s+-I(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if not isinstance(t,V):return V.make(x*I(t) for x in s.z)
  a,b=s.z,t.z
  return V.make(sum((a[i]*b[j] for i,j in p),zero) for p in pairs)
 __rmul__=__mul__
 def __pow__(s,n):
  q=V(1)
  for _ in range(n):q=q*s
  return q
 def root(s):
  a=s.z[0].root();rv=(2*a).rec();q=[a]
  for k in range(1,ni):q.append((s.z[k]-sum((q[i]*q[j] for i,j in inter[k]),zero))*rv)
  return V.make(q)
 def __truediv__(s,t):
  if not isinstance(t,V):return s*I(t).rec()
  b=t.z;iv=b[0].rec();q=[s.z[0]*iv]
  for k in range(1,ni):q.append((s.z[k]-sum((q[i]*b[j] for i,j in tri[k]),zero))*iv)
  return V.make(q)
 def __rtruediv__(s,t):return V(t)/s
def seed(key,coef,base=0):
 s=[zero]*ni;s[0]=I(base);s[ind[key]]=I(coef);return V.make(s)
w0=rho*UNI
rr0=I(F('.53157283004977716')-w0,F('.53157283004977719')+w0)
R=seed((1,0,0),rho,rr0);GX=seed((0,1,0),rho);E=seed((0,0,1),rho,I(-w0,w0))
rr=[R+E,R-E]
TT=[2*x/(1+x*x) for x in rr]
C=[(1+x*x)/(1-x*x) for x in rr]
SS=[2*x/(1-x*x) for x in rr]
R2=I(F(1,2)).root()
CG=R2+I(-w0,w0);SG=R2+I(-w0,w0)
cg=V(CG)-GX*SG-(GX*GX)*CG/2
sg=V(SG)+GX*CG-(GX*GX)*SG/2
c2=cg*cg-sg*sg;s2=2*cg*sg
H=C[0]*C[1]-SS[0]*SS[1]*c2
assert F('.5315728301')+F('.001')<F('.535')
assert 4*F('.535')/(1-F('.535')**2)**2<5
assert 2*(1+F('.535')**2)/(1-F('.535')**2)**2<6
assert F('.002')/(1-F('.002')**2)<F('.003')
assert F('1.78')<(1+F('.5315728300')**2)/(1-F('.5315728300')**2)
assert (1+F('.5315728301')**2)/(1-F('.5315728301')**2)+F('.005')<F('1.82')
assert 2*F('.5315728301')/(1-F('.5315728301')**2)+F('.006')<F('1.6')
assert F('1.78')-F('.005')>F('1.7')
assert F('1.78')**2-2*F('1.82')*F('.005')-F('1.6')**2*F('.003')>F('1.7')
assert 1/F('1.7')**2<F('.35')
# Guard center, source disk, and transformed chart alias constants.
rr0,rr1=F('.5315728300'),F('.5315728301')
assert F('1.78')<(1+rr0**2)/(1-rr0**2)<(1+rr1**2)/(1-rr1**2)<F('1.8')
assert 2*F('1.8')*F('.0005')+F('.0005')**2+(F('1.5')+F('.0006'))**2*F('.0003')<F('.0026')
assert (F('1.8')**2-1+F('.0026'))/(F('1.78')**2+1-F('.0026'))<F('.74')**2
assert F('3.25')**2+1<F('3.5')**2 and F('1.78')**2-1>F('1.47')**2
assert (F('1.78')**2-F('.0026'))**2-1>9
D0=F('1.47')*3
dD=F('.0006')*F('3.1')+F('1.5')*F('.003')
dN=F('.0005')*F('3.25')+F('1.8')*F('.0026')+F('.0005')
assert F('1.78')**2/(1+F('1.78')**2)>F('.86')**2
assert F('1.8')**2/(1+F('1.8')**2)<F('.89')**2
assert (dN+F('.89')*dD)/(D0-dD)<F('.003')
assert (1-F('.893'))/2>F('.23')**2 and (1+F('.857'))/2>F('.9')**2
assert F('.003')/(4*F('.23'))+F('.003')/(4*F('.9'))<F('.01')
# e^(1/12) < 1/(1-1/12), via positive geometric series majorization.
assert F('.74')*F('1.01')*F(12,11)<F('.85')
assert 3*100*10**5*500*F(20,3)**10<10**20
if alt:
 rr=[rr[0],((H-1)/(H+1)).root()]
 C,H=[C[0],H],C[1]
 SS=[(x*x-1).root() for x in C]
 TT=[2*x/(1+x*x) for x in rr]
 c2=(C[0]*C[1]-H)/(SS[0]*SS[1])
 cg,sg=((1+c2)/2).root(),((1-c2)/2).root()
 s2=2*cg*sg
def beta(C):
 z=C-(C*C-1).root(); mm=z*z
 out=V(1);u=F(1);A=F(1);m0=V(1);n=48
 for i in range(1,n+1):
  u*=F(2*i-3,2*i);A*=F(2*i+1,2*i+4);m0=m0*mm
  out=out+m0*(u*A)
 E=F('.36')**(n+1)/(1-F('.36'))
 return (out+V.make([I(-2*E,2*E) for _ in inds]))/z.root()/16
k=[beta(C[1-i])/beta(H)*C[i].root() for i in range(2)]
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cj(a):return a[0],-a[1]
ra,rb=rr
q=ra*rb; den=1-2*q*c2+q*q; b=(q*c2-q*q)/den,q*s2/den
ee=((V(1),V(0)),(cg,sg),(c2,s2))
Fnn=[]
for n in range(3):
 zr,zi=V(0),V(0)
 for j in range(n+1):
  p=n-2*j; a=ee[p] if p>=0 else cj(ee[-p])
  w=ra**j*rb**(n-j)
  zr=zr+w*a[0];zi=zi+w*a[1]
 a=cm(ee[n],b);wr=rb**n;wl=ra**n
 den0=(1-ra*ra)*(1-rb*rb)
 Fnn.append(((zr+(wr+wl)*a[0])/den0,(zi+(wr-wl)*a[1])/den0))
def cc(a):return (a+1/a)/2

pden=(1+ra*ra)**2*(1+rb*rb)**2
def fn(c0,s0,z,d):
 c,s=V(c0),V(s0);z,d=V(z),V(d)
 ep=1
 tri=[(c*cg+s*sg,s*cg-c*sg),(c*cg-s*sg,s*cg+c*sg)]
 DD=[1-T*z*co for T,(co,si) in zip(TT,tri)]
 Bs=[T*si/v for T,(co,si),v in zip(TT,tri,DD)]
 if ep==0:
  ls=[V(0)]+Bs;Ds=[V(1),V(1)]
  Ws=[V(1)]+[kk*v.root() for kk,v in zip(k,DD)]
  terms=[]
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3
   X=ls[i]-(ls[j]+ls[l])/2;Y=ls[j]-ls[l]
   terms.append(X*X/2-5*Y*Y/8)
 else:
  bs=[d*v for v in Bs];Ds=[1-u*u for u in bs]
  pp=[V(1)]+[(1+u).root()/v.root().root() for u,v in zip(bs,Ds)]
  Ws=[V(1)]+[kk*v.root()*w.root().root() for kk,v,w in zip(k,DD,Ds)]
  terms=[]
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3
   zz=pp[j]/pp[l]
   terms.append(cc(pp[i]**2/(pp[j]*pp[l]))*cc(zz**2)-cc(zz**3))
 P=pden*(DD[0]*DD[1])**2*Ds[0]*Ds[1]
 K=Fnn[0][0]*(1+2*z*z)/8-cm(Fnn[1],(c,s))[0]*z/2+cm(Fnn[2],(c*c-s*s,2*c*s))[0]/8
 return K*sum(w*q for w,q in zip(Ws,terms))/(P*P.root().root())

def table(n,h):
 cstep=(1+I(5).root())/4
 for i in range(h):cstep=((1+cstep)/2).root()
 sstep=(1-cstep*cstep).root()
 c,s=I(1),I(0);out=[]
 for j in range(n):out.append((c,s));c,s=c*cstep-s*sstep,s*cstep+c*sstep
 return out
NT,NA=320,640
theta=table(NT,5)
if not alt:theta=theta[:NT//2+1]
alpha=table(NA,6)
exps=([(1,0,0),(0,1,0),(0,0,1),(2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2)] if alt else [(1,0,0),(0,1,0),(0,0,2),(2,0,0),(1,1,0),(1,0,2),(0,2,0),(0,1,2),(0,0,4)])
keys=[ind[a] for a in exps]
factor=[1,1,1,2,1,1,2,1,2]
M=F(10**(20 if alt else 16))
v=F(50,61)
E1=5*M*v**NT/(1-v**NT)
E2=18*M*M*v**NA/(1-v**NA)
error=I(-E1,E1)
def sq(x):
 if x.l*x.h<=0:return I.raw(0,cup(max(x.l*x.l,x.h*x.h),D))
 return x*x
def onealpha(j):
 z,d=alpha[j] if j<NA//4 else (zero,one)
 t=[zero for _ in keys]
 for k0,(c,s) in enumerate(theta):
  W=fn(c,s,z,d);mult=1 if alt or k0 in (0,NT//2) else 2
  for i,k in enumerate(keys):t[i]=t[i]+W.z[k]*mult
 m=d*d*d/(8*NT)
 out=[sq(x*m*f+error) for x,f in zip(t,factor)]
 return j,out
if __name__=="__main__":
 print("exact signed derivative L2 grid",alt,len(inds),float(E1),float(E2),flush=True)
 total=[zero for _ in keys]
 with get_context("fork").Pool(4) as pool:
  for j,out in pool.imap_unordered(onealpha,range(1,NA//4+1),chunksize=2):
   ct=2 if j==NA//4 else 4
   total=[a+ct*b for a,b in zip(total,out)]
   if j%16==0:print("finished alpha job",j,flush=True)
 TT2=[x/NA+I(0,E2) for x in total]
 S=[I.raw(x.h,x.h).root()*F(11,7) for x in TT2]
 print("center cap derivative bounds",(alt,S),flush=True)
 assert all(F(x.h,D)<F('.01') for x in S)
 print("PASS exact uniform box L2 envelope .01 every scaled first/second derivative",flush=True)

```

Exact arithmetic (author EXIT0):
```python

from fractions import Fraction as F
w=F('.0005');h=list(map(F,('.000025663','.000007253','.000009523','.000001627','.000002428','.000007405')))
S=w*w*(h[0]+h[3]+h[5]+2*(h[1]+h[2]+h[4]))
G=w*sum(map(F,('.002286040','.000645633','.000835947')))
K=F('2.4e9');k=2*K*S;d=F('1.2e-9');dm=F('.19');DM=F('.20')
B=(1+k)/(4*dm)+K*d;L=k+G*B
assert max(F('55.40')/F('.0005')/w,F('571.86')/F('.0005')/w,F('112.42')/F('.0005')/w)<K
assert L<F('.09') and DM*B+L<1
step=K*DM*d/(1-L)
assert step<F('.65')
assert F('1.139e-10')<d*dm/(2*(1+d))
assert G*F('16.04')<F('3.1e-5')
# Componentwise displacement bounds via each individual raw inverse row
for row in map(F,('55.40','571.86','112.42')):
 Ki=row/(F('.0005')*w);ki=2*Ki*S;Bi=(1+ki)/(4*dm)+Ki*d;Li=ki+G*Bi
 print("physical component error upper",float(F('.0005')*w*(Ki*DM*d+Li*step)))
print(float(S),float(G),float(L),float(DM*B+L),float(step),float(d*dm/(2*(1+d))))

```

## Enlarged region does not weaken geometry-free type-screen SNR

The threshold 20 classifier also remains valid with measured total: on either enlarged box, absolute reduced H variation ≤21 G_z, total variation ≤G_z, center directed early/late and total bounds unchanged. Use the same exact sign guarantee |H20| > .189 |D_raw| at both kinds of apex. The observed SNR criterion η≤.0044|D̃raw| implies raw error effect <.187|D_raw| as before. It is a classifier-only noise allowance, not a substitute for the nonlinear inverse δ.

```python
from fractions import Fraction as F
dor=F('1.4145838e-7')
dal=F('1.88381e-6')
oearly=F('.0002295665648')
olate=F('.0109516352688')
dorig=sum(map(F,('.0002295665648','.0042988558713','.0180014348233','.0109516495252')))
altfirst=F('.0062537192');altlast=F('.0865613923')
dalt=sum(map(F,('.006253753635','.026771979369','.077162657615','.086561392271')))
O=(olate-20*oearly-21*dor)/(dorig+dor)
A=(20*altfirst-altlast-21*dal)/(dalt+dal)
s=F('.0044')
assert min(O,A)>F('.189') and 42*s/(1-2*s)<F('.187')
print(float(O),float(A),float(42*s/(1-2*s)))
```

## Replay scheduling and branch-normalized conditioning audit

Replay ordering: extract fenced Python blocks literally from this note. Block 1: distinguished enlarged quadrature (four fork workers, θ256 exact half-grid and α512 quarter, 14 weighted coefficients); block 2: its short rational projection/box guards; block 3: alternate enlarged quadrature (four fork workers, θ320 full grid and α640 quarter, 10 degree≤2 coefficients); block 4: its short rational fitting guards; block 5: measured-signal detector guard. For each block use standard Python 3 with stdout unbuffered, e.g. pass extracted code to python on stdin with PYTHONUNBUFFERED=1; neither quadrature needs a file, external mathematical library or network. Author complete wall per quadrature about 5–7 minutes on the existing Dot Cloud, not a portable runtime guarantee. A four-job alpha pilot instrumenting resource.getrusage(RUSAGE_SELF) measured distinguished each fork peak 11,808 KiB, parent peak 14,392 KiB; alternate each fork 11,636 KiB, parent 14,332 KiB. Summed RSS is about 60 MiB per branch and double counts fork-shared pages; reserve about 100 MiB to allow variation. These are short-job pilot peaks, not globally verified full-job memory limits.

### Conditioning relative to the measured total, rather than an apex-specific reduced gain

For one fixed apex scan let n=η/|D_raw|. The earlier raw inverse coefficients in “unit reduced gain” multiply by the **reduced full first↔last difference** (the true unknown |G| cancels) to convert first-order conditioning to n. No angular run repeated: use directed outer sums of four signed increments and prior raw inverse rows. Table of approximate enclosing values in order logarithm-free physical (r,γ radians,split coordinate):
* alternate: (10.88177,10.89923), (111.65941,112.51198), (21.88641,22.11712) in (r,γ,|e|);
* distinguished: (82.62257,83.42625), (22.96759,23.55717), (29.85591,30.04125) in (r,γ,q=e²).
So at equal total-normalized max raw error, alternate is better in r and gives split-linear response, but distinguished actually has substantially better first-order opening-angle conditioning. This does NOT contradict comparison at equal reduced-gain representatives, because total signed increment scales strongly with apex convention. Distinguish q error and |e|, which for the distinguished branch is sqrt sensitivity at equality (do not compare those table columns numerically as two amplitudes). If only measured total |D̃_raw| is available at finite noise, replace normalization via |D_raw|≥|D̃_raw|−2η; at infinitesimal noise the table is unaffected. Independent actual G removed but cap-level drift of G or phase not allowed under the stated model.

Operationally one binary type screen uses RAW |late|−20|early| on the same five readings. It works with arbitrary independent per-scan affine calibrations and estimated noise up to the cutoff in preceding section. If distinguished and linear split stability is desired, retry any other vertex in the SAME fixed source triangle; it will be an alternate since the near-right source keeps its unique longest opposite side in the proved region. Normalization is repeated separately; no shared drift model between scans required. A successful type screen does not by itself certify the shape is inside the proved inverse tube or the noise is within its much smaller quantitative inverse budget. Net common phase/gain is identifiable only as a product.

```python
from fractions import Fraction as F
Alo=sum(map(F,(".0062537192116",".0267719440964",".0771626219139",".0865613562184")))
Ahi=sum(map(F,(".0062537536342",".0267719793682",".0771626576143",".0865613922707")))
Dlo=sum(map(F,(".0002295573139",".0042988440055",".0180014216460",".0109516352688")))
Dhi=sum(map(F,(".0002295665648",".0042988558713",".0180014348233",".0109516495252")))
for desc,dlo,dhi,rows in [
 ('alternate',Alo,Ahi,(("55.3077","55.3964"),("567.5203","571.8531"),("111.2399","112.4124"))),
 ('distinguished',Dlo,Dhi,(("2467.7114","2491.7113"),("685.9795","703.5874"),("891.7148","897.2490")))]:
 print(desc,float(dlo),float(dhi),[(float(dlo*F(a)),float(dhi*F(b))) for a,b in rows])
assert Ahi*F('55.3964')<Dlo*F('2467.7114')
assert Dhi*F('703.5874')<Alo*F('567.5203')
```

## Independent whole-box audit

The two full angular quadratures and all four small arithmetic checks independently exited successfully. Every documented real first/second cap-difference bound exceeds the next floating representable number above the reproduced outward dyadic endpoint, and the weighted rational bounds, fit maps and screen guards were then checked without floating inference. See [the exact onset pin](117-TRUE-RIGHT-ONSET_RATIONAL_65_DIGIT_PIN.md) and [the affine-noise contraction derivation](118-WIDE-FIVE-AFFINE-NOISE-CONTRACTION-DERIVATION.md). Shape reconstruction assumes the true shape belongs to the reported quarter-box; successful apex classification does not certify membership. The projection in q returns a physical estimate under noisy data and does not assume that every noisy tuple is exactly realizable.
